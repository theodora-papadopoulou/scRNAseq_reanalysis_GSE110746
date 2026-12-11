# Pseudobulk differential gene expression analysis
# Compare gene expression within immune populations
# between Adar1_KO and control tumour samples.
# Question:
# Does ADAR1 loss in tumour cells influence the 
# transcriptional state of cytotoxic CD8+ T cells within the tumour microenvironment?
library(Seurat)
library(edgeR)
library(dplyr)
library(ggplot2)

set.seed(1234)

# Load refined immune cell annotations
immune_obj <- readRDS(
  "checkpoints/07c_immune_annotated_seurat.rds"
)

DefaultAssay(immune_obj) <- "RNA"

# Verify available expression layers
Layers(immune_obj[["RNA"]])

# Verify cell numbers per population and sample
table(
  immune_obj$immune_cell_type,
  immune_obj$sample
)

# Check raw count matrix
dim(LayerData(
  immune_obj,
  assay = "RNA",
  layer = "counts"
))

# Subset cytotoxic CD8 T cells
cd8_obj <- subset(
  immune_obj,
  subset = immune_cell_type == "Cytotoxic CD8+ T cells"
)

# Verify subset
dim(cd8_obj)
table(cd8_obj$sample)

# Generate pseudobulk count matrix
cd8_pseudobulk <- AggregateExpression(  # AggregateExpression() function 
  cd8_obj,                              # to sum raw counts within each biological sample
  assays = "RNA",
  group.by = "sample",
  return.seurat = FALSE
)$RNA

# Restore original sample identifiers
# AggregateExpression replaces underscores with dashes
colnames(cd8_pseudobulk) <- gsub(
  "-", "_", colnames(cd8_pseudobulk)
)

colnames(cd8_pseudobulk)

# Inspect pseudobulk matrix
dim(cd8_pseudobulk)
colnames(cd8_pseudobulk)
head(cd8_pseudobulk)

# Total UMI counts per pseudobulk sample
colSums(cd8_pseudobulk)

# Prepare sample-level metadata
cd8_sample_metadata <- cd8_obj@meta.data %>%
  select(sample, condition) %>%
  distinct()

# Align metadata with pseudobulk matrix columns
cd8_sample_metadata <- cd8_sample_metadata[
  match(
    colnames(cd8_pseudobulk),
    cd8_sample_metadata$sample
  ),
]

rownames(cd8_sample_metadata) <- cd8_sample_metadata$sample

# Define control as the reference condition
cd8_sample_metadata$condition <- factor(
  cd8_sample_metadata$condition,
  levels = c("Control", "Adar1_KO")
)

print(cd8_sample_metadata)

# Prepare sample-level metadata
cd8_sample_metadata <- cd8_obj@meta.data %>%
  select(sample, condition) %>%
  distinct()

# Verify that sample identifiers match
stopifnot(
  setequal(
    colnames(cd8_pseudobulk),
    cd8_sample_metadata$sample
  )
)

# Align metadata with pseudobulk matrix columns
cd8_sample_metadata <- cd8_sample_metadata[
  match(
    colnames(cd8_pseudobulk),
    cd8_sample_metadata$sample
  ),
]

rownames(cd8_sample_metadata) <- cd8_sample_metadata$sample

# Define control as the reference condition
cd8_sample_metadata$condition <- factor(
  cd8_sample_metadata$condition,
  levels = c("Control", "Adar1_KO")
)

print(cd8_sample_metadata)
stopifnot(
  ncol(cd8_obj) == 698,
  ncol(cd8_pseudobulk) == 4,
  !anyNA(cd8_sample_metadata$condition),
  identical(
    colnames(cd8_pseudobulk),
    rownames(cd8_sample_metadata)
  )
)

# Verify preservation of raw counts
stopifnot(
  sum(cd8_pseudobulk) == sum(
    LayerData(cd8_obj, assay = "RNA", layer = "counts")
  )
)

# Create edgeR object
cd8_dge <- DGEList(
  counts = cd8_pseudobulk,
  group = cd8_sample_metadata$condition
)

print(cd8_dge$samples)

# Define experimental design
cd8_design <- model.matrix(
  ~ condition,
  data = cd8_sample_metadata
)

print(cd8_design)

# Identify genes with sufficient expression
cd8_keep <- filterByExpr(
  cd8_dge,
  design = cd8_design
)

table(cd8_keep)

# Remove lowly expressed genes
cd8_dge <- cd8_dge[
  cd8_keep, ,
  keep.lib.sizes = FALSE
]

dim(cd8_dge)

# Account for library size and RNA composition differences
cd8_dge <- calcNormFactors(
  cd8_dge,
  method = "TMM"
)

print(cd8_dge$samples)

# Define condition colours
condition_colours <- c(
  "Adar1_KO" = "#F8766D",
  "Control" = "#00BFC4"
)

# Assess sample similarity
# MDS = multidimensional scaling
plotMDS(
  cd8_dge,
  labels = cd8_sample_metadata$sample,
  col = condition_colours[
    as.character(cd8_sample_metadata$condition)
  ],
  main = "MDS of cytotoxic CD8+ T cells"
)
# Save MDS plot
png(
  "results/figures/09_CD8_MDS.png",
  width = 8,
  height = 6,
  units = "in",
  res = 300
)

plotMDS(
  cd8_dge,
  labels = cd8_sample_metadata$sample,
  col = condition_colours[
    as.character(cd8_sample_metadata$condition)
  ],
  main = "MDS of cytotoxic CD8+ T cells"
)

dev.off()

# Export filtering statistics
write.csv(
  data.frame(
    total_genes = length(cd8_keep),
    retained_genes = sum(cd8_keep),
    excluded_genes = sum(!cd8_keep)
  ),
  "results/tables/09_CD8_gene_filtering.csv",
  row.names = FALSE
)

# Export normalization statistics
write.csv(
  cd8_dge$samples,
  "results/tables/09_CD8_TMM_normalization.csv"
)

# MDS interpretation:
# The first two dimensions explained 76% of the
# variation represented by the MDS analysis.
# Samples separated by condition along dimension 1,
# suggesting condition-associated transcriptional differences.
# Substantial variability was observed between biological
# replicates within each condition.
# No sample was excluded based on the MDS plot.