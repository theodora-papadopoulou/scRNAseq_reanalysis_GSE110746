# Normalization and variable feature selection
# Account for differences in library size and identify
# informative genes for downstream analysis

library(Seurat)
library(ggplot2)

set.seed(1234)

# Load final QC and doublet-filtered Seurat object
seurat_obj <- readRDS(
  "checkpoints/02b_doublet_filtered_seurat.rds"
)

# Verify input dimensions
dim(seurat_obj)

# Normalize gene expression
seurat_obj <- NormalizeData(
  seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# Identify highly variable genes
seurat_obj <- FindVariableFeatures(
  seurat_obj,
  selection.method = "vst",
  nfeatures = 2000
)

# Verify the number of selected variable genes
length(VariableFeatures(seurat_obj))

# Inspect the top 10 variable genes
head(VariableFeatures(seurat_obj), 10)

# Save top 10 variable genes into a csv file
top_10_variable_genes <- head(VariableFeatures(seurat_obj), 10)
write.csv(
  top_10_variable_genes,
  "results/tables/03_top_10_variable_genes.csv",
  row.names = FALSE
)

# Plot highly variable genes
variable_plot <- VariableFeaturePlot(seurat_obj) +
  scale_x_log10(labels = scales::label_number()) +
  labs(
    title = "Highly variable gene selection",
    x = "Average expression (log10 scale)",
    y = "Standardized variance"
  ) +
  theme_classic() +
  theme(legend.position = "bottom")

variable_plot <- LabelPoints(
  plot = variable_plot,
  points = top_10_variable_genes,
  repel = TRUE,
  xnudge = 0,
  ynudge = 0
)

print(variable_plot)

# Save variable feature plot
ggsave(
  "results/figures/03_variable_features.png",
  plot = variable_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Document normalization parameters
normalization_parameters <- data.frame(
  parameter = c(
    "normalization.method",
    "scale.factor",
    "selection.method",
    "nfeatures"
  ),
  value = c("LogNormalize", 10000, "vst", 2000)
)

write.csv(
  normalization_parameters,
  "results/tables/03_normalization_parameters.csv",
  row.names = FALSE
)
# Validate normalization results
stopifnot(
  ncol(seurat_obj) == 8340,                     #no cells were removed
  nrow(seurat_obj) == 17190,                    #no genes were removed
  length(VariableFeatures(seurat_obj)) == 2000, #2000 highly variable genes were selected
  "data" %in% Layers(seurat_obj[["RNA"]]),     
  all(seurat_obj$doublet_class == "singlet")
)

# Save normalized Seurat object
saveRDS(
  seurat_obj,
  "checkpoints/03_normalized_seurat.rds"
)
