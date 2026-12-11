# Data loading and metadata assignment
# Download data from GSE110746
# Links to original publication 
# https://pubmed.ncbi.nlm.nih.gov/30559380/
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110746

# Load Seurat library
library(Seurat)

# Load the gene expression count matrix
raw_data <- Read10X(data.dir = "data/")

# Inspect matrix dimensions (genes x cells)
dim(raw_data)

# Create Seurat object and extract sample identities from cell barcodes
seurat_obj <- CreateSeuratObject(
  counts = raw_data,
  project = "B16_Melanoma",
  min.cells = 3,               # Genes detected in ≥3 cells
  min.features = 200,          # Cells with ≥200 genes
  names.delim = "-",
  names.field = 2
)

# Store individual sample identities
seurat_obj$sample <- as.character(seurat_obj$orig.ident)

# Define expected samples and their experimental conditions
sample_conditions <- c(
  "ADAR_S1" = "Adar1_KO",
  "ADAR_S2" = "Adar1_KO",
  "Control_S3" = "Control",
  "Control_S4" = "Control"
)

# Validate sample identities
stopifnot(
  setequal(unique(seurat_obj$sample), names(sample_conditions))
)

# Assign experimental conditions
seurat_obj$condition <- unname(
  sample_conditions[seurat_obj$sample]
)

# Verify object dimensions and experimental metadata
dim(seurat_obj)

# Summarize cell counts per sample and experimental condition
sample_summary <- dplyr::count(
  seurat_obj@meta.data,
  sample,
  condition,
  name = "n_cells"
)

print(sample_summary)

# Export sample distribution before additional quality control
write.csv(
  sample_summary,
  "results/tables/01_sample_distribution_pre_qc.csv",
  row.names = FALSE
)

# Document initial dataset dimensions
dataset_summary <- data.frame(
  stage = c("Raw count matrix", "Initial Seurat object"),
  n_genes = c(nrow(raw_data), nrow(seurat_obj)),
  n_cells = c(ncol(raw_data), ncol(seurat_obj))
)

write.csv(
  dataset_summary,
  "results/tables/01_dataset_summary.csv",
  row.names = FALSE
)
# Save Seurat object
saveRDS(
  seurat_obj,
  "checkpoints/01_raw_seurat.rds"
)