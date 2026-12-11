# Scaling and principal component analysis
# Standardize gene expression and reduce dimensionality

library(Seurat)
library(ggplot2)

set.seed(1234)

# Load normalized Seurat object
seurat_obj <- readRDS(
  "checkpoints/03_normalized_seurat.rds"
)

# Verify input
dim(seurat_obj)
length(VariableFeatures(seurat_obj))

# Scale highly variable genes
seurat_obj <- ScaleData(
  seurat_obj,
  features = VariableFeatures(seurat_obj)
)

# Verify scaling
dim(LayerData(seurat_obj, layer = "scale.data"))
# Scaling of only 2,000 highly variable genes 
# because these are the genes we intend to use for PCA

##########################################################
# Principal component analysis (PCA)
# Perform PCA
seurat_obj <- RunPCA(
  seurat_obj,
  features = VariableFeatures(seurat_obj),
  npcs = 50,                 # Calculating the first 50 principal components
  seed.use = 1234
)

# Visualize first 50 principal components
elbow_plot <- ElbowPlot(
  seurat_obj,
  ndims = 50
) +
  theme_classic()

print(elbow_plot)

# Save plot
ggsave(
  "results/figures/04_50_principal_components.png",
  plot = elbow_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Visualize PCA by sample
pca_sample_plot <- DimPlot(
  seurat_obj,
  reduction = "pca",
  group.by = "sample"
) +
  theme_classic()

print(pca_sample_plot)

# Save plot
ggsave(
  "results/figures/04_PCA_by_sample.png",
  plot = pca_sample_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Visualize PCA by experimental condition
pca_condition_plot <- DimPlot(
  seurat_obj,
  reduction = "pca",
  group.by = "condition"
) +
  theme_classic()

print(pca_condition_plot)

# Save plot
ggsave(
  "results/figures/04_PCA_by_condition.png",
  plot = pca_condition_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Document PCA parameters
pca_parameters <- data.frame(
  parameter = c(
    "scaled_features",
    "calculated_pcs",
    "selected_pcs",
    "seed",
    "batch_correction"
  ),
  value = c(
    2000, 50, 20, 1234, "None"
  )
)

write.csv(
  pca_parameters,
  "results/tables/04_pca_parameters.csv",
  row.names = FALSE
)

# Validate scaling and PCA results
stopifnot(
  ncol(seurat_obj) == 8340,
  nrow(seurat_obj) == 17190,
  nrow(LayerData(seurat_obj, layer = "scale.data")) == 2000,
  ncol(Embeddings(seurat_obj, "pca")) == 50,
  nrow(Embeddings(seurat_obj, "pca")) == 8340
)
# Save scaled Seurat object with PCA results
saveRDS(
  seurat_obj,
  "checkpoints/04_pca_seurat.rds"
)
