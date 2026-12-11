# Clustering and UMAP
# Visualize transcriptional populations and identify cell clusters

library(Seurat)
library(ggplot2)

set.seed(1234)

# Load Seurat object containing PCA results
seurat_obj <- readRDS(
  "checkpoints/04_pca_seurat.rds"
)

# Verify input
dim(seurat_obj)
Reductions(seurat_obj)

# Define the number of selected principal components
selected_pcs <- 20

# Uniform Manifold Approximation and Projection (UMAP)
# Run UMAP using uncorrected PCA results
seurat_obj <- RunUMAP(
  seurat_obj,
  reduction = "pca",
  dims = 1:selected_pcs,
  seed.use = 1234
)

# Visualize UMAP by sample
umap_sample_plot <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "sample",
  shuffle = TRUE,
  seed = 1234
) +
  labs(
    title = "UMAP by sample",
    colour = "Sample"
  ) +
  theme_classic()

print(umap_sample_plot)


# Visualize UMAP by experimental condition
umap_condition_plot <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "condition",
  shuffle = TRUE,
  seed = 1234
) +
  labs(
    title = "UMAP by experimental condition",
    colour = "Condition"
  ) +
  theme_classic()

print(umap_condition_plot)

# No obvious sample-specific separation that would justify batch correction
# Save plots
ggsave(
  "results/figures/05_UMAP_by_sample.png",
  plot = umap_sample_plot,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  "results/figures/05_UMAP_by_condition.png",
  plot = umap_condition_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Construct the cell similarity graph
# to determine which cells are transcriptionally similar to one another
seurat_obj <- FindNeighbors(
  seurat_obj,
  reduction = "pca",           # use PCA coordinates
  dims = 1:selected_pcs,       # use the first 20 principal components
  k.param = 20                 # consider 20 nearest neighbours when constructing the graph
)

# Identify transcriptionally distinct cell populations
# Perform clustering with the Louvain vs Leiden algorithms

# Perform clustering with the Louvain algorithm (algorithm = 1)
seurat_obj <- FindClusters(
  seurat_obj,
  resolution = 0.5,         # Intermediate clustering resolution
  algorithm = 1,
  random.seed = 1234
)

# Preserve Louvain clustering results
seurat_obj$louvain_clusters <- seurat_obj$seurat_clusters


# Perform clustering with the Leiden algorithm (algorithm = 4)
seurat_obj <- FindClusters(
  seurat_obj,
  resolution = 0.5,
  algorithm = 4,
  random.seed = 1234
)

# Preserve Leiden clustering results
seurat_obj$leiden_clusters <- seurat_obj$seurat_clusters


# Compare Louvain vs Leiden clustering with confusion matrix
table(
  Louvain = seurat_obj$louvain_clusters,
  Leiden = seurat_obj$leiden_clusters
)

# Set Leiden clusters as active identities
Idents(seurat_obj) <- "leiden_clusters"

# Visualize Leiden clusters
umap_leiden_plot <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "leiden_clusters",
  label = TRUE,
  repel = TRUE
) +
  labs(
    title = "UMAP using Leiden algorithm",
    colour = "Cluster"
  ) +
  theme_classic()

print(umap_leiden_plot)

# Save plot
ggsave(
  "results/figures/05_UMAP_leiden.png",
  plot = umap_leiden_plot,
  width = 8,
  height = 6,
  dpi = 300
)
# Distribution of samples across Leiden clusters
table(
  seurat_obj$leiden_clusters,
  seurat_obj$sample
)

# Percentage of cells belonging to each cluster per sample
round(
  prop.table(
    table(
      seurat_obj$leiden_clusters,
      seurat_obj$sample
    ),
    margin = 2
  ) * 100,
  2
)
# Calculate cluster composition by sample
cluster_counts <- table(
  seurat_obj$leiden_clusters,
  seurat_obj$sample
)

cluster_percentages <- round(
  prop.table(cluster_counts, margin = 2) * 100,
  2
)

# Export cluster composition
write.csv(
  as.data.frame.matrix(cluster_counts),
  "results/tables/05_cluster_counts.csv"
)

write.csv(
  as.data.frame.matrix(cluster_percentages),
  "results/tables/05_cluster_percentages.csv"
)

# Document clustering parameters
clustering_parameters <- data.frame(
  parameter = c(
    "selected_pcs",
    "k.param",
    "algorithm",
    "resolution",
    "seed",
    "batch_correction"
  ),
  value = c(
    selected_pcs, 20, "Leiden", 0.5, 1234, "None"
  )
)

write.csv(
  clustering_parameters,
  "results/tables/05_clustering_parameters.csv",
  row.names = FALSE
)

# Validate clustering results
stopifnot(
  ncol(seurat_obj) == 8340,
  length(unique(Idents(seurat_obj))) == 13,
  !anyNA(seurat_obj$leiden_clusters),
  nrow(Embeddings(seurat_obj, "umap")) == 8340
)

# Save clustered Seurat object (checkpoint)
saveRDS(
  seurat_obj,
  "checkpoints/05_clustered_seurat.rds"
)
