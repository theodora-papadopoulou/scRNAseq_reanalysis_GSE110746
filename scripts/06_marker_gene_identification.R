# Marker gene identification
# Identify characteristic genes for each transcriptional cluster

library(Seurat)
library(dplyr)
library(ggplot2)

set.seed(1234)

# Load clustered Seurat object
seurat_obj <- readRDS(
  "checkpoints/05_clustered_seurat.rds"
)

# Set Leiden clusters as active identities
Idents(seurat_obj) <- "leiden_clusters"

# Verify input
dim(seurat_obj)
cells_per_cluster <- table(Idents(seurat_obj))

print(cells_per_cluster)

# Export cell counts per cluster
write.csv(
  as.data.frame(cells_per_cluster),
  "results/tables/06_cell_number_per_cluster.csv",
  row.names = FALSE
)

# Identify positively expressed markers for each cluster
# Compare each cluster against all remaining cells
cluster_markers <- FindAllMarkers(
  seurat_obj,
  assay = "RNA",
  slot = "data",         # Use log-normalized gene expression
  only.pos = TRUE,       # Return genes with higher expression in the target cluster
  test.use = "wilcox",   # Wilcoxon rank-sum statistical test
  min.pct = 0.25,        # Consider genes detected in at least 25% of cells in either comparison group
  logfc.threshold = 0.25 #Require a minimum log2 fold-change of 0.25 for positive markers
)

# Inspect marker gene results
head(cluster_markers)

# Number of identified markers per cluster
table(cluster_markers$cluster)

# Filter significant markers
# Retain markers with adjusted p-value below 0.05
significant_markers <- cluster_markers %>%
  filter(p_val_adj < 0.05)

# Number of significant markers per cluster
table(significant_markers$cluster)

# Select the top 10 significant markers per cluster
top_10_cluster_markers <- significant_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

# Inspect top markers
print(
  top_10_cluster_markers,
  n = Inf,
  width = Inf
)
###################################################################
# Manual cell state annotation using CellMarker 3.0 as reference system

# Select the top 5 significant markers per cluster
top_5_cluster_markers <- significant_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 5,
    with_ties = FALSE
  ) %>%
  ungroup()

# Plot cluster markers using dot plot
top_marker_plot <- DotPlot(
  seurat_obj,
  features = unique(top_5_cluster_markers$gene),
  assay = "RNA",
  group.by = "leiden_clusters"
) +
  labs(
    title = "Top 5 marker genes per cluster",
    x = "Marker genes",
    y = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

print(top_marker_plot)

# Export plot
ggsave(
  "results/figures/06_Top_5_marker_genes_per_cluster.png",
  plot = top_marker_plot,
  width = 12,
  height = 10,
  dpi = 300
)

# Select markers associated with cluster 1 to 13 
# Function to extract marker genes to map back to CellMarker 3.0
get_cluster_markers <- function(selected_cluster) {
  
  selected_markers <- top_10_cluster_markers %>%
    filter(cluster == selected_cluster)
  
  cat(selected_markers$gene, sep = "\n")
}
get_cluster_markers(1) # replace with cluster number

# Plot top 4 genes in the cluster
FeaturePlot(
  seurat_obj,
  features = selected_markers$gene[1:4],
  ncol = 2
)
# Initial annotations were obtained using CellMarker 3.0
# by submitting the top 10 significant markers per cluster.
# Database-derived predictions were treated as candidate identities.
# Inconsistent predictions were reassessed using published literature,
# experimental context and canonical marker expression.
# Ambiguous populations remain unclassified until further validation.

# Define canonical markers to evaluate competing cell type annotations
canonical_markers <- list(
  Leukocytes = "Ptprc",
  Macrophages = c("Adgre1", "Cd68", "C1qa", "Lyz2"),
  Monocytes = c("Ly6c2", "Ccr2", "Cd14"),
  Neutrophils = c("Ly6g", "Csf3r", "S100a8"),
  "Macrophage states" = c("Il1b", "Arg1", "Spp1", "Lyve1"),
  Melanoma = c("Dct", "Tyrp1", "Pmel", "Mlana", "Mitf"),
  Fibroblasts = c("Col1a1", "Col3a1", "Dcn", "Pdgfra"),
  "T cells" = c("Cd3d", "Cd3e", "Cd8a", "Cd4"),
  "NK cells" = c("Nkg7", "Ncr1", "Klrb1c"),
  Proliferation = c("Mki67", "Top2a", "Ccnb1"),
  Endothelial = c("Pecam1", "Vwf"),
  DCs = c("Itgax", "H2-Ab1"),
  "Mature DCs" = c("Ccr7", "Fscn1"),
  cDC1 = c("Xcr1", "Clec9a", "Itgae"),
  pDC = c("Siglech", "Ccr9", "Tcf4"),
  Mast = "Kit",
  Epithelial = "Epcam",
  "Aire+" = "Aire"
)

# Check for unavailable marker genes
setdiff(
  unlist(canonical_markers),
  rownames(seurat_obj)
)

# Evaluate canonical marker expression across clusters
canonical_marker_plot <- DotPlot(
  seurat_obj,
  features = canonical_markers,
  assay = "RNA",
  group.by = "leiden_clusters"
) +
  labs(
    title = "Canonical marker expression across Leiden clusters",
    x = "Marker genes",
    y = "Cluster",
    colour = "Scaled average expression",
    size = "Cells expressing (%)"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.x = element_text(angle = 45, size = 10),
    strip.background = element_blank(),
    legend.position = "right"
  )

print(canonical_marker_plot)

# Save the plot
ggsave(
  "results/figures/06_canonical_marker_expression.png",
  plot = canonical_marker_plot,
  width = 25,
  height = 10,
  dpi = 300
)
#################################################################
# Validate input dataset
stopifnot(
  ncol(seurat_obj) == 8340,
  length(cells_per_cluster) == 13,
  sum(cells_per_cluster) == ncol(seurat_obj)
)
