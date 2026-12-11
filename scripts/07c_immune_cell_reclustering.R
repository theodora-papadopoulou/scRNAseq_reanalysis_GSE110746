# Immune-specific reclustering
# Refine immune cell populations after excluding melanoma cells and fibroblasts.

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

set.seed(1234)

seurat_obj <- readRDS(
  "checkpoints/07_annotated_seurat.rds"
)

DefaultAssay(seurat_obj) <- "RNA"

# Examine Ptprc, which encodes CD45, a leukocyte marker
cd45_plot <- VlnPlot(
  seurat_obj,
  features = "Ptprc",
  group.by = "cell_type",
  pt.size = 0.1
) +
  labs(
    title = "CD45 expression across cell populations",
    x = "Cell type",
    y = "Normalized expression"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "none"
  )

print(cd45_plot)

# Save plot
ggsave(
  "results/figures/07c_CD45_expression_across_cells_populations.png",
  plot = cd45_plot,
  width = 10,
  height = 7,
  dpi = 300
)

# Exclude annotated non-immune populations
immune_obj <- subset(
  seurat_obj,
  subset = cell_type != "Melanoma cells" &
    cell_type != "Fibroblasts"
)

# Preserve original annotations
immune_obj$original_cell_type <- immune_obj$cell_type
immune_obj$original_cluster <- immune_obj$leiden_clusters

# Validate subset
dim(immune_obj)
table(immune_obj$cell_type)
table(immune_obj$sample)

stopifnot(
  ncol(immune_obj) == 7030
)

# Identify immune-specific highly variable genes
immune_obj <- FindVariableFeatures(
  immune_obj,
  selection.method = "vst",
  nfeatures = 2000
)

# Inspect the most variable genes
head(VariableFeatures(immune_obj), 10)

# Compare whole-dataset and immune-specific variable features
length(intersect(
  VariableFeatures(seurat_obj),
  VariableFeatures(immune_obj)
))

# 938 of 2000 variable genes were shared (46.9%).
# Recalculating variable features captured additional
# immune-specific transcriptional heterogeneity.


# Scale immune-specific variable genes
immune_obj <- ScaleData(
  immune_obj,
  features = VariableFeatures(immune_obj)
)

# Perform immune-specific PCA
immune_obj <- RunPCA(
  immune_obj,
  features = VariableFeatures(immune_obj),
  npcs = 50,
  seed.use = 1234
)
# Document biological interpretation of the first five PCs
immune_pc_interpretation <- data.frame(
  PC = paste0("PC", 1:5),
  positive_loadings = c(
    "Cd68, Lyz2, C1qa, Fcer1g",
    "Folr2, Mrc1, Lyve1, Gas6",
    "Flt3, Ccr7, Fscn1, Napsa",
    "Arg1, Hilpda, Egln3, Spp1, Mmp12",
    "Ly6c2, Ccr2, Plac8, Ms4a4c"
  ),
  negative_loadings = c(
    "Cd3d, Cd3e, Cd8a, Nkg7",
    "Il1b, Ccr2, Ly6c2, H2-Ab1",
    "Mki67, Top2a, Birc5, Cdk1",
    "H2-Ab1, Cd74, Batf3, Cxcl9",
    "Fscn1, Ccr7, Ccl22, Flt3"
  ),
  interpretation = c(
    "Myeloid versus lymphoid identity",
    "Resident-like macrophages versus inflammatory myeloid cells",
    "Dendritic-associated versus proliferative programmes",
    "Hypoxia-associated macrophage programmes versus antigen presentation",
    "Monocytes versus migratory dendritic cells"
  )
)

write.csv(
  immune_pc_interpretation,
  "results/tables/07c_immune_PC_interpretation.csv",
  row.names = FALSE
)
# Export numerical loadings for all 50 PCs
write.csv(
  Loadings(immune_obj[["pca"]]),
  "results/tables/07c_immune_PC_loadings.csv"
)
# Generate immune-specific elbow plot
immune_elbow_plot <- ElbowPlot(
  immune_obj,
  ndims = 50
) +
  labs(
    title = "Elbow plot of immune cell principal components"
  ) +
  theme_classic()

print(immune_elbow_plot)        # Chose 30 PCs

# Save plot
ggsave(
  "results/figures/07c_immune_elbow_plot.png",
  plot = immune_elbow_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Select PCs based on the elbow plot
# Objective: resolving finer immune cell heterogeneity
selected_pcs <- 30

# Immune-specific PCA by sample
immune_pca_sample_plot <- DimPlot(
  immune_obj,
  reduction = "pca",
  group.by = "sample",
  pt.size = 0.8,
  shuffle = TRUE,
  seed = 1234
) +
  labs(title = "Immune-specific PCA by sample") +
  theme_classic()

print(immune_pca_sample_plot)

# Immune-specific PCA by condition
immune_pca_condition_plot <- DimPlot(
  immune_obj,
  reduction = "pca",
  group.by = "condition",
  pt.size = 0.8,
  shuffle = TRUE,
  seed = 1234
) +
  labs(title = "Immune-specific PCA by condition") +
  theme_classic()

print(immune_pca_condition_plot)

# Combine plots and save it

immune_pca_combined_plot <- 
  immune_pca_sample_plot + immune_pca_condition_plot

ggsave(
  "results/figures/07c_immune_PCA_sample_condition.png",
  plot = immune_pca_combined_plot,
  width = 12,
  height = 5,
  dpi = 300
)

# Reclustering
# Generate UMAP using the selected 30 PCs
immune_obj <- RunUMAP(
  immune_obj,
  reduction = "pca",
  dims = 1:selected_pcs,
  seed.use = 1234
)

# Examine original annotations on the new UMAP
immune_umap_original_plot <- DimPlot(
  immune_obj,
  reduction = "umap",
  group.by = "original_cell_type",
  pt.size = 0.8,
  shuffle = TRUE,
  seed = 1234
) +
  labs(
    title = "Immune-specific UMAP",
    subtitle = "Original cell type annotations",
    x = "UMAP 1",
    y = "UMAP 2",
    colour = "Cell type"
  ) +
  theme_classic()

print(immune_umap_original_plot)

ggsave(
  "results/figures/07c_immune_UMAP_original_annotations.png",
  plot = immune_umap_original_plot,
  width = 10,
  height = 7,
  dpi = 300
)

# Immune-specific UMAP by sample
immune_umap_sample_plot <- DimPlot(
  immune_obj,
  reduction = "umap",
  group.by = "sample",
  pt.size = 0.8,
  shuffle = TRUE,
  seed = 1234
) +
  labs(title = "Immune-specific UMAP by sample") +
  theme_classic()

# Immune-specific UMAP by condition
immune_umap_condition_plot <- DimPlot(
  immune_obj,
  reduction = "umap",
  group.by = "condition",
  pt.size = 0.8,
  shuffle = TRUE,
  seed = 1234
) +
  labs(title = "Immune-specific UMAP by condition") +
  theme_classic()

immune_umap_combined_plot <-
  immune_umap_sample_plot + immune_umap_condition_plot

print(immune_umap_combined_plot)

ggsave(
  "results/figures/07c_immune_UMAP_sample_condition.png",
  plot = immune_umap_combined_plot,
  width = 12,
  height = 5,
  dpi = 300
)

# PCA and UMAP showed substantial overlap between samples
# Localized sample-associated differences were observed (in Control_S4)
# No batch correction was applied

# Construct immune-specific nearest-neighbour graphs
immune_obj <- FindNeighbors(
  immune_obj,
  reduction = "pca",
  dims = 1:selected_pcs,
  k.param = 20,
  graph.name = c("immune_nn", "immune_snn")
)

# Evaluate alternative Leiden clustering resolutions
candidate_resolutions <- c(0.3, 0.5, 0.7, 0.9)

for (res in candidate_resolutions) {
  immune_obj <- FindClusters(
    immune_obj,
    graph.name = "immune_snn",
    algorithm = 4,
    resolution = res,
    random.seed = 1234,
    cluster.name = paste0("Resolution =", res)
  )
}
# Inspect cluster sizes at each resolution
table(immune_obj$immune_leiden_0.3)
table(immune_obj$immune_leiden_0.5)
table(immune_obj$immune_leiden_0.7)
table(immune_obj$immune_leiden_0.9)

# Visualize candidate clustering resolutions
immune_resolution_plot <- DimPlot(
  immune_obj,
  reduction = "umap",
  group.by = paste0("Resolution =", candidate_resolutions),
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  pt.size = 0.8,
  shuffle = TRUE,
  seed = 1234,
  ncol = 2
) &
  theme_classic() &
  theme(legend.position = "none")

print(immune_resolution_plot)

# Save plot
ggsave(
  "results/figures/07c_immune_clustering_resolutions.png",
  plot = immune_resolution_plot,
  width = 12,
  height = 10,
  dpi = 300
)

# Resolution = 0.3 : too coarse - therefore not selected
# Resolution = 0.5 : might mask distinct populations - therefore not selected

# Compare original annotations with new clustering assignments
table(
  immune_obj$original_cell_type,
  immune_obj$immune_leiden_0.7
)

table(
  immune_obj$original_cell_type,
  immune_obj$immune_leiden_0.9
)
# Confusion matrix: resolution 0.7 vs resolution 0.9
table(
  immune_obj$immune_leiden_0.7,
  immune_obj$immune_leiden_0.9
)

# Export correspondence with original annotations
write.csv(
  as.matrix(table(
    immune_obj$original_cell_type,
    immune_obj$immune_leiden_0.7
  )),
  "results/tables/07c_original_vs_res_0.7.csv"
)

write.csv(
  as.matrix(table(
    immune_obj$original_cell_type,
    immune_obj$immune_leiden_0.9
  )),
  "results/tables/07c_original_vs_res_0.9.csv"
)

# Export correspondence between candidate resolutions
write.csv(
  as.matrix(table(
    immune_obj$immune_leiden_0.7,
    immune_obj$immune_leiden_0.9
  )),
  "results/tables/07c_resolution_comparison.csv"
)

# Marker panel for immune-specific clustering assessment
immune_markers <- list(
  Macrophages = c("Adgre1", "C1qa", "Cd68", "Apoe"),
  Macrophage_states = c(
    "Fcgr4", "Cxcl9", "Lyve1", "Folr2",
    "Arg1", "Spp1", "Retnla", "Ear2"
  ),
  Classical_monocytes = c("Ly6c2", "Ccr2", "Il1b", "Ms4a4c"),
  Patrolling_monocytes = c("Nr4a1", "Cx3cr1", "Hp", "Ifitm6"),
  Neutrophils = c("Ly6g", "Csf3r", "S100a8", "S100a9"),
  Dendritic_cells = c("Itgax", "H2-Ab1", "Flt3"),
  cDC1 = c("Xcr1", "Clec9a", "Itgae"),
  cDC2 = c("Cd209a", "Clec4a4", "Sirpa", "Napsa"),
  Migratory_DC = c("Ccr7", "Fscn1", "Ccl22"),
  pDC = c("Siglech", "Ccr9", "Bst2"),
  CD8_T_cells = c("Cd3d", "Cd3e", "Cd8a", "Cd8b1"),
  NK_cells = c("Ncr1", "Klra4", "Klra7", "Klre1", "Xcl1"),
  Treg = c("Cd4", "Foxp3", "Il2ra", "Ikzf2"),
  Cytotoxicity = c("Nkg7", "Gzmb", "Gzmc"),
  Proliferation = c("Mki67", "Top2a", "Ccnb1")
)

# Check unavailable genes
setdiff(
  unlist(immune_markers),
  rownames(immune_obj)
)

# Dotplots to compare biological identities at the different leiden resolutions
for (res in c(0.7, 0.9)) {
  
  immune_marker_plot <- DotPlot(
    immune_obj,
    features = immune_markers,
    assay = "RNA",
    group.by = paste0("immune_leiden_", res)
  ) +
    labs(
      title = paste("Immune marker expression - Resolution", res),
      x = "Marker genes",
      y = "Cluster",
      colour = "Scaled average expression",
      size = "Cells expressing (%)"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      strip.text.x = element_text(angle = 90),
      strip.background = element_blank(),
      legend.position = "right"
    )
  
  print(immune_marker_plot)
  
  ggsave(
    paste0("results/figures/07c_immune_markers_res_", res, ".png"),
    plot = immune_marker_plot,
    width = 25,
    height = 10,
    dpi = 300
  )
}
# Selecter desolution 0.9: 
# it captured additional immune cell populations (Tregs, NK cells from CD8+ T cells)

# Cell counts per cluster and sample
table(
  immune_obj$immune_leiden_0.7,
  immune_obj$sample
)

table(
  immune_obj$immune_leiden_0.9,
  immune_obj$sample
)

# Export sample representation at candidate resolution 0.9
immune_cluster_sample_counts <- table(
  immune_obj$immune_leiden_0.9,
  immune_obj$sample
)

write.csv(
  as.matrix(immune_cluster_sample_counts),
  "results/tables/07c_cluster_sample_counts_res_0.9.csv"
)

write.csv(
  round(prop.table(immune_cluster_sample_counts, margin = 2) * 100, 2),
  "results/tables/07c_cluster_sample_percentages_res_0.9.csv"
)

########################################################
# Use resolution 0.9 as the clustering solution
Idents(immune_obj) <- "immune_leiden_0.9"

# Identify positive markers for each immune cluster
immune_cluster_markers <- FindAllMarkers(
  immune_obj,
  assay = "RNA",
  slot = "data",
  only.pos = TRUE,
  test.use = "wilcox",
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# Retain statistically significant markers (as done in script 06)
immune_significant_markers <- immune_cluster_markers %>%
  filter(p_val_adj < 0.05)

# Identify the top 10 markers per cluster
immune_top_10_markers <- immune_significant_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

print(immune_top_10_markers, n = Inf)

# Export results
write.csv(
  immune_cluster_markers,
  "results/tables/07c_all_immune_cluster_markers.csv",
  row.names = FALSE
)

write.csv(
  immune_significant_markers,
  "results/tables/07c_significant_immune_cluster_markers.csv",
  row.names = FALSE
)

write.csv(
  immune_top_10_markers,
  "results/tables/07c_top_10_immune_cluster_markers.csv",
  row.names = FALSE
)

# Select top five differentially expressed markers per cluster
immune_top_5_markers <- immune_significant_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 5,
    with_ties = FALSE
  ) %>%
  ungroup()

# Visualize cluster-specific marker expression
immune_top_marker_plot <- DotPlot(
  immune_obj,
  features = unique(immune_top_5_markers$gene),
  assay = "RNA",
  group.by = "immune_leiden_0.9"
) +
  labs(
    title = "Top differentially expressed markers across immune clusters",
    x = "Marker genes",
    y = "Cluster",
    colour = "Scaled average expression",
    size = "Cells expressing (%)"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "right"
  )

print(immune_top_marker_plot)

ggsave(
  "results/figures/07c_top_5_immune_cluster_markers.png",
  plot = immune_top_marker_plot,
  width = 25,
  height = 10,
  dpi = 300
)

# Characterize cluster 3 vs cluster 6
# Additional markers for myeloid lineage assessment
myeloid_markers <- list(
  Macrophages = c(
    "Adgre1", "C1qa", "Mertk", "Fcgr1", "Csf1r"
  ),
  Macrophage_states = c(
    "Fcgr4", "Vcam1", "Cd72", "Pparg",
    "Ccl2", "Ccl7", "Ccl12", "Irg1",
    "Retnla", "Ear2", "Fcrls", "Mgl2"
  ),
  Monocytes = c(
    "Ly6c2", "Ccr2", "Vcan", "Il1b",
    "Nr4a1", "Cx3cr1", "Hp", "Chil3"
  ),
  Dendritic_cells = c(
    "Flt3", "Zbtb46", "Itgax", "Cd74", "H2-Ab1"
  ),
  cDC2 = c(
    "Cd209a", "Clec4a4", "Irf4",
    "Sirpa", "Ffar2", "H2-DMb2"
  ),
  Monocyte_derived_DC = c(
    "Cd14", "Clec4b1", "Ccl24", "C5ar1"
  )
)

# Check marker availability
setdiff(
  unlist(myeloid_markers),
  rownames(immune_obj)
) # character (0) - all markers are present

# Plot myeloid markers
myeloid_marker_plot <- DotPlot(
  immune_obj,
  features = myeloid_markers,
  assay = "RNA",
  group.by = "immune_leiden_0.9"
) +
  labs(
    title = "Myeloid population characterization",
    x = "Marker genes",
    y = "Cluster",
    colour = "Scaled average expression",
    size = "Cells expressing (%)"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    strip.text.x = element_text(angle = 0),
    strip.background = element_blank()
  )

print(myeloid_marker_plot)

ggsave(
  "results/figures/07c_myeloid_marker_expression.png",
  plot = myeloid_marker_plot,
  width = 20,
  height = 10,
  dpi = 300
)
######################################################################
# Representative markers supporting final immune annotations
annotation_markers <- list(
  Resident_like_macrophages = c("Lyve1", "Cd163", "Folr2"),
  Arg1_macrophages = c("Arg1", "Spp1", "Hilpda"),
  Fcgr4_macrophages = c("Fcgr4", "Vcam1", "Cd72"),
  Inflammatory_monocytes = c("Ly6c2", "Ccr2", "Il1b", "Vcan"),
  Cytotoxic_CD8_T = c("Cd3d", "Cd8a", "Cd8b1", "Gzmb"),
  Inflammatory_macrophages = c("Ccl2", "Ccl7", "Irg1", "Fcgr1"),
  Proliferating_CD8_T = c("Cd8a", "Mki67", "Top2a"),
  Proliferating_macrophages = c("C1qa", "Cd68", "Ccnb1"),
  cDC2_like = c("Cd209a", "Ffar2", "H2-DMb2"),
  NK_cells = c("Ncr1", "Klra4", "Klra7", "Klrb1c"),
  cDC1 = c("Xcr1", "Clec9a", "Itgae"),
  Migratory_DC = c("Ccr7", "Fscn1", "Ccl22"),
  Retnla_macrophages = c("Retnla", "Ear2", "Fcrls", "Mgl2"),
  pDC = c("Siglech", "Ccr9", "Bst2")
)

# Combine data-driven and representative annotation markers
heatmap_genes <- unique(c(
  immune_top_5_markers$gene,
  unlist(annotation_markers)
))

# Verify gene availability
setdiff(heatmap_genes, rownames(immune_obj))

length(heatmap_genes)

# Scale selected genes for heatmap visualization
immune_heatmap_obj <- ScaleData(
  immune_obj,
  assay = "RNA",
  features = heatmap_genes
)

# Visualize expression across all immune cells
immune_marker_heatmap <- DoHeatmap(
  immune_heatmap_obj,
  features = heatmap_genes,
  assay = "RNA",
  group.by = "immune_leiden_0.9",
  slot = "scale.data",
  disp.min = -2.5,
  disp.max = 2.5,
  size = 4,
  angle = 90,
  group.bar.height = 0.01,
  lines.width = 3
) +
  scale_fill_gradient2(
    low = "white",
    mid = "grey85",
    high = "darkred",
    midpoint = 0,
    limits = c(-2.5, 2.5)
  ) +
  labs(
    title = "Marker gene expression across immune clusters",
    fill = "Scaled expression"
  ) +
  theme(
    axis.text.y = element_text(size = 11, colour = "black"),
    plot.title = element_text(size = 16)
  )

print(immune_marker_heatmap)

# Save heatmap
ggsave(
  "results/figures/07c_immune_marker_heatmap.png",
  plot = immune_marker_heatmap,
  width = 20,
  height = 22,
  dpi = 300
)

######################################################################

# Assign immune cell identities based on differential expression,
# canonical markers and comparison with published analyses

selected_resolution <- 0.9

immune_obj$immune_clusters <- immune_obj$immune_leiden_0.9

immune_cell_annotations <- c(
  "1" = "Resident-like macrophages",
  "2" = "Arg1+ macrophages",
  "3" = "Fcgr4+ macrophages",
  "4" = "Inflammatory monocytes",
  "5" = "Cytotoxic CD8+ T cells",
  "6" = "Inflammatory macrophages",
  "7" = "Proliferating CD8+ T cells",
  "8" = "Proliferating macrophages",
  "9" = "cDC2-like cells",
  "10" = "NK cells",
  "11" = "cDC1",
  "12" = "Migratory dendritic cells",
  "13" = "Retnla+ macrophages",
  "14" = "Plasmacytoid dendritic cells"
)

immune_obj$immune_cell_type <- unname(
  immune_cell_annotations[
    as.character(immune_obj$immune_clusters)
  ]
)

Idents(immune_obj) <- "immune_clusters"

# Verify annotations
table(immune_obj$immune_cell_type)

# Visualize refined immune cell annotations
immune_umap_annotated_plot <- DimPlot(
  immune_obj,
  reduction = "umap",
  group.by = "immune_cell_type",
  pt.size = 0.8,
  label = FALSE,
  shuffle = TRUE,
  seed = 1234
) +
  labs(
    title = "UMAP of annotated immune cell populations",
    x = "UMAP 1",
    y = "UMAP 2",
    colour = "Cell type"
  ) +
  theme_classic()

print(immune_umap_annotated_plot)

ggsave(
  "results/figures/07c_final_immune_UMAP_annotated.png",
  plot = immune_umap_annotated_plot,
  width = 10,
  height = 7,
  dpi = 300
)
#######################################################################
# Assess clustering sensitivity to PC selection
sensitivity_obj <- immune_obj

for (pcs in c(20, 40)) {
  
  set.seed(1234)
  
  sensitivity_obj <- FindNeighbors(
    sensitivity_obj,
    reduction = "pca",
    dims = 1:pcs,
    k.param = 20,
    graph.name = c("sensitivity_nn", "sensitivity_snn")
  )
  
  sensitivity_obj <- FindClusters(
    sensitivity_obj,
    graph.name = "sensitivity_snn",
    algorithm = 4,
    resolution = 0.9,
    random.seed = 1234,
    cluster.name = paste0("immune_leiden_pc", pcs)
  )
}

# Compare clustering results
table(sensitivity_obj$immune_leiden_pc20)
table(immune_obj$immune_leiden_0.9)
table(sensitivity_obj$immune_leiden_pc40)

# Compare 30-PC solution against alternative PC selections
comparison_pc20 <- table(
  immune_obj$immune_leiden_0.9,
  sensitivity_obj$immune_leiden_pc20
)

comparison_pc40 <- table(
  immune_obj$immune_leiden_0.9,
  sensitivity_obj$immune_leiden_pc40
)

print(comparison_pc20)
print(comparison_pc40)

write.csv(
  as.matrix(comparison_pc20),
  "results/tables/07c_PC30_vs_PC20.csv"
)

write.csv(
  as.matrix(comparison_pc40),
  "results/tables/07c_PC30_vs_PC40.csv"
)

# Calculate Adjusted Rand Index from cluster membership tables
calculate_ari <- function(x) {
  observed <- sum(choose(x, 2))
  a <- sum(choose(rowSums(x), 2))
  b <- sum(choose(colSums(x), 2))
  expected <- a * b / choose(sum(x), 2)
  
  (observed - expected) / ((a + b) / 2 - expected)
}

pc_sensitivity_results <- data.frame(
  comparison = c("30 vs 20 PCs", "30 vs 40 PCs"),
  ARI = c(
    calculate_ari(comparison_pc20),
    calculate_ari(comparison_pc40)
  )
)

print(pc_sensitivity_results)

write.csv(
  pc_sensitivity_results,
  "results/tables/07c_PC_sensitivity_ARI.csv",
  row.names = FALSE
)

# PC sensitivity assessment:
# Clustering was compared using 20, 30 and 40 PCs
# at a constant Leiden resolution of 0.9
# ARI values relative to the 30-PC solution:
# 20 PCs: 0.8465
# 40 PCs: 0.7450
# The 40-PC solution merged NK cells with CD8 T cells
# and proliferating macrophages with other macrophages
# 20-PC showed reduced recovery of the
# Retnla+ macrophage populatio
# Therefore, 30 PCs were retained as a compromise
# between clustering stability and biological separation

# Export final immune cell annotations
write.csv(
  data.frame(
    cluster = names(immune_cell_annotations),
    cell_type = unname(immune_cell_annotations)
  ),
  "results/tables/07c_final_immune_cell_annotations.csv",
  row.names = FALSE
)

# Validate final immune object
stopifnot(
  ncol(immune_obj) == 7030,
  !anyNA(immune_obj$immune_cell_type),
  length(unique(immune_obj$immune_clusters)) == 14,
  length(unique(immune_obj$immune_cell_type)) == 14
)

# Save final immune-specific checkpoint
saveRDS(
  immune_obj,
  "checkpoints/07c_immune_annotated_seurat.rds"
)