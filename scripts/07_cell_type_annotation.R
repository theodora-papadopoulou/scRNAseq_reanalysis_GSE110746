# Cell type annotation
# Assign biological identities based on cluster markers,
# CellMarker 3.0 predictions and canonical marker expression

library(Seurat)
library(ggplot2)

set.seed(1234)

# Load clustered Seurat object
seurat_obj <- readRDS(
  "checkpoints/05_clustered_seurat.rds"
)

# Verify input
dim(seurat_obj)
table(seurat_obj$leiden_clusters)

# Define preliminary cell type annotations  
cell_type_annotations <- c(
  "1" = "Tumour-associated macrophages",
  "2" = "Inflammatory monocytes",
  "3" = "Resident-like macrophages",
  "4" = "Melanoma cells",
  "5" = "Arg1+ macrophages",
  "6" = "Cytotoxic T cells",
  "7" = "Proliferating T cells",
  "8" = "Proliferating myeloid cells",
  "9" = "Melanoma cells",
  "10" = "Mature dendritic cells",
  "11" = "cDC1",
  "12" = "Fibroblasts",
  "13" = "Plasmacytoid dendritic cells"
)

# Assign cell type annotations to metadata
seurat_obj$cell_type <- unname(
  cell_type_annotations[as.character(seurat_obj$leiden_clusters)]
)

# Verify cell type assignments
table(seurat_obj$cell_type)

# Plot annotated cell populations
umap_cell_type_plot <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  labs(
    title = "UMAP of annotated cell populations",
    colour = "Cell type"
  ) +
  theme_classic()

print(umap_cell_type_plot)

# Save preliminary plot
ggsave(
  "results/figures/07_UMAP_preliminary_cell_types.png",
  plot = umap_cell_type_plot,
  width = 10,
  height = 7,
  dpi = 300
)
# Validate cell type assignments
stopifnot(
  ncol(seurat_obj) == 8340,
  !anyNA(seurat_obj$cell_type),
  length(unique(seurat_obj$leiden_clusters)) == 13,
  length(unique(seurat_obj$cell_type)) == 12
)

#############################################
# Reference-based cell type annotation
library(SingleR)
library(celldex)

# Load mouse reference expression dataset
mouse_reference <- MouseRNAseqData()

# Inspect available reference cell types
unique(mouse_reference$label.main)

# Reference-based annotation
singler_results <- SingleR(
  test = LayerData(seurat_obj, assay = "RNA", layer = "data"),
  ref = mouse_reference,
  labels = mouse_reference$label.main,
  clusters = seurat_obj$leiden_clusters
)


# Use an immune-specific reference to investigate
# discrepancies in the initial SingleR annotations
immgen_reference <- ImmGenData()

# Inspect available cell types
unique(immgen_reference$label.main)

# Perform cluster-level annotation using ImmGen
singler_immgen_results <- SingleR(
  test = LayerData(seurat_obj, assay = "RNA", layer = "data"),
  ref = immgen_reference,
  labels = immgen_reference$label.main,
  clusters = seurat_obj$leiden_clusters
)

# Compare manual and SingleR annotations
annotation_comparison$ImmGen_annotation <-
  singler_immgen_results$labels[
    match(
      annotation_comparison$cluster,
      rownames(singler_immgen_results)
    )
  ]

annotation_comparison$ImmGen_pruned <-
  singler_immgen_results$pruned.labels[
    match(
      annotation_comparison$cluster,
      rownames(singler_immgen_results)
    )
  ]

print(annotation_comparison)
################################################
# ImmGen was used as a second reference because of its
# broader coverage of mouse immune cell populations.
# Reference-based annotations supported the manual
# classification of 10 out of 13 clusters at the broad
# cell type level.
# Melanoma annotations were retained based on canonical
# marker expression and the experimental design.
# Cluster 6 requires further investigation.
###################################################
# Further manual investigation
# Investigate the identity of cluster 6
# Compare T-cell, NK-cell and ILC-associated markers
lymphocyte_markers <- c(
  "Cd3d", "Cd3e",
  "Cd8a", "Cd8b1",
  "Ncr1", "Klrb1c", "Eomes",
  "Itga1", "Itga2", "Il7r",
  "Nkg7", "Gzmb"
)

# Check for unavailable genes
setdiff(
  lymphocyte_markers,
  rownames(seurat_obj)
)

# Compare lymphocyte marker expression
lymphocyte_marker_plot <- DotPlot(
  seurat_obj,
  features = lymphocyte_markers,
  group.by = "leiden_clusters",
  assay = "RNA"
) +
  labs(
    title = "Lymphocyte marker expression",
    x = "Marker genes",
    y = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

print(lymphocyte_marker_plot)

# Save plot
ggsave( "results/figures/07_lymphocyte_marker_expression.png",
        plot = lymphocyte_marker_plot,
        width = 8,
        height = 6,
        dpi = 300)

###########################################################
## Trac, Trbc1 and Trbc2 were excluded because they
# were unavailable in the dataset.

# SingleR predicted cluster 6 as NK cells or ILCs.
# However, substantial expression of Cd3d, Cd3e,
# Cd8a and Cd8b1 supports a CD8 T-cell identity.
# Limited expression of NK-associated markers
# does not support a predominantly NK-cell population.
# Therefore, the manual T-cell annotation was retained.
###########################################################
# Final annotations after reference-based validation
# Cluster 6: CD8 T-cell markers support the manual annotation
# despite NK/ILC predictions from SingleR.
# Cluster 7: CD8 T-cell and proliferation markers support
# a proliferating CD8 T-cell phenotype.

final_cell_type_annotations <- cell_type_annotations

final_cell_type_annotations["6"] <- "Cytotoxic CD8+ T cells"
final_cell_type_annotations["7"] <- "Proliferating CD8+ T cells"

# Assign final annotations
seurat_obj$cell_type <- unname(
  final_cell_type_annotations[
    as.character(seurat_obj$leiden_clusters)
  ]
)

# Preserve final decisions in the comparison table
annotation_comparison$final_annotation <- unname(
  final_cell_type_annotations[annotation_comparison$cluster]
)

# Visualize UMAP with final annotations
umap_cell_type_plot <- DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "cell_type",
  pt.size = 0.5,
  label = FALSE,
  shuffle = TRUE,
  seed = 1234
) +
  labs(
    title = "UMAP of annotated cell populations",
    x = "UMAP 1",
    y = "UMAP 2",
    colour = "Cell type"
  ) +
  theme_classic()

print(umap_cell_type_plot)

# Save final annotated UMAP
ggsave(
  "results/figures/07_UMAP_cell_types.png",
  plot = umap_cell_type_plot,
  width = 10,
  height = 7,
  dpi = 300
)

# Export final cluster-to-cell-type mapping
write.csv(
  data.frame(
    cluster = names(final_cell_type_annotations),
    cell_type = unname(final_cell_type_annotations)
  ),
  "results/tables/07_final_cell_type_annotations.csv",
  row.names = FALSE
)

# Validate final annotations
stopifnot(
  ncol(seurat_obj) == 8340,
  !anyNA(seurat_obj$cell_type),
  length(unique(seurat_obj$leiden_clusters)) == 13,
  length(unique(seurat_obj$cell_type)) == 12
)

# Save annotated Seurat object
saveRDS(
  seurat_obj,
  "checkpoints/07_annotated_seurat.rds"
)

