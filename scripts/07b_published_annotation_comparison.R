# Comparison with published transcriptional marker panel
# Ishizuka et al. (2019), Extended Data Figure 4b
# DOI: 10.1038/s41586-018-0768-9

library(Seurat)
library(ggplot2)

set.seed(1234)

# Load annotated Seurat object
seurat_obj <- readRDS(
  "checkpoints/07_annotated_seurat.rds"
)
# Published transcriptional markers
published_markers <- list(
  M1_macrophages = c(
    "Itgam", "Adgre1", "C1qa", "Cxcl9", "Vcam1"
  ),
  M2_macrophages = c(
    "Itgam", "Adgre1", "Mrc1", "Clec10a",
    "Folr2", "Sepp1", "Apoe", "Maf"
  ),
  Monocytes = c(
    "Itgam", "Ly6c2", "Il1b", "Cxcl10", "Ms4a4c"
  ),
  MDSC = c(
    "Itgam", "Arg1", "Nos2", "Pf4", "Il1rn"
  ),
  Neutrophils = c(
    "Itgam", "Ly6c2", "Hp", "Msrb1", "Ncf2"
  ),
  CD11b_cDC = c(
    "Itgax", "Itgam", "Zbtb46", "Cd209a",
    "H2-Ab1", "H2-Eb1"
  ),
  MoDC = c(
    "Itgam", "Clec4b1", "Ccl24", "Ccr2",
    "H2-DMa", "H2-Ab1"
  ),
  CD103_cDC = c(
    "Flt3", "Zbtb46", "Batf3", "Clec9a",
    "Xcr1", "Cd24a", "Itgae", "H2-Ab1"
  ),
  Migratory_cDC = c(
    "Flt3", "Zbtb46", "Batf3", "Ccr7",
    "Relb", "Ccl22"
  ),
  Stromal_cells = c(
    "Sparc", "Dcn", "Igfbp7", "Col3a1"
  ),
  pDC = c(
    "Ccr9", "Siglech", "Bst2"
  ),
  Proliferating_CD8_T = c(
    "Cd8a", "Cd3g", "Tox", "Top2a",
    "Cenpe", "Cdk4", "Thy1"
  ),
  CD8_T = c(
    "Cd8a", "Cd3g", "Thy1", "Tox", "Ccl5"
  ),
  NK_cells = c(
    "Ncr1", "Klra7", "Klre1"
  ),
  Treg = c(
    "Cd4", "Cd3g", "Cd28", "Ikzf2", "Foxp3"
  )
)
# Extract unique published marker genes
published_genes <- unique(unlist(published_markers))

# Check unavailable genes
setdiff(
  published_genes,
  rownames(seurat_obj)
)
# Evaluate published marker expression across  clusters
published_marker_plot <- DotPlot(
  seurat_obj,
  features = published_genes,
  assay = "RNA",
  group.by = "leiden_clusters"
) +
  labs(
    title = "Published marker expression across clusters",
    subtitle = "Marker panel from Ishizuka et al. (2019)",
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

print(published_marker_plot)

# Save plot
ggsave(
  "results/figures/07b_published_marker_expression.png",
  plot = published_marker_plot,
  width = 25,
  height = 10,
  dpi = 300
)

# Export published marker panel
write.csv(
  stack(published_markers),
  "results/tables/07b_published_marker_panel.csv",
  row.names = FALSE
)

# Export published marker expression statistics
write.csv(
  published_marker_plot$data,
  "results/tables/07b_published_marker_expression.csv",
  row.names = FALSE
)

# Interpretation:
# The published marker panel supported the independently
# assigned macrophage, monocyte, CD8 T-cell, dendritic cell and fibroblast annotations.

# Cluster 3 exhibited an M2-associated macrophage signature.
# Cluster 5 exhibited an MDSC-associated transcriptional signature, 
# but its Arg1+ macrophage annotation was kept
# because suppressive function was not experimentally verified.

# Cluster 6 exhibited a predominantly CD8 T-cell signature,
# supporting the manual annotation despite conflicting SingleR predictions.

# Some published populations were not resolved as distinct clusters, 
# potentially due to methodological differences.
# No cell type annotations were modified following this comparison.