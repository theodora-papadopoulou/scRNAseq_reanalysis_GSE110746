# Quality control
# Assess cell quality and determine filtering thresholds

library(Seurat)
library(dplyr)
library(ggplot2)

set.seed(1234)

# Load initial Seurat object
seurat_obj <- readRDS("checkpoints/01_raw_seurat.rds")

# Calculate mitochondrial RNA percentage
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  seurat_obj,
  pattern = "^mt-"
)

# Verify mitochondrial gene identification
length(grep("^mt-", rownames(seurat_obj)))

# Summarize quality control metrics
summary(seurat_obj$nFeature_RNA)
summary(seurat_obj$nCount_RNA)
summary(seurat_obj$percent.mt)

# Define QC metrics and descriptive labels
qc_metrics <- c(
  "nFeature_RNA",
  "nCount_RNA",
  "percent.mt"
)

qc_labels <- c(
  "Detected genes",
  "Total UMI counts",
  "Mitochondrial RNA (%)"
)

# Record pre-QC maximum values for consistent axis scales
qc_max <- sapply(
  seurat_obj@meta.data[, qc_metrics],
  max
)
# Function for standardized QC violin plots
make_qc_violin <- function(obj) {
  
  plots <- VlnPlot(
    obj,
    features = qc_metrics,
    group.by = "sample",
    layer = "counts",
    pt.size = 0,
    combine = FALSE
  )
  
  for (i in seq_along(plots)) {
    plots[[i]] <- plots[[i]] +
      labs(
        title = NULL,
        x = "Sample",
        y = qc_labels[i]
      ) +
      coord_cartesian(
        ylim = c(0, qc_max[i] * 1.05)
      ) +
      theme_classic() +
      theme(
        axis.text.x = element_text(
          angle = 45,
          hjust = 1
        ),
        legend.position = "none"
      )
  }
  
  patchwork::wrap_plots(plots, ncol = 3)
}

# Generate pre-QC violin plots
qc_pre <- make_qc_violin(seurat_obj)

print(qc_pre)

# Save figure
ggsave(
  "results/figures/02_qc_pre_filtering.png",
  plot = qc_pre,
  width = 12,
  height = 5,
  dpi = 300
)

# Investigate relationships between quality control metrics
# Assess potential indicators of doublets and cellular damage
# Calculate Pearson correlation coefficients
r_features <- cor(
  seurat_obj$nCount_RNA,
  seurat_obj$nFeature_RNA
)

r_mt <- cor(
  seurat_obj$nCount_RNA,
  seurat_obj$percent.mt
)

# RNA counts versus detected genes
p1 <- FeatureScatter(
  seurat_obj,
  feature1 = "nCount_RNA",
  feature2 = "nFeature_RNA",
  group.by = "sample",
  plot.cor = FALSE
) +
  labs(
    title = "RNA counts vs. detected genes",
    subtitle = sprintf("Pearson r = %.2f", r_features),
    x = "Total UMI counts",
    y = "Detected genes",
    colour = "Sample"
  )

# RNA counts versus mitochondrial RNA
p2 <- FeatureScatter(
  seurat_obj,
  feature1 = "nCount_RNA",
  feature2 = "percent.mt",
  group.by = "sample",
  plot.cor = FALSE
) +
  labs(
    title = "RNA counts vs. mitochondrial RNA",
    subtitle = sprintf("Pearson r = %.2f", r_mt),
    x = "Total UMI counts",
    y = "Mitochondrial RNA (%)",
    colour = "Sample",
    caption = "Grey: 10% alternative | Red: 15% selected threshold"
  )

# Plot alternative mitochondrial filtering thresholds
p2 <- p2 +
  geom_hline(
    yintercept = 10,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_hline(
    yintercept = 15,
    linetype = "dashed",
    colour = "red"
  )

# Combine plots with a shared legend
qc_scatter <- patchwork::wrap_plots(
  p1, p2,
  guides = "collect"
) &
  theme(legend.position = "right")

print(qc_scatter)

# Save plots
ggsave(
  "results/figures/02_qc_scatter.png",
  plot = qc_scatter,
  width = 12,
  height = 5,
  dpi = 300
)

# Compare alternative mitochondrial filtering thresholds
qc_sensitivity <- seurat_obj@meta.data %>%
  group_by(sample, condition) %>%
  summarise(
    cells_before = n(),
    
    retained_mt10 = sum(
      nFeature_RNA > 200 &
        nFeature_RNA < 6000 &
        percent.mt < 10
    ),
    
    retained_mt15 = sum(
      nFeature_RNA > 200 &
        nFeature_RNA < 6000 &
        percent.mt < 15
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    removed_mt10 = cells_before - retained_mt10,
    removed_mt15 = cells_before - retained_mt15,
    
    removed_pct_mt10 = 100 * removed_mt10 / cells_before,
    removed_pct_mt15 = 100 * removed_mt15 / cells_before
  )

print(qc_sensitivity, width = Inf)

# Export sensitivity analysis
write.csv(
  qc_sensitivity,
  "results/tables/02_qc_sensitivity.csv",
  row.names = FALSE
)

#####################################################
# Filtering
# Define QC thresholds
min_features <- 200
max_features <- 6000
max_mt <- 15

# Apply quality control filtering
seurat_obj <- subset(
  seurat_obj,
  subset = nFeature_RNA > min_features &
    nFeature_RNA < max_features &
    percent.mt < max_mt
)

# Verify cell retention
ncol(seurat_obj)
table(seurat_obj$sample)

# Generate post-QC violin plots
qc_post <- make_qc_violin(seurat_obj)

print(qc_post)

# Save plot
ggsave(
  "results/figures/02_qc_post_filtering.png",
  plot = qc_post,
  width = 12,
  height = 5,
  dpi = 300
)

# Summarize cell retention per sample
qc_summary <- seurat_obj@meta.data %>%
  dplyr::count(sample, condition, name = "cells_after") %>%
  dplyr::left_join(
    qc_sensitivity %>%
      dplyr::select(sample, condition, cells_before),
    by = c("sample", "condition")
  ) %>%
  dplyr::mutate(
    cells_removed = cells_before - cells_after,
    percentage_removed = 100 * cells_removed / cells_before
  ) %>%
  dplyr::select(
    sample, condition, cells_before, cells_after,
    cells_removed, percentage_removed
  )

print(qc_summary)

write.csv(
  qc_summary,
  "results/tables/02_qc_summary.csv",
  row.names = FALSE
)

# Document selected QC thresholds
qc_parameters <- data.frame(
  parameter = c("min_features", "max_features", "max_mt"),
  operator = c(">", "<", "<"),
  threshold = c(min_features, max_features, max_mt)
)

write.csv(
  qc_parameters,
  "results/tables/02_qc_parameters.csv",
  row.names = FALSE
)

# Verify that all retained cells satisfy the QC criteria
stopifnot(
  all(seurat_obj$nFeature_RNA > min_features),
  all(seurat_obj$nFeature_RNA < max_features),
  all(seurat_obj$percent.mt < max_mt),
  ncol(seurat_obj) == sum(qc_sensitivity$retained_mt15)
)

# Save QC-filtered Seurat object
saveRDS(
  seurat_obj,
  "checkpoints/02_filtered_seurat.rds"
)
