# Doublet detection
# Identify potential doublets before normalization

library(Seurat)
library(scDblFinder)
library(dplyr)
library(ggplot2)
# Set random seed for reproducibility
set.seed(1234)

# Load initial and QC-filtered Seurat objects
pre_qc <- readRDS("checkpoints/01_raw_seurat.rds")
seurat_obj <- readRDS("checkpoints/02_filtered_seurat.rds")

# Convert initial Seurat object to SingleCellExperiment
sce <- as.SingleCellExperiment(
  pre_qc,
  assay = "RNA"
)

# Perform sample-specific doublet detection
sce <- scDblFinder(
  sce,
  samples = "sample",
  dbr.per1k = 0.008,
  BPPARAM = BiocParallel::SerialParam(RNGseed = 1234)
)
# Extract barcode-level doublet predictions
doublets_new <- data.frame(
  barcode = colnames(sce),
  sample = sce$sample,
  score = sce$scDblFinder.score,
  classification = sce$scDblFinder.class
)

# Validate barcode identities
stopifnot(
  !anyDuplicated(doublets_new$barcode),
  setequal(colnames(pre_qc), doublets_new$barcode),
  !anyNA(doublets_new$classification),
  !anyNA(doublets_new$score)
)

# Summarize overall doublet predictions
table(sce$scDblFinder.class)

# Summarize doublet predictions by sample
table(
  sce$sample,
  sce$scDblFinder.class
)
# Compare doublet predictions with QC retention
qc_comparison <- table(
  QC_status = ifelse(
    colnames(sce) %in% colnames(seurat_obj),
    "Retained",
    "Removed"
  ),
  Doublet_status = sce$scDblFinder.class
)

print(qc_comparison)
##################################

# Calculate mitochondrial RNA percentages before QC
pre_qc[["percent.mt"]] <- PercentageFeatureSet(
  pre_qc,
  pattern = "^mt-"
)

# Match doublet classifications to the initial Seurat object
idx <- match(
  colnames(pre_qc),
  doublets_new$barcode
)

stopifnot(!anyNA(idx))

# Compare QC criteria with doublet predictions
qc_doublet_diagnostics <- data.frame(
  barcode = colnames(pre_qc),
  sample = pre_qc$sample,
  nFeature_RNA = pre_qc$nFeature_RNA,
  nCount_RNA = pre_qc$nCount_RNA,
  percent.mt = pre_qc$percent.mt,
  doublet_score = doublets_new$score[idx],
  classification = doublets_new$classification[idx]
)

# Identify the reasons for QC exclusion
qc_doublet_diagnostics <- qc_doublet_diagnostics %>%
  dplyr::mutate(
    qc_reason = dplyr::case_when(
      nFeature_RNA >= 6000 & percent.mt >= 15 ~ "Both thresholds",
      nFeature_RNA >= 6000 ~ "High gene count",
      percent.mt >= 15 ~ "High mitochondrial RNA",
      nFeature_RNA <= 200 ~ "Low gene count",
      TRUE ~ "Passed QC"
    )
  )

# Compare filtering reasons with doublet predictions
table(
  qc_doublet_diagnostics$qc_reason,
  qc_doublet_diagnostics$classification
)

# Compare alternative QC and doublet exclusion strategies
filtering_comparison <- qc_doublet_diagnostics %>%
  dplyr::group_by(sample) %>%
  dplyr::summarise(
    cells_before = dplyr::n(),
    
    standard_qc = sum(
      nFeature_RNA > 200 &
        nFeature_RNA < 6000 &
        percent.mt < 15
    ),
    
    standard_qc_singlets = sum(
      nFeature_RNA > 200 &
        nFeature_RNA < 6000 &
        percent.mt < 15 &
        classification == "singlet"
    ),
    
    revised_qc_singlets = sum(
      nFeature_RNA > 200 &
        percent.mt < 15 &
        classification == "singlet"
    ),
    
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    recovered_cells = revised_qc_singlets -
      standard_qc_singlets
  )

print(filtering_comparison, width = Inf)


# Export individual barcode-level QC and doublet information
write.csv(
  qc_doublet_diagnostics,
  "results/tables/02b_doublet_diagnostics.csv",
  row.names = FALSE
)

# Export filtering strategy sensitivity analysis
write.csv(
  filtering_comparison,
  "results/tables/02b_filtering_comparison.csv",
  row.names = FALSE
)

# Export QC exclusion reasons
write.csv(
  as.data.frame(
    table(
      QC_reason = qc_doublet_diagnostics$qc_reason,
      Predicted_class = qc_doublet_diagnostics$classification
    )
  ),
  "results/tables/02b_qc_exclusion_reasons.csv",
  row.names = FALSE
)
# Plot doublet predictions

doublet_plot <- ggplot(
  qc_doublet_diagnostics,
  aes(
    x = nCount_RNA,
    y = nFeature_RNA,
    colour = classification
  )
) +
  geom_point(size = 0.6, alpha = 0.5) +
  geom_hline(
    yintercept = 6000,
    linetype = "dashed"
  ) +
  scale_colour_manual(
    values = c(
      "singlet" = "grey65",
      "doublet" = "red"
    )
  ) +
  labs(
    title = "Doublet predictions and RNA content",
    x = "Total UMI counts",
    y = "Detected genes",
    colour = "Predicted class"
  ) +
  theme_classic()

print(doublet_plot)


# Visualize doublet score distributions by sample
doublet_score_plot <- ggplot(
  qc_doublet_diagnostics,
  aes(
    x = sample,
    y = doublet_score,
    fill = classification
  )
) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(
    values = c(
      "singlet" = "grey65",
      "doublet" = "red"
    )
  ) +
  labs(
    title = "Distribution of doublet scores by sample",
    x = "Sample",
    y = "scDblFinder score",
    fill = "Predicted class"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

print(doublet_score_plot)


# Export doublet detection figures
ggsave(
  "results/figures/02b_doublet_scatter.png",
  plot = doublet_plot,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  "results/figures/02b_doublet_scores.png",
  plot = doublet_score_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Define final retained barcodes
retained_barcodes <- qc_doublet_diagnostics %>%
  dplyr::filter(
    nFeature_RNA > 200,
    percent.mt < 15,
    classification == "singlet"
  ) %>%
  dplyr::pull(barcode)

# Create final QC-filtered Seurat object
final_obj <- subset(
  pre_qc,
  cells = retained_barcodes
)

# Verify cell retention
ncol(final_obj)
table(final_obj$sample)

# Match retained cells to doublet diagnostics
idx <- match(
  colnames(final_obj),
  qc_doublet_diagnostics$barcode
)

stopifnot(!anyNA(idx))

# Store doublet predictions in metadata
final_obj$doublet_score <-
  qc_doublet_diagnostics$doublet_score[idx]

final_obj$doublet_class <-
  qc_doublet_diagnostics$classification[idx]

# Flag cells recovered by removing the upper gene threshold
final_obj$recovered_high_gene_count <-
  final_obj$nFeature_RNA >= 6000

# Verify recovered cells
table(final_obj$recovered_high_gene_count)
# Flag cells retained under the less restrictive mitochondrial RNA threshold
final_obj$mt_10_to_15 <-
  final_obj$percent.mt >= 10 &
  final_obj$percent.mt < 15

table(final_obj$mt_10_to_15)


# Validate final filtering results
stopifnot(
  all(final_obj$nFeature_RNA > 200),
  all(final_obj$percent.mt < 15),
  all(final_obj$doublet_class == "singlet"),
  ncol(final_obj) ==
    sum(filtering_comparison$revised_qc_singlets),
  sum(final_obj$recovered_high_gene_count) ==
    sum(filtering_comparison$recovered_cells)
)

# Save final QC and doublet-filtered Seurat object
saveRDS(
  final_obj,
  "checkpoints/02b_doublet_filtered_seurat.rds"
)