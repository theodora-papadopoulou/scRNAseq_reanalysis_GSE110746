# Aim: investigate whether ADAR1 loss in tumour cells is associated with
# changes in the relative abundance of immune populations within the tumour microenvironment
# Immune cell composition analysis
# Compare relative immune cell abundance between
# Adar1_KO and control tumour samples.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)

set.seed(1234)

# Load refined immune cell annotations
immune_obj <- readRDS(
  "checkpoints/07c_immune_annotated_seurat.rds"
)

# Validate input
stopifnot(
  ncol(immune_obj) == 7030,
  !anyNA(immune_obj$immune_cell_type),
  length(unique(immune_obj$immune_cell_type)) == 14
)

# Extract relevant metadata
immune_metadata <- immune_obj@meta.data %>%
  select(sample, condition, immune_cell_type)

head(immune_metadata)

# Calculate cell counts and percentages per sample
immune_composition <- immune_metadata %>%
  count(sample, condition, immune_cell_type, name = "n_cells") %>%
  complete(
    nesting(sample, condition),
    immune_cell_type,
    fill = list(n_cells = 0)
  ) %>%
  group_by(sample) %>%
  mutate(
    total_cells = sum(n_cells),
    percentage = 100 * n_cells / total_cells
  ) %>%
  ungroup()

print(immune_composition, n = Inf)

# Validate cell counts and percentages
composition_summary <- immune_composition %>%
  group_by(sample, condition) %>%
  summarise(
    n_cells = sum(n_cells),
    total_percentage = sum(percentage),
    .groups = "drop"
  )

print(composition_summary)

stopifnot(
  sum(immune_composition$n_cells) == 7030,
  nrow(immune_composition) == 56,
  all(abs(composition_summary$total_percentage - 100) < 1e-8)
)

# Summarize relative abundance across biological replicates
condition_composition <- immune_composition %>%
  group_by(condition, immune_cell_type) %>%
  summarise(
    mean_percentage = mean(percentage),
    sd_percentage = sd(percentage),
    .groups = "drop"
  )

print(condition_composition, n = Inf)

write.csv(
  immune_composition,
  "results/tables/08_immune_composition_by_sample.csv",
  row.names = FALSE
)

write.csv(
  condition_composition,
  "results/tables/08_immune_composition_by_condition.csv",
  row.names = FALSE
)


# Visualize immune cell composition across biological samples
immune_composition_plot <- ggplot(
  immune_composition,
  aes(
    x = sample,
    y = percentage,
    fill = immune_cell_type
  )
) +
  geom_col(width = 0.75) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  labs(
    title = "Immune cell composition by sample",
    x = "Sample",
    y = "Immune cell proportion (%)",
    fill = "Cell type"
  ) +
  theme_classic()

print(immune_composition_plot)

ggsave(
  "results/figures/08_immune_composition_by_sample.png",
  plot = immune_composition_plot,
  width = 10,
  height = 7,
  dpi = 300
)

# Compare relative abundance of individual immune populations
immune_abundance_plot <- ggplot() +
  geom_col(
    data = condition_composition,
    aes(
      x = condition,
      y = mean_percentage,
      fill = condition
    ),
    width = 0.6,
    alpha = 0.7
  ) +
  geom_point(
    data = immune_composition,
    aes(
      x = condition,
      y = percentage
    ),
    position = position_jitter(
      width = 0.08,
      height = 0,
      seed = 1234
    ),
    size = 2.5
  ) +
  facet_wrap(
    ~ immune_cell_type,
    scales = "free_y",
    ncol = 4
  ) +
  scale_fill_manual(
    values = c(
      "Adar1_KO" = "#F8766D",
      "Control" = "#00BFC4"
    )
  ) +
  labs(
    title = "Relative abundance of immune cell populations",
    x = "Condition",
    y = "Immune cell proportion (%)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 9)
  )

print(immune_abundance_plot)

ggsave(
  "results/figures/08_immune_population_abundance.png",
  plot = immune_abundance_plot,
  width = 14,
  height = 11,
  dpi = 300
)

# Visualize immune cell proportions across samples
immune_composition_heatmap <- ggplot(
  immune_composition,
  aes(
    x = sample,
    y = immune_cell_type,
    fill = percentage
  )
) +
  geom_tile(colour = "white") +
  geom_text(
    aes(
      label = sprintf("%.1f", percentage),
      colour = percentage >= 20
    ),
    size = 3.5
  ) +
  scale_fill_gradientn(
    colours = c("white", "grey85", "darkred"),
    limits = c(0, max(immune_composition$percentage))
  ) +
  scale_colour_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  labs(
    title = "Relative immune cell abundance across samples",
    x = "Sample",
    y = "Cell type",
    fill = "Proportion (%)"
  ) +
  theme_classic() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank()
  )

print(immune_composition_heatmap)

ggsave(
  "results/figures/08_immune_composition_heatmap.png",
  plot = immune_composition_heatmap,
  width = 9,
  height = 8,
  dpi = 300
)

# Calculate combined CD8 T-cell abundance
cd8_composition <- immune_composition %>%
  filter(
    immune_cell_type %in% c(
      "Cytotoxic CD8+ T cells",
      "Proliferating CD8+ T cells"
    )
  ) %>%
  group_by(sample, condition) %>%
  summarise(
    n_cells = sum(n_cells),
    percentage = sum(percentage),
    .groups = "drop"
  )

print(cd8_composition)

write.csv(
  cd8_composition,
  "results/tables/08_total_CD8_composition.csv",
  row.names = FALSE
)

# Visualize combined CD8 T-cell abundance
cd8_composition_plot <- ggplot(
  cd8_composition,
  aes(
    x = condition,
    y = percentage,
    fill = condition
  )
) +
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    alpha = 0.7
  ) +
  geom_point(
    size = 3,
    position = position_jitter(
      width = 0.08,
      height = 0,
      seed = 1234
    )
  ) +
  scale_fill_manual(
    values = c(
      "Adar1_KO" = "#F8766D",
      "Control" = "#00BFC4"
    )
  ) +
  labs(
    title = "Relative abundance of total CD8+ T cells",
    x = "Condition",
    y = "CD8+ T-cell proportion (%)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

print(cd8_composition_plot)

ggsave(
  "results/figures/08_total_CD8_composition.png",
  plot = cd8_composition_plot,
  width = 6,
  height = 5,
  dpi = 300
)

# Interpretation:
# Adar1_KO samples exhibited higher relative proportions
# of cytotoxic and proliferating CD8+ T cells and inflammatory monocytes.
# Resident-like macrophages were relatively less abundant in Adar1_KO samples
# Mean total CD8+ T-cell abundance was 23.13% in Adar1_KO
# and 14.65% in control samples.
# Comparisons are descriptive because only two biological replicates are available per condition.
# Relative abundance does not establish absolute infiltration.