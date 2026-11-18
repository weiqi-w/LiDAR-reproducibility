# Plot EFNB2 cell-type results----

library(dplyr)
library(ggplot2)
library(patchwork)

## Load data----

hotspot_results <- readRDS(
  file.path(
    intermediate_dir,
    "EFNB2_hotspot_celltype_results.rds"
  )
)

pairwise_results <- readRDS(
  file.path(
    intermediate_dir,
    "EFNB2_pairwise_celltype_results.rds"
  )
)

EFNB2_major_highlow_df <-
  hotspot_results$major_highlow

EFNB2_minor_highlow_df <-
  hotspot_results$minor_highlow

major_enrichment_r_df <-
  hotspot_results$major_enrichment_r

minor_enrichment_r_df <-
  hotspot_results$minor_enrichment_r

EFNB2_major_enrichment_vs_r <-
  hotspot_results$major_enrichment_vs_r

EFNB2_minor_enrichment_vs_r <-
  hotspot_results$minor_enrichment_vs_r

overall_rank_all <-
  pairwise_results$overall

overall_rank_alive <-
  pairwise_results$alive_5y

overall_rank_death <-
  pairwise_results$death_5y

# Hotspot enrichment plots----

## Major cell types----

celltype_order_major <- EFNB2_major_highlow_df %>%
  group_by(
    cell_type
  ) %>%
  summarise(
    median_enrichment = median(
      log2_enrichment,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    median_enrichment
  ) %>%
  pull(
    cell_type
  )

plot_df_major <- EFNB2_major_highlow_df %>%
  mutate(
    cell_type = factor(
      cell_type,
      levels = celltype_order_major
    )
  )

p_major <- ggplot(
  plot_df_major,
  aes(
    x = cell_type,
    y = log2_enrichment,
    fill = cell_type,
    color = cell_type
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 1234),
    size = 2,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = major_colors
  ) +
  scale_color_manual(
    values = major_colors
  ) +
  labs(
    x = NULL,
    y = expression(
      log[2] *
        " fold enrichment of cell proportion"
    ),
    title =
      "Cell-type enrichment in EFNB2 CCC hotspots"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "none"
  )

## Minor cell types----

celltype_order_minor <- EFNB2_minor_highlow_df %>%
  group_by(
    cell_type
  ) %>%
  summarise(
    median_enrichment = median(
      log2_enrichment,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    median_enrichment
  ) %>%
  pull(
    cell_type
  )

plot_df_minor <- EFNB2_minor_highlow_df %>%
  mutate(
    major_type =
      minor_to_major[
        cell_type
      ],
    cell_type = factor(
      cell_type,
      levels = celltype_order_minor
    )
  )

p_minor <- ggplot(
  plot_df_minor,
  aes(
    x = cell_type,
    y = log2_enrichment,
    fill = major_type,
    color = major_type
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 1234),
    size = 1.8,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = major_colors
  ) +
  scale_color_manual(
    values = major_colors
  ) +
  labs(
    x = NULL,
    y = expression(
      log[2] *
        " fold enrichment of cell proportion"
    ),
    title =
      "Cell-subtype enrichment in EFNB2 CCC hotspots",
    fill = "Major cell type",
    color = "Major cell type"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    )
  )

## Save hotspot enrichment plots----

ggsave(
  file.path(
    figure_dir,
    "EFNB2_major_hotspot_enrichment.pdf"
  ),
  p_major,
  width = 5,
  height = 4
)

ggsave(
  file.path(
    figure_dir,
    "EFNB2_minor_hotspot_enrichment.pdf"
  ),
  p_minor,
  width = 15,
  height = 5
)

write.csv(plot_df_major,
          file.path(
            figure_dir,
            "EFNB2_major_hotspot_enrichment_sourcedata.csv"
          ) )

write.csv(plot_df_minor,
          file.path(
            figure_dir,
            "EFNB2_minor_hotspot_enrichment_sourcedata.csv"
          ) )

# Enrichment versus coupling plots----

## Minor cell-type correlation plot----

plot_df_r <- EFNB2_minor_enrichment_vs_r %>%
  filter(
    !is.na(rho)
  ) %>%
  arrange(
    rho
  ) %>%
  mutate(
    cell_type = factor(
      cell_type,
      levels = cell_type
    )
  )

p_minor_r <- ggplot(
  plot_df_r,
  aes(
    x = cell_type,
    y = rho
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(
      xend = cell_type,
      y = 0,
      yend = rho,
      color = rho
    ),
    linewidth = 0.8,
    alpha = 0.75
  ) +
  geom_point(
    aes(
      color = rho
    ),
    size = 4,
    alpha = 0.9
  ) +
  geom_point(
    data = plot_df_r %>%
      filter(
        FDR < 0.05
      ),
    shape = 21,
    fill = NA,
    color = "#D62728",
    size = 5.3,
    stroke = 1.1,
    show.legend = FALSE
  ) +
  scale_color_gradient2(
    low = "#3973A5",
    mid = "#F2F0EA",
    high = "#C95F4B",
    midpoint = 0,
    limits = c(
      -1,
      1
    ),
    name = "Spearman rho"
  ) +
  labs(
    x = NULL,
    y = expression(
      "Spearman " * rho
    ),
    title =
      "Cell-subtype enrichment associated with EFNB2 spatial coupling"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    figure_dir,
    "EFNB2_minor_enrichment_vs_spatial_coupling.pdf"
  ),
  p_minor_r,
  width = 8,
  height = 6
)

write.csv(plot_df_r, file.path(
  figure_dir,
  "EFNB2_minor_enrichment_vs_spatial_coupling_sourcedata.csv"
))

## Example scatter plots----

p_up <- plot_r_scatter(
  df = minor_enrichment_r_df,
  ct = "Cancer LumB SC",
  point_fill = "#F2D8CF",
  point_color = "#B65C47"
)

p_down <- plot_r_scatter(
  df = minor_enrichment_r_df,
  ct = "T cells CD8+",
  point_fill = "#DCE6EF",
  point_color = "#4F6D7A"
)

p_scatter <- p_up /
  p_down

ggsave(
  file.path(
    figure_dir,
    "EFNB2_enrichment_vs_spatial_coupling_scatter.pdf"
  ),
  p_scatter,
  width = 3.3,
  height = 6
)

p_scatter_df = minor_enrichment_r_df %>%
  filter(cell_type %in% c("Cancer LumB SC", "T cells CD8+")) %>%
  dplyr::select("sample","cell_type", "log2_enrichment", "r")

write.csv(p_scatter_df, file.path(
  figure_dir,
  "EFNB2_enrichment_vs_spatial_coupling_scatter_sourcedata.csv"
))

p_1 <- plot_r_scatter(
  df = major_enrichment_r_df,
  ct = "Endothelial",
  point_fill = "#DCE6EF",
  point_color = "#4F6D7A"
)

p_2 <- plot_r_scatter(
  df = major_enrichment_r_df,
  ct = "PVL",
  point_fill = "#DCE6EF",
  point_color = "#4F6D7A"
)

p_12 <- p_1 /
  p_2

ggsave(
  file.path(
    figure_dir,
    "EFNB2_enrichment_vs_spatial_coupling_scatter_2.pdf"
  ),
  p_12,
  width = 3.3,
  height = 6
)

p_12_df = major_enrichment_r_df %>%
  filter(cell_type %in% c("Endothelial", "PVL")) %>%
  dplyr::select("sample","cell_type", "log2_enrichment", "r")

write.csv(p_12_df, file.path(
  figure_dir,
  "EFNB2_enrichment_vs_spatial_coupling_scatter_2_sourcedata.csv"
))

# Pairwise communication plots----

## Define shared cell order----

pair_cell_order <- overall_rank_all %>%
  group_by(
    sender_type
  ) %>%
  summarise(
    score = mean(
      median_percentile,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    score
  ) %>%
  pull(
    sender_type
  )

## Plot all samples----

p_pair_all <- plot_pair_bubble(
  overall_rank = overall_rank_all,
  title = "All patients",
  cell_order = pair_cell_order
)

## Plot five-year death----

p_pair_death <- plot_pair_bubble(
  overall_rank = overall_rank_death,
  title = "5-year death",
  cell_order = pair_cell_order
)

## Plot five-year alive----

p_pair_alive <- plot_pair_bubble(
  overall_rank = overall_rank_alive,
  title = "5-year alive",
  cell_order = pair_cell_order
)

## Save pairwise plots----

pdf(
  file.path(
    figure_dir,
    "EFNB2_pairwise_CCC.pdf"
  ),
  width = 6,
  height = 6,
  onefile = TRUE
)

print(
  p_pair_all
)

print(
  p_pair_death
)

print(
  p_pair_alive
)

dev.off()

ggsave(
  file.path(
    figure_dir,
    "EFNB2_pairwise_all.pdf"
  ),
  p_pair_all,
  width = 6,
  height = 6
)

ggsave(
  file.path(
    figure_dir,
    "EFNB2_pairwise_death_5y.pdf"
  ),
  p_pair_death,
  width = 6,
  height = 6
)

ggsave(
  file.path(
    figure_dir,
    "EFNB2_pairwise_alive_5y.pdf"
  ),
  p_pair_alive,
  width = 6,
  height = 6
)

overall_rank_all_df = overall_rank_all %>%
  dplyr::select(
    sender_type,
    receiver_type,
    top10pct_prop,
    median_percentile
  )

overall_rank_alive_df = overall_rank_alive %>%
  dplyr::select(
    sender_type,
    receiver_type,
    top10pct_prop,
    median_percentile
  )

overall_rank_death_df = overall_rank_death %>%
  dplyr::select(
    sender_type,
    receiver_type,
    top10pct_prop,
    median_percentile
  )

write.csv(overall_rank_all_df, file.path(
  figure_dir,
  "EFNB2_pairwise_all_sourcedata.csv"
))

write.csv(overall_rank_alive_df, file.path(
  figure_dir,
  "EFNB2_pairwise_alive_5y_sourcedata.csv"
))

write.csv(overall_rank_death_df, file.path(
  figure_dir,
  "EFNB2_pairwise_death_5y_sourcedata.csv"
))

## Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "05_EFNB2_celltype_figures_sessionInfo.txt"
  )
)
