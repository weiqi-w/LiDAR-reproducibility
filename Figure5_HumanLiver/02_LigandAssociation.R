# Calculate regional Spearman correlations and plot global ligand–distance associations.

library(dplyr)
library(purrr)
library(ggplot2)
library(ggrepel)

# Prepare directories----
ensure_dir(table_dir)

# Calculate side-specific ligand–distance associations ----
for (sample_id in samples) {

  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(
    intermediate_dir,
    sample_id
  )

  sample_table_dir <- file.path(
    table_dir,
    sample_id
  )

  ensure_dir(sample_table_dir)

  ## Load data----
  distance_table <- readRDS(
    file.path(
      sample_intermediate_dir,
      "edge_distance.rds"
    )
  )

  score_mat <- readRDS(
    file.path(
      sample_intermediate_dir,
      "aggregated_score.rds"
    )
  )

  ligand_diffusion <- readRDS(
    file.path(
      sample_intermediate_dir,
      "ligand_diffusion.rds"
    )
  )

  ## Align distance data----
  distance_table <- distance_table[
    match(
      rownames(score_mat),
      distance_table$cell
    ),
  ]

  if (
    any(is.na(distance_table$cell)) ||
    !identical(
      distance_table$cell,
      rownames(score_mat)
    )
  ) {
    stop(
      "Failed to align distance and LiDAR scores for ",
      sample_id
    )
  }

  ## Calculate Spearman correlation----
  calculate_group_cor <- function(group_name) {

    idx <- which(
      distance_table$tcn == group_name &
        !is.na(
          distance_table$avg_crossgroup_dist10
        )
    )

    rho <- apply(
      score_mat[idx, , drop = FALSE],
      2,
      function(x) {
        safe_spearman(x, distance_table$avg_crossgroup_dist10[idx])
      }
    )

    data.frame(
      Ligand = names(rho),
      region = group_name,
      rho = as.numeric(rho)
    )
  }

  cor_result <- bind_rows(
    calculate_group_cor("t"),
    calculate_group_cor("n")
  )

  ## Add diffusion statistics----
  cor_result <- cor_result %>%
    left_join(
      ligand_diffusion %>%
        select(
          Ligand,
          diffusion_r = r,
          diffusion_p = p.value,
          diffusion_sig
        ),
      by = "Ligand"
    )

  ## Save results----
  saveRDS(
    cor_result,
    file.path(
      sample_intermediate_dir,
      "ligand_distance_association.rds"
    )
  )

  write.csv(
    cor_result,
    file.path(
      sample_table_dir,
      "ligand_distance_association.csv"
    ),
    row.names = FALSE
  )

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "03_ligand_distance_association_",
        sample_id,
        ".txt"
      )
    )
  )
}

# Prepare directories----
supp_figure_dir <- file.path(figure_dir, "supplementary")
supp_table_dir <- file.path(table_dir, "supplementary")

ensure_dir(supp_figure_dir)
ensure_dir(supp_table_dir)

# Load association results----
association_list <- lapply(samples, function(sample_id) {
  x <- readRDS(
    file.path(
      intermediate_dir,
      sample_id,
      "ligand_distance_association.rds"
    )
  )

  x$sample <- sample_id
  x
})

association_all <- bind_rows(association_list)

# Select ligands by exposure–response coupling, not the significance of edge correlation ----
plotdata <- association_all %>%
  filter(
    diffusion_sig,
    region %in% c("t", "n"),
    !is.na(rho)
  ) %>%
  mutate(
    region_label = recode(
      region,
      "t" = "Tumor",
      "n" = "Normal"
    ),
    panel = paste(sample, region_label)
  )

# Rank ligands----
plotdata <- plotdata %>%
  group_by(sample, region) %>%
  arrange(rho, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%
  ungroup()

# Select labels----
auto_labels <- plotdata %>%
  group_by(sample, region) %>%
  arrange(rho, .by_group = TRUE) %>%
  summarise(
    negative = list(head(Ligand, n_ligand_labels_each_side)),
    positive = list(tail(Ligand, n_ligand_labels_each_side)),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    labels = list(
      unique(c(
        negative,
        positive,
        edge_ligands_highlight
      ))
    )
  ) %>%
  ungroup() %>%
  select(sample, region, labels)

plotdata <- plotdata %>%
  left_join(auto_labels, by = c("sample", "region")) %>%
  rowwise() %>%
  mutate(label = ifelse(Ligand %in% labels, Ligand, NA_character_)) %>%
  ungroup() %>%
  select(-labels)

# Prepare point colors----
plotdata <- plotdata %>%
  mutate(
    edge_associated = rho < cor_cutoff,
    point_color = case_when(
      edge_associated & region == "t" ~ tumor_color,
      edge_associated & region == "n" ~ normal_color,
      TRUE ~ "grey70"
    )
  )

# Set panel order----
plotdata$panel <- factor(
  plotdata$panel,
  levels = c(
    "ICC-1L Normal",
    "ICC-1L Tumor",
    "HCC-4L Normal",
    "HCC-4L Tumor"
  )
)

# Plot global association----
p <- ggplot(
  plotdata,
  aes(x = rho, y = rank)
) +
  geom_rect(
    data = distinct(plotdata, panel),
    aes(
      xmin = -Inf,
      xmax = cor_cutoff,
      ymin = -Inf,
      ymax = Inf
    ),
    inherit.aes = FALSE,
    fill = "grey95"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_vline(
    xintercept = cor_cutoff,
    linetype = "dotted",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_point(
    aes(color = point_color),
    size = 1.5
  ) +
  scale_color_identity() +
  ggrepel::geom_text_repel(
    data = plotdata %>% filter(!is.na(label)),
    aes(label = label),
    size = 2.5,
    min.segment.length = 0,
    box.padding = 0.25,
    point.padding = 0.15,
    max.overlaps = Inf,
    seed = 1234
  ) +
  facet_wrap(
    ~ panel,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = "Spearman correlation with distance",
    y = "Ligand rank"
  ) +
  theme_classic(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 9, face = "bold"),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8)
  )

# Save figure----
ggsave(
  file.path(
    supp_figure_dir,
    "Supp_global_ligand_distance_association.pdf"
  ),
  p,
  width = 7,
  height = 6
)

# Save source data----
source_data <- plotdata %>%
  select(
    sample,
    region,
    Ligand,
    rho,
    diffusion_r,
    diffusion_p,
    diffusion_sig,
    edge_associated,
    rank
  )

write.csv(
  source_data,
  file.path(
    supp_table_dir,
    "Supp_global_ligand_distance_association.csv"
  ),
  row.names = FALSE
)

# Save session info----
capture.output(
  sessionInfo(),
  file = file.path(log_dir, "10_supp_global_ligand_distance.txt")
)
