# Plot representative ligand decay profiles and effective spatial ranges.

library(dplyr)
library(ggplot2)

## Read data----
diff_across_sample <- readRDS(
  file.path(
    diffusion_dir,
    "ligand_diffusion_across_samples.rds"
  )
)

scope_data <- readRDS(
  file.path(
    scope_dir,
    "ligand_scope.rds"
  )
)

markers <- readRDS(
  file.path(
    association_dir,
    "scope_markers.rds"
  )
)

scope_long <- scope_data$long_table %>%
  left_join(sample_info, by = "ID")

## Select representative ligands----
up_ligands <- markers %>%
  filter(
    group == "Tumor Injury Kidney",
    direction == "up"
  ) %>%
  arrange(
    p_adj,
    desc(mean_diff)
  ) %>%
  slice_head(n = 10) %>%
  pull(Ligand)

down_ligands <- markers %>%
  filter(
    group == "Tumor Injury Kidney",
    direction == "down"
  ) %>%
  arrange(
    p_adj,
    desc(mean_diff)
  ) %>%
  slice_head(n = 10) %>%
  pull(Ligand)

representative_ligands <- c(
  "SERPINA1", "FGF9", "PLAU","RARRES2", "PGF", "CXCL12", "IGF2", "TGFB1", "BMP7"
)

## Build profile data----
profile_list <- lapply(
  representative_ligands,
  function(ligand) {
    df <- get_ligand_diffusion_data(
      ligand,
      diff_across_sample,
      bin = distance_bin,
      thres = dist_threshold
    )

    if (is.null(df)) {
      warning("No profile data for representative ligand: ", ligand)
      return(NULL)
    }

    df %>%
      mutate(
        Ligand = ligand
      ) %>%
      left_join(
        sample_info %>%
          select(
            ID,
            Group,
            Region,
            Label
          ),
        by = "ID"
      )
  }
)

profile_df <- bind_rows(profile_list) %>%
  mutate(
    Group = factor(
      Group,
      levels = group_levels
    ),
    Ligand = factor(
      Ligand,
      levels = representative_ligands
    )
  )
## Add ligand direction----
profile_df <- profile_df %>%
  mutate(
    Direction = case_when(
      Ligand %in% up_ligands ~ "Longer range",
      Ligand %in% down_ligands ~ "Shorter range",
      TRUE ~ NA_character_
    ),
    Group = factor(
      Group,
      levels = group_levels
    ),
    Ligand = factor(
      Ligand,
      levels = representative_ligands
    )
  )

## Plot representative profiles----
p_profile <- ggplot(
  profile_df,
  aes(
    x = Distance,
    y = Diffusion,
    group = ID,
    color = Group
  )
) +
  geom_line(
    linewidth = 0.8,
    alpha = 0.75
  ) +
  scale_color_manual(
    values = group_colors
  ) +
  facet_wrap(
    ~ Ligand,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = "Distance",
    y = "Diffusion",
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "top"
  )


## Summarize diffusion profile by group----
profile_group_df <- profile_df %>%
  group_by(Ligand, Group, Distance) %>%
  summarise(
    diffusion_median = median(Diffusion, na.rm = TRUE),
    diffusion_q1 = quantile(Diffusion, 0.25, na.rm = TRUE),
    diffusion_q3 = quantile(Diffusion, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

profile_group_colors <- c(
  "Normal Kidney" = "#023047",
  "Early Diabetic Kidney" = "#1B839F",
  "Tumor Injury Kidney" = "#BB5561"
)

p_profile_group <- ggplot(
  profile_group_df,
  aes(
    x = Distance,
    y = diffusion_median,
    color = Group,
    fill = Group
  )
) +
  geom_ribbon(
    aes(
      ymin = diffusion_q1,
      ymax = diffusion_q3
    ),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(
    linewidth = 1
  ) +
  scale_color_manual(
    values = profile_group_colors
  ) +
  scale_fill_manual(
    values = profile_group_colors
  ) +
  facet_wrap(
    ~ Ligand,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = "Distance",
    y = "Diffusion",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "top"
  )


## Prepare scope data for representative ligands----
scope_rep_df <- scope_long %>%
  filter(
    Ligand %in% representative_ligands
  ) %>%
  mutate(
    Group = factor(
      Group,
      levels = group_levels
    ),
    Ligand = factor(
      Ligand,
      levels = representative_ligands
    )
  )

p_scope_box <- ggplot(
  scope_rep_df,
  aes(
    x = Group,
    y = scope,
    color = Group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.8,
    alpha = 0.8
  ) +
  scale_color_manual(
    values = profile_group_colors
  ) +
  facet_wrap(
    ~ Ligand,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Signaling scope"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "none"
  )


# Export ligand profile plots and source data.
ggsave(file.path(figure_dir, "kidney_representative_ligand_profiles.pdf"),
       plot = p_profile, width = 8, height = 12)
ggsave(file.path(figure_dir, "kidney_representative_ligand_group_profiles.pdf"),
       plot = p_profile_group, width = 8, height = 12)
ggsave(file.path(figure_dir, "kidney_representative_ligand_scope.pdf"),
       plot = p_scope_box, width = 8, height = 12)

write.csv(profile_df, file.path(source_data_dir, "kidney_representative_ligand_profiles.csv"),
          row.names = FALSE)
write.csv(profile_group_df, file.path(source_data_dir, "kidney_representative_ligand_group_profiles.csv"),
          row.names = FALSE)
write.csv(scope_rep_df, file.path(source_data_dir, "kidney_representative_ligand_scope.csv"),
          row.names = FALSE)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "06_LigandProfiles_sessionInfo.txt"))
