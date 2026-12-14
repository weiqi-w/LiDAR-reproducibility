source("00_Functions.R")
# Export representative ligand decay profiles and effective spatial ranges.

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

## dplyr::select representative ligands----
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
      diff_across_sample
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
          dplyr::select(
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
  "Normal Kidney" = "#6C6EB0",
  "Early Diabetic Kidney" = "#379992",
  "Tumor Injury Kidney" = "#BB5561"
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

write.csv(profile_df, file.path(source_data_dir, "kidney_representative_ligand_profiles.csv"),
          row.names = FALSE)
write.csv(profile_group_df, file.path(source_data_dir, "kidney_representative_ligand_group_profiles.csv"),
          row.names = FALSE)
write.csv(scope_rep_df, file.path(source_data_dir, "kidney_representative_ligand_scope.csv"),
          row.names = FALSE)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "08_LigandProfiles_sessionInfo.txt"))
