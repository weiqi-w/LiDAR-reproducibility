source("00_Functions.R")
# Read precomputed LiDAR results, reconstruct curves, and calculate effective spatial ranges.

library(dplyr)
library(qs)
loadNamespace("LiDAR")

## Select samples----
group_ids <- sample_info %>%
  filter(
    Region %in% c("medulla", "cortex"),
    Disease %in% c(
      "injured",
      "DKD",
      "normal"
    )
  ) %>%
  pull(ID)

## Read LiDAR results----
diff_across_sample <- list()

for (sample_id in group_ids) {
  message("Reading: ", sample_id)
  lidar_data <- qs::qread(fit_path(sample_id))
  diff <- kidney_fit(lidar_data)
  rm(lidar_data)
  gc()
  diff_across_sample[[sample_id]] <- diff
}

## Find common ligands----
ligand_lists <- lapply(
  diff_across_sample,
  function(df) df$Ligand
)

common_ligands <- Reduce(
  intersect,
  ligand_lists
)

if (length(common_ligands) == 0L) stop("No common ligands found.")

message(
  "Common ligands: ",
  length(common_ligands)
)

## Save intermediate data----
saveRDS(
  diff_across_sample,
  file.path(
    diffusion_dir,
    "ligand_diffusion_across_samples.rds"
  )
)

saveRDS(
  common_ligands,
  file.path(
    diffusion_dir,
    "common_ligands.rds"
  )
)

## Save tables----
write.csv(
  sample_info,
  file.path(
    table_dir,
    "sample_information.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    Ligand = common_ligands
  ),
  file.path(
    table_dir,
    "common_ligands.csv"
  ),
  row.names = FALSE
)

## Collect all ligand profiles----
profile_list <- lapply(
  common_ligands,
  function(ligand) {
    df <- get_ligand_diffusion_data(
      ligand,
      diff_across_sample
    )

    if (is.null(df)) return(NULL)

    df$Ligand <- ligand
    df
  }
)

all_profiles <- bind_rows(profile_list)

## Calculate effective spatial ranges for all common ligands ----
scope_data <- analyze_ligand_scope(
  common_ligands,
  diff_across_sample
)

scope_long <- scope_data$long_table
scope_wide <- scope_data$wide_table
scope_report <- scope_data$scope_report

## Add sample labels----
scope_long_annotated <- scope_long %>%
  left_join(
    sample_info,
    by = "ID"
  )

scope_wide_label <- scope_wide

colnames(scope_wide_label) <- c(
  "Ligand",
  sample_info$Label[
    match(
      colnames(scope_wide)[-1],
      sample_info$ID
    )
  ]
)

## Extract ki and n----
param_df <- extract_ligand_params(
  diff_across_sample,
  common_ligands,
  param = c("ki", "n")
)

## Save intermediate data----
saveRDS(
  scope_data,
  file.path(
    scope_dir,
    "ligand_scope.rds"
  )
)

saveRDS(
  param_df,
  file.path(
    scope_dir,
    "ligand_parameters.rds"
  )
)

## Save tables----
write.csv(
  scope_long_annotated,
  file.path(
    table_dir,
    "ligand_scope_long.csv"
  ),
  row.names = FALSE
)

write.csv(
  scope_wide_label,
  file.path(
    table_dir,
    "ligand_scope_matrix.csv"
  ),
  row.names = FALSE
)

write.csv(
  scope_report,
  file.path(
    table_dir,
    "ligand_scope_summary.csv"
  ),
  row.names = FALSE
)

## Save source data----
write.csv(
  all_profiles,
  file.path(
    source_data_dir,
    "kidney_ligand_diffusion_profiles.csv"
  ),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "03_LigandScope_sessionInfo.txt"))
