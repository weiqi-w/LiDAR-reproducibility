source("00_Functions.R", local=TRUE)
options(digits=7)
# Collect results from precomputed LiDAR objects.

library(dplyr)
library(purrr)
library(Matrix)

# Create output directories.
dir.create(diffusion_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(patient_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# Identify LiDAR samples----
sample_names <- selected_samples_qc
stopifnot(all(file.exists(file.path(lidar_dir,paste0(sample_names,"_lidardata.rds")))))
if (length(sample_names) == 0) {
  stop("No LiDAR result files found.")
}

# Initialize result lists----
Lidardata_diffusion <- list()
Lidardata_score <- list()
Lidardata_act <- list()

# Collect LiDAR results----
for (sample_name in sample_names) {
  message("Processing: ", sample_name)

  lidardata <- readRDS(
    file.path(lidar_dir, paste0(sample_name, "_lidardata.rds"))
  )

  ## Extract diffusion results----
  Lidardata_diffusion[[sample_name]] <- fit_compat(lidardata@Diffusion@ligand_diff)

  ## Extract LiDAR scores----
  Lidardata_score[[sample_name]] <- lidardata@Lidarscore@aggregated_score

  ## Extract ligand activity----
  Lidardata_act[[sample_name]] <- lidardata@Diffusion@ligand_act

  message(
    sample_name,
    ": ",
    nrow(Lidardata_diffusion[[sample_name]]),
    " ligands retained."
  )

  rm(lidardata)
  gc()
}

# Save collected results----
saveRDS(
  Lidardata_diffusion,
  file.path(intermediate_dir, "Lidardata_diffusion_list.rds")
)

saveRDS(
  Lidardata_score,
  file.path(intermediate_dir, "Lidardata_score_list.rds")
)

saveRDS(
  Lidardata_act,
  file.path(intermediate_dir, "Lidardata_act_list.rds")
)

## Build diffusion table----

diffusion_long <- imap_dfr(Lidardata_diffusion, ~ .x %>% mutate(Sample = .y, .before = 1))

saveRDS(diffusion_long, file.path(diffusion_dir, "ligand_diffusion_long.rds"))
write.csv(diffusion_long, file.path(diffusion_dir, "ligand_diffusion_long.csv"), row.names = FALSE)
# Save session info----
capture.output(
  sessionInfo(),
  file = file.path(log_dir, "03_collect_LiDAR_results_sessionInfo.txt")
)
