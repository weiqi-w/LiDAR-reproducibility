source("00_Functions.R", local=TRUE)
# Read precomputed LiDAR and spatial data, define regions, calculate edge distances and plot distance groups.

library(Seurat)
library(LiDAR)
library(dplyr)
library(RANN)
library(ggplot2)
library(ggrastr)

# Prepare directories----
ensure_dir(intermediate_dir)
ensure_dir(log_dir)

# Read precomputed data and assign the analysis regions ----
for (sample_id in samples) {

  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(
    intermediate_dir,
    sample_id
  )

  ensure_dir(sample_intermediate_dir)

  ## Load data----
  data <- readRDS(
    file.path(
      data_dir[[sample_id]],
      data_file
    )
  )

  lidardata <- readRDS(
    file.path(
      sample_intermediate_dir,
      lidar_file
    )
  )

  ## Assign regions----
  data <- assign_regions(data,sample_id)

  ## Prepare ligand diffusion----
  ligand_diffusion <- lidardata@Diffusion@ligand_diff
  if (!"r" %in% names(ligand_diffusion)) ligand_diffusion$r <- ligand_diffusion$coupling

  ligand_diffusion <- ligand_diffusion %>%
    mutate(
      diffusion_sig =
        p.value < ligand_p_cutoff &
        r > ligand_r_cutoff
    )

  ## Align LiDAR scores----
  score_mat <- lidardata@Lidarscore@aggregated_score
  if (anyDuplicated(ligand_diffusion$Ligand) || anyDuplicated(colnames(score_mat))) {
    stop("Duplicate ligand identifiers in LiDAR results for ", sample_id)
  }

  score_mat <- align_score_matrix(
    score_mat,
    colnames(data)
  )

  ## Save results----
  saveRDS(
    data,
    file.path(
      sample_intermediate_dir,
      "spatial_region.rds"
    )
  )

  saveRDS(
    ligand_diffusion,
    file.path(
      sample_intermediate_dir,
      "ligand_diffusion.rds"
    )
  )

  saveRDS(
    score_mat,
    file.path(
      sample_intermediate_dir,
      "aggregated_score.rds"
    )
  )

  ## Save session info----
  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0("01_prepare_regions_", sample_id, ".txt")
    )
  )
}

# Calculate the mean distance to the 10 nearest opposite-region spots ----
for (sample_id in samples) {

  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(
    intermediate_dir,
    sample_id
  )

  ## Load data----
  data <- readRDS(
    file.path(
      sample_intermediate_dir,
      "spatial_region.rds"
    )
  )

  ## Prepare coordinates----
  coord <- image_coordinates(data)

  coord$cell <- rownames(coord)

  cell_metadata <- data[[]]

  coord$tcn <- cell_metadata[
    match(coord$cell, rownames(cell_metadata)),
    "tcn"
  ]

  if (any(is.na(coord$tcn))) {
    stop(
      "Failed to match region labels to coordinates for ",
      sample_id
    )
  }

  ## Split regions----
  t_cells <- coord %>%
    filter(tcn == "t")

  n_cells <- coord %>%
    filter(tcn == "n")

  ## Calculate tumor-normal distance in original image coordinates (not converted to micrometers) ----
  dist_t_to_n <- calculate_nearest_distance(
    t_cells,
    n_cells,
    k = k_edge
  )

  dist_n_to_t <- calculate_nearest_distance(
    n_cells,
    t_cells,
    k = k_edge
  )

  dist_main <- bind_rows(
    dist_t_to_n,
    dist_n_to_t
  )

  ## Add transition distance----
  if (region_clusters[[sample_id]]$transition) {

    c_cells <- coord %>%
      filter(tcn == "c")

    # Calculate transition-to-normal distance.
    dist_c_to_n <- calculate_nearest_distance(
      c_cells,
      n_cells,
      k = k_edge
    )

    dist_with_transition <- bind_rows(
      dist_main,
      dist_c_to_n
    )

  } else {

    dist_with_transition <- dist_main
  }

  ## Add distance to metadata----
  data$avg_crossgroup_dist10 <- dist_main$avg_distance[
    match(colnames(data), dist_main$cell)
  ]

  data$avg_crossgroup_dist10_withc <-
    dist_with_transition$avg_distance[
      match(
        colnames(data),
        dist_with_transition$cell
      )
    ]

  ## Prepare distance table----
  distance_table <- data.frame(
    cell = colnames(data),
    tcn = data$tcn,
    avg_crossgroup_dist10 =
      data$avg_crossgroup_dist10,
    avg_crossgroup_dist10_withc =
      data$avg_crossgroup_dist10_withc
  )

  ## Save results----
  saveRDS(
    distance_table,
    file.path(
      sample_intermediate_dir,
      "edge_distance.rds"
    )
  )

  saveRDS(
    data,
    file.path(
      sample_intermediate_dir,
      "spatial_region_distance.rds"
    )
  )

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "02_calculate_edge_distance_",
        sample_id,
        ".txt"
      )
    )
  )
}

