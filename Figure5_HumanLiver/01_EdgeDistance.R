# Read precomputed LiDAR and spatial data, define regions, calculate edge distances and plot distance groups.

library(Seurat)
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
      data_dir[[sample_id]],
      lidar_file
    )
  )

  ## Assign regions----
  cfg <- region_clusters[[sample_id]]

  data <- assign_regions(
    data = data,
    tumor_clusters = cfg$tumor,
    normal_clusters = cfg$normal
  )

  ## Prepare ligand diffusion----
  ligand_diffusion <- lidardata@Diffusion@ligand_diff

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
  coord <- data@images[["slice1"]]@coordinates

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

# Define distance quartiles and plot the spatial regions ----
for (sample_id in samples) {

  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(
    intermediate_dir,
    sample_id
  )

  sample_figure_dir <- file.path(
    figure_dir,
    sample_id
  )

  ensure_dir(sample_figure_dir)

  ## Load data----
  data <- readRDS(
    file.path(
      sample_intermediate_dir,
      "spatial_region_distance.rds"
    )
  )

  has_transition <-
    region_clusters[[sample_id]]$transition

  ## Initialize groups----
  data$dist_class_8grp <- rep(NA_character_, ncol(data))
  if (has_transition) {
    data$dist_class_8grp[data$tcn == "c"] <- "Transition"
  }

  ## Assign tumor and normal quartiles----
  for (grp in c("t", "n")) {

    idx <- which(
      data$tcn == grp &
        !is.na(
          data$avg_crossgroup_dist10
        )
    )

    if (length(idx) == 0L) {
      stop("No finite edge distances for region ", grp, " in ", sample_id)
    }
    prefix <- toupper(grp)

    data$dist_class_8grp[idx] <-
      as.character(
        assign_distance_group(
          data$avg_crossgroup_dist10[idx],
          prefix
        )
      )
  }

  ## Set factor levels----
  if (has_transition) {

    group_levels <- c(
      paste0("N", 4:1),
      "Transition",
      paste0("T", 1:4)
    )

  } else {

    group_levels <- c(
      paste0("N", 4:1),
      paste0("T", 1:4)
    )
  }

  data$dist_class_8grp <- factor(
    data$dist_class_8grp,
    levels = group_levels
  )

  distance_colors <- make_distance_colors(
    has_transition
  )

  ## Plot region classification----
  p_region <- SpatialDimPlot(
    data,
    group.by = "tcn",
    pt.size.factor = 2.5,
    alpha = 1,
    image.alpha = 0
  ) +
    scale_fill_manual(
      values = region_colors,
      labels = c(
        "t" = "Tumor",
        "n" = "Normal",
        "c" = "Transition"
      )
    ) +
    guides(
      fill = guide_legend(
        title = "Region"
      )
    )

  ggsave(
    file.path(
      sample_figure_dir,
      "Region_legend.pdf"
    ),
    p_region,
    width = 3,
    height = 3
  )

  ggsave(
    file.path(
      sample_figure_dir,
      "Region.pdf"
    ),
    p_region + NoLegend(),
    width = 3,
    height = 3
  )

  ## Plot distance groups----
  p_distance <- SpatialDimPlot(
    data,
    group.by = "dist_class_8grp",
    label = TRUE,
    label.size = 3,
    label.box = FALSE,
    pt.size.factor = 3,
    alpha = 1,
    image.alpha = 0
  ) +
    scale_fill_manual(
      values = distance_colors
    ) +
    guides(
      fill = guide_legend(
        title = NULL
      )
    )

  ggsave(
    file.path(
      sample_figure_dir,
      "8Distancegroup_legend.pdf"
    ),
    p_distance,
    width = 3,
    height = 3
  )

  ggsave(
    file.path(
      sample_figure_dir,
      "8Distancegroup.pdf"
    ),
    p_distance + NoLegend(),
    width = 3,
    height = 3
  )

  ## Save grouping source data ----
  sample_table_dir <- file.path(table_dir, sample_id)
  ensure_dir(sample_table_dir)
  write.csv(
    data.frame(cell = colnames(data), region = data$tcn,
               distance = data$avg_crossgroup_dist10,
               distance_group = as.character(data$dist_class_8grp)),
    file.path(sample_table_dir, "distance_group_source.csv"), row.names = FALSE
  )

  ## Save data----
  saveRDS(
    data,
    file.path(
      sample_intermediate_dir,
      "spatial_distance_group.rds"
    )
  )

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "05_distance_grouping_",
        sample_id,
        ".txt"
      )
    )
  )
}

# Plot signed edge distance (transition spots have no signed distance) ----
for (sample_id in samples) {
  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(intermediate_dir, sample_id)
  sample_figure_dir <- file.path(figure_dir, sample_id)
  ensure_dir(sample_figure_dir)

  ## Load data----
  data <- readRDS(
    file.path(sample_intermediate_dir, "spatial_region_distance.rds")
  )

  ## Plot signed edge distance----
  p <- plot_signed_edge_distance(
    data = data,
    distance_var = "avg_crossgroup_dist10",
    raster_dpi = raster_dpi,
    normal_color = normal_color,
    tumor_color = tumor_color,
    transition_color = transition_color
  )

  ggsave(
    file.path(sample_figure_dir, "Supp_edge_signed_distance.pdf"),
    p,
    width = 3,
    height = 3
  )

  ## Save source data----
  coord <- data@images[["slice1"]]@coordinates
  coord$cell <- rownames(coord)

  metadata <- data[[]]

  source_data <- data.frame(
    cell = coord$cell,
    imagecol = coord$imagecol,
    imagerow = coord$imagerow,
    region = metadata[match(coord$cell, rownames(metadata)), "tcn"],
    distance = metadata[
      match(coord$cell, rownames(metadata)),
      "avg_crossgroup_dist10"
    ]
  )

  source_data$signed_distance <- ifelse(
    source_data$region == "n",
    -source_data$distance,
    ifelse(source_data$region == "t", source_data$distance, NA_real_)
  )

  sample_table_dir <- file.path(table_dir, sample_id)
  ensure_dir(sample_table_dir)

  write.csv(
    source_data,
    file.path(sample_table_dir, "Supp_edge_signed_distance_source.csv"),
    row.names = FALSE
  )
}

# Save session info----
capture.output(
  sessionInfo(),
  file = file.path(log_dir, "09_supp_edge_distance.txt")
)
