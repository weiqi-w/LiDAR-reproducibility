source("00_Functions.R", local=TRUE)
# Plot all, tumor and normal spatial LiDAR scores using the precomputed ligand scores.

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# Process samples----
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
      "spatial_region.rds"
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

  ## Prepare ligands----
  ligand_diff_sig <- ligand_diffusion %>%
    filter(diffusion_sig) %>%
    pull(Ligand) %>%
    intersect(
      colnames(score_mat)
    )

  ## Prepare coordinates----
  coord <-
    image_coordinates(data)

  coord$cell <- rownames(coord)

  metadata <- data[[]]

  sf_lowres <-
    data@images[["slice1"]]@
    scale.factors[["lowres"]]

  base_plotdata <- data.frame(
    cell = coord$cell,
    row = coord$imagecol * sf_lowres,
    col = -coord$imagerow * sf_lowres,
    tcn = metadata[
      match(
        coord$cell,
        rownames(metadata)
      ),
      "tcn"
    ]
  )

  if (
    any(is.na(base_plotdata$tcn))
  ) {
    stop(
      "Failed to align coordinates and metadata for ",
      sample_id
    )
  }

  if (!length(ligand_diff_sig)) {
    warning("No eligible ligands for spatial plots in ", sample_id)
    next
  }
  source_dir <- file.path(table_dir, sample_id, "spatial_lidar_scores")
  ensure_dir(source_dir)

  for(ligand in ligand_diff_sig) {
    plotdata_all <- base_plotdata
    plotdata_all$score <- score_mat[match(plotdata_all$cell,rownames(score_mat)),ligand]
    stopifnot(!anyNA(plotdata_all$score))
    write.csv(plotdata_all,file.path(source_dir,paste0(ligand,"_spatial_score.csv")),row.names=FALSE)
  }
  write.csv(data.frame(Ligand=ligand_diff_sig),file.path(table_dir,sample_id,"spatial_ligand_order.csv"),row.names=FALSE)
}
