source("00_Functions.R", local=TRUE)
library(Seurat)
library(dplyr)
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

  ## Save grouping source data ----
  sample_table_dir <- file.path(table_dir, sample_id)
  ensure_dir(sample_table_dir)
  write.csv(
    data.frame(cell = colnames(data), region = data$tcn,
               distance = data$avg_crossgroup_dist10,
               distance_group = as.character(data$dist_class_8grp)),
    file.path(sample_table_dir, "distance_group_source.csv"), row.names = FALSE
  )

  xy <- image_coordinates(data)
  z <- data.frame(cell=colnames(data),imagecol=xy$imagecol,imagerow=xy$imagerow,
                  region=data$tcn,distance_group=as.character(data$dist_class_8grp))
  write.csv(z,file.path(sample_table_dir,"region_spatial_source.csv"),row.names=FALSE)
  z$signed_distance <- ifelse(z$region=="c",NA_real_,ifelse(z$region=="n",-1,1)*data$avg_crossgroup_dist10)
  write.csv(z,file.path(sample_table_dir,"Supp_edge_signed_distance_source.csv"),row.names=FALSE)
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



