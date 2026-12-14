source("00_Functions.R", local=TRUE)
options(digits=7)
# Plot EFNB2 spatial components----

library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)

selected_sample <- intersect(selected_sample, selected_samples_qc)
if(!length(selected_sample)) stop("No selected example sample passes QC.")
write.csv(data.frame(Sample=selected_sample),file.path(figure_dir,"EFNB2_lidar_components_sample_order.csv"),row.names=FALSE)
## Define output----

pdf_file <- file.path(
  figure_dir,
  paste0(target_ligand, "_lidar_components.pdf")
)

## Plot spatial components----



for(i in seq_along(selected_sample)){

  sample_name <- selected_sample[i]

  message(
    "Processing ",
    sample_name,
    " (",
    i,
    "/",
    length(selected_sample),
    ")"
  )

  ## Load LiDAR object----

  lidar_file <- file.path(
    lidar_object_dir,
    paste0(sample_name, "_lidardata_pairwise.rds")
  )

  lidardata <- readRDS(lidar_file)
  ligand_names <- tryCatch(
    rownames(
      lidardata@Lidarscore@sender_score
    ),
    error = function(e) NULL
  )

  if(
    is.null(ligand_names) ||
    !target_ligand %in% ligand_names
  ){
    message(
      "Skip ",
      sample_name,
      ": ",
      target_ligand,
      " not found."
    )
    stop("EFNB2 scores missing for selected example ",sample_name)
  }

  ## Prepare cell positions----

  cell_position <- tryCatch(LiDAR::GetCoords(lidardata), error=function(e) {
    pos <- lidardata@Image@pos
    pairs <- list(c("x","y"),c("imagecol","imagerow"),c("col","row"))
    good <- which(vapply(pairs,function(z) all(z %in% names(pos)),logical(1)))
    if(!length(good))stop("Unknown historical coordinate columns: ",paste(names(pos),collapse=", "))
    z <- pairs[[good[1]]]
    data.frame(cell=rownames(pos),x=pos[[z[1]]],y=pos[[z[2]]],stringsAsFactors=FALSE)
  })

  if(!"cell" %in% colnames(cell_position)){
    stop(
      "cell_position must contain column 'cell'."
    )
  }

  coords <- as.matrix(
    cell_position[, c("x", "y")]
  )

  # Minimum positive inter-spot distance; deduplicate coordinates before nearest-neighbor search.
  unique_coords <- unique(coords)
  if (nrow(unique_coords) < 2L || any(!is.finite(unique_coords))) stop("Invalid spatial coordinates.")
  min_dist <- min(RANN::nn2(unique_coords, k = 2)$nn.dists[, 2])
  if (!is.finite(min_dist) || min_dist <= 0) stop("Invalid minimum spot distance.")

  cell_position <- cell_position %>%
    mutate(
      x = x / min_dist,
      y = y / min_dist
    )

  ## Extract sender score----

  sender_score <- lidardata@Lidarscore@sender_score[
    target_ligand,
    ,
    drop = FALSE
  ]

  sender_score <- to_named_vector(
    sender_score,
    ligand = target_ligand
  )

  ## Extract receiver score----

  receiver_score <- lidardata@Lidarscore@receiver_score[
    target_ligand,
    ,
    drop = FALSE
  ]

  receiver_score <- to_named_vector(
    receiver_score,
    ligand = target_ligand
  )

  ## Extract ligand expression----

  ligand_exp <- lidardata@Data@ligand_exp[target_ligand,,drop=FALSE]

  ligand_exp <- to_named_vector(
    ligand_exp,
    ligand = target_ligand
  )

  ## Extract ligand activity----

  ligand_act <- lidardata@Diffusion@ligand_act

  ligand_act <- to_named_vector(
    ligand_act,
    ligand = target_ligand
  )

  ligand_act <- setNames(
    as.numeric(
      scale(ligand_act)
    ),
    names(ligand_act)
  )

  for (v in list(sender_score, receiver_score, ligand_exp, ligand_act)) {
    if (!all(cell_position$cell %in% names(v))) stop("Unmatched spatial scores for ", sample_name)
  }

  ## Build plotting data----

  plot_df <- cell_position %>%
    mutate(
      sender_score = sender_score[
        match(cell, names(sender_score))
      ],
      receiver_score = receiver_score[
        match(cell, names(receiver_score))
      ],
      ligand_exp = ligand_exp[
        match(cell, names(ligand_exp))
      ],
      ligand_act = ligand_act[
        match(cell, names(ligand_act))
      ]
    )

  plot_data_out <- plot_df %>%
    dplyr::select(
      cell,
      x,
      y,
      ligand_exp,
      ligand_act,
      sender_score,
      receiver_score
    )

  write.csv(
    plot_data_out,
    file.path(
      figure_dir,
      paste0(sample_name, "_",
        target_ligand, "_lidar_components_sourcedata.csv"
      )
    ),
    row.names = FALSE
  )

}

## Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "06_plot_EFNB2_LiDAR_sessionInfo.txt"
  )
)
