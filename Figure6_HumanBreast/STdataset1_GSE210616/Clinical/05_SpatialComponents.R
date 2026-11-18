# Plot EFNB2 spatial components----

library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)

## Define output----

pdf_file <- file.path(
  figure_dir,
  paste0(target_ligand, "_lidar_components.pdf")
)

## Plot spatial components----

pdf(
  pdf_file,
  width = 16,
  height = 6,
  onefile = TRUE
)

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

  if(!file.exists(lidar_file)){
    lidar_file <- file.path(lidar_object_dir, paste0(sample_name, "_lidardata.rds"))
    if (!file.exists(lidar_file)) stop("Missing LiDAR object for ", sample_name)
  }

  lidardata <- tryCatch(
    readRDS(lidar_file),
    error = function(e){
      message(
        "Skip ",
        sample_name,
        ": failed to read LiDAR object."
      )
      NULL
    }
  )

  if(is.null(lidardata)){
    next
  }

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
    next
  }

  ## Prepare cell positions----

  cell_position <- get_cell_positions(
    lidardata
  )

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

  ligand_exp <- get_ligand_exp(
    lidardata,
    ligand_list = target_ligand,
    imp = FALSE
  )

  ligand_exp <- to_named_vector(
    ligand_exp,
    ligand = target_ligand
  )

  ## Extract ligand activity----

  ligand_act <- get_ligand_act(
    lidardata,
    ligand_list = target_ligand
  )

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

  ## Plot ligand expression----

  p_ligand_exp <- plot_spatial_score(
    plot_df,
    "ligand_exp",
    paste0(
      target_ligand,
      " expression"
    )
  ) +
    scale_color_viridis_c(
      option = "F",
      direction = -1,
      begin = 0,
      end = 0.95
    )

  ## Plot ligand activity----

  p_ligand_act <- plot_spatial_score(
    plot_df,
    "ligand_act",
    paste0(
      target_ligand,
      " activity (Z-score)"
    )
  ) +
    scale_color_gradientn(
      colors = colorRampPalette(
        c(
          "#355C9A",
          "#8FB9D4",
          "#F3F3F3",
          "#D98C8C",
          "#A63D40"
        )
      )(100)
    )

  ## Plot sender score----

  p_sender <- plot_spatial_score(
    plot_df,
    "sender_score",
    paste0(
      target_ligand,
      " Sender score"
    )
  ) +
    scale_color_gradientn(
      colors = colorRampPalette(
        c(
          "#DCEAF4",
          "#A6CEE3",
          "#6BAED6",
          "#3182BD",
          "#08519C",
          "#08306B"
        )
      )(100)
    )

  ## Plot receiver score----

  p_receiver <- plot_spatial_score(
    plot_df,
    "receiver_score",
    paste0(
      target_ligand,
      " Receiver score"
    )
  ) +
    scale_color_viridis_c(
      option = "G",
      direction = -1,
      begin = 0.3,
      end = 1
    )

  ## Combine plots----

  plot_list <- list(
    p_ligand_exp,
    p_ligand_act,
    p_sender,
    p_receiver
  )

  p_all <- wrap_plots(
    plot_list,
    ncol = 4
  ) +
    plot_annotation(
      title = sample_name,
      theme = theme(
        plot.title = element_text(
          size = 16,
          face = "bold",
          hjust = 0.5
        )
      )
    )

  print(p_all)
}

dev.off()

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
