# Plot LiDAR score heatmaps ordered by signed edge proximity and export heatmap source data.

library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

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
  distance_table <- readRDS(
    file.path(
      sample_intermediate_dir,
      "edge_distance.rds"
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

  ## Select ligands by coupling P-value ----
  ligand_top <- ligand_diffusion %>%
    arrange(p.value) %>%
    filter(
      p.value < ligand_p_cutoff
    ) %>%
    slice_head(
      n = n_heatmap_ligands
    ) %>%
    pull(Ligand) %>%
    intersect(
      colnames(score_mat)
    )

  if (!length(ligand_top)) {
    warning("No heatmap ligands for ", sample_id)
    next
  }

  ## Align metadata----
  distance_table <- distance_table[
    match(
      rownames(score_mat),
      distance_table$cell
    ),
  ]

  if (
    !identical(
      distance_table$cell,
      rownames(score_mat)
    )
  ) {
    stop(
      "Failed to align heatmap metadata for ",
      sample_id
    )
  }

  ## Prepare heatmap data----
  heatmat <- log10(
    score_mat[
      ,
      ligand_top,
      drop = FALSE
    ] + 1
  )

  if (
    region_clusters[[sample_id]]$transition
  ) {
    distance_use <-
      distance_table$avg_crossgroup_dist10_withc
  } else {
    distance_use <-
      distance_table$avg_crossgroup_dist10
  }

  # Transition spots keep their positive distance to the normal region for this heatmap.
  distance_signed <- ifelse(
    distance_table$tcn == "n",
    -distance_use,
    distance_use
  )

  order_idx <- order(
    distance_signed,
    na.last = TRUE
  )

  heatmat <- heatmat[
    order_idx,
    ,
    drop = FALSE
  ]

  region_sorted <-
    distance_table$tcn[
      order_idx
    ]

  ## Remove zero-variance ligands----
  ligand_sd <- apply(
    heatmat,
    2,
    sd,
    na.rm = TRUE
  )

  valid_ligands <-
    !is.na(ligand_sd) &
    ligand_sd > 0

  if (any(!valid_ligands)) {
    message(
      "Removed zero-variance ligands: ",
      paste(
        names(ligand_sd)[
          !valid_ligands
        ],
        collapse = ", "
      )
    )
  }

  heatmat <- heatmat[
    ,
    valid_ligands,
    drop = FALSE
  ]

  if (ncol(heatmat) == 0L) {
    warning("No variable heatmap ligands for ", sample_id)
    next
  }
  if (any(!is.finite(heatmat))) {
    stop("Non-finite heatmap scores for ", sample_id, "; check the precomputed scores.")
  }

  ## Scale ligands----
  heatmat_scaled <- t(
    scale(heatmat)
  )

  ## Prepare annotation----
  region_col <- region_colors[
    unique(region_sorted)
  ]

  col_anno <- columnAnnotation(
    Region = region_sorted,
    col = list(
      Region = region_col
    ),
    annotation_legend_param = list(
      title = "Region"
    )
  )

  color_fun <- colorRamp2(
    c(-2, 0, 2),
    heatmap_colors
  )

  ## Build heatmap----
  ht <- Heatmap(
    heatmat_scaled,
    name = "Score",
    col = color_fun,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    top_annotation = col_anno,
    row_title = "Ligands",
    column_title =
      "Cells (Sorted by distance to the edge)",
    heatmap_legend_param = list(
      title = "LiDAR score"
    ),
    row_names_gp = gpar(
      fontsize = 8
    ),
    column_names_gp = gpar(
      fontsize = 8
    )
  )

  ## Save heatmap inputs in the spatial ordering used for plotting ----
  sample_table_dir <- file.path(table_dir, sample_id)
  ensure_dir(sample_table_dir)
  ordered_metadata <- data.frame(cell = rownames(heatmat), region = region_sorted,
                                 distance = distance_use[order_idx],
                                 signed_distance = distance_signed[order_idx])
  write.csv(ordered_metadata, file.path(sample_table_dir, "ligand_edge_heatmap_annotation.csv"), row.names = FALSE)
  write.csv(as.matrix(heatmat), file.path(sample_table_dir, "ligand_edge_heatmap_log10.csv"))
  write.csv(heatmat_scaled, file.path(sample_table_dir, "ligand_edge_heatmap_scaled.csv"))

  ## Save heatmap----
  pdf(
    file.path(
      sample_figure_dir,
      "ligand_edge_heatmap.pdf"
    ),
    width = 8.8,
    height = 6.8
  )

  drawn_ht <- draw(
    ht,
    padding = unit(
      c(1, 1, 1, 1),
      "cm"
    )
  )

  dev.off()
  heatmap_row_order <- unlist(ComplexHeatmap::row_order(drawn_ht), use.names = FALSE)
  write.csv(data.frame(Ligand = rownames(heatmat_scaled)[heatmap_row_order]),
            file.path(sample_table_dir, "ligand_edge_heatmap_row_order.csv"), row.names = FALSE)

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "07_ligand_heatmap_",
        sample_id,
        ".txt"
      )
    )
  )
}
