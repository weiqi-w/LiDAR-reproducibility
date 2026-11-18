# Plot ligand profiles at the tumor edge and standardized supplementary profiles.

library(dplyr)
library(ggplot2)
library(patchwork)

# Plot unscaled mean log10 scores and continuous distance profiles ----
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
      "spatial_distance_group.rds"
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
    intersect(colnames(score_mat))

  distance_colors <- make_distance_colors(
    region_clusters[[sample_id]]$transition
  )

  if (!length(ligand_diff_sig)) {
    warning("No eligible ligands for profiles in ", sample_id)
    next
  }
  source_dir <- file.path(table_dir, sample_id, "ligand_profiles")
  ensure_dir(source_dir)

  ## Generate plots----
  pdf(
    file.path(
      sample_figure_dir,
      "ccc_lineplot.pdf"
    ),
    width = 5,
    height = 5
  )

  for (ligand in ligand_diff_sig) {

    plotdata <- data.frame(
      cell = colnames(data),
      region = data$dist_class_8grp,
      distance =
        data$avg_crossgroup_dist10,
      tcn = data$tcn,
      score =
        score_mat[
          colnames(data),
          ligand
        ]
    )

    plotdata$region <- factor(
      plotdata$region,
      levels = names(distance_colors)
    )

    plotdata$log10_score <-
      log10(
        plotdata$score + 1
      )

    # Transition spots have no continuous signed distance, but contribute to regional means.
    plotdata$distance_signed <-
      ifelse(
        plotdata$tcn == "n",
        -plotdata$distance,
        plotdata$distance
      )

    ## Calculate regional means----
    means <- plotdata %>%
      group_by(region) %>%
      summarise(
        mean_score = mean(
          log10_score,
          na.rm = TRUE
        ),
        .groups = "drop"
      )

    means$region <- factor(
      means$region,
      levels = names(distance_colors)
    )

    if (!any(is.finite(means$mean_score))) {
      warning("No finite regional means for ", sample_id, ": ", ligand)
      next
    }

    write.csv(plotdata, file.path(source_dir, paste0(ligand, "_spot_profile.csv")), row.names = FALSE)
    write.csv(means, file.path(source_dir, paste0(ligand, "_regional_mean.csv")), row.names = FALSE)

    ymin <- min(
      means$mean_score,
      na.rm = TRUE
    )

    ymax <- max(
      means$mean_score,
      na.rm = TRUE
    )

    yrange <- ymax - ymin

    if (
      !is.finite(yrange) ||
      yrange == 0
    ) {
      yrange <- max(
        abs(c(ymin, ymax)),
        1
      ) * 0.1
    }

    ymin_plot <- ymin - 0.1 * yrange
    ymax_plot <- ymax + 0.1 * yrange

    ## Plot regional means----
    p_mean <- ggplot(
      means,
      aes(
        x = region,
        y = mean_score,
        color = region,
        group = 1
      )
    ) +
      geom_line(
        color = "#FBBA9F",
        linewidth = 1.2
      ) +
      geom_point(size = 3) +
      scale_color_manual(
        values = distance_colors
      ) +
      theme_test() +
      labs(
        x = "Region",
        y = paste0(
          "log10(",
          ligand,
          " + 1)"
        ),
        title = paste(
          "Average LiDAR score of",
          ligand,
          "across regions"
        )
      ) +
      coord_cartesian(
        ylim = c(
          ymin_plot,
          ymax_plot
        )
      ) +
      theme(
        axis.text.x = element_text(
          angle = 0,
          hjust = 0.5
        ),
        legend.position = "none"
      )

    ## Plot continuous distance----
    p_spot <- ggplot(
      plotdata,
      aes(
        x = distance_signed,
        y = log10_score,
        color = region
      )
    ) +
      geom_point(alpha = 0.6) +
      geom_smooth(
        color = "#FA694A",
        se = FALSE,
        linewidth = 1.2
      ) +
      scale_color_manual(
        values = distance_colors
      ) +
      theme_test() +
      labs(
        x = "Distance to the edge",
        y = paste0(
          "log10(",
          ligand,
          " + 1)"
        ),
        title = paste(
          "LiDAR score of",
          ligand,
          "across tumor edge"
        )
      ) +
      theme(
        axis.text.x = element_text(
          angle = 0,
          hjust = 0.5
        ),
        legend.position = "none"
      )

    print(
      p_spot /
        p_mean +
        plot_layout(
          heights = c(1.5, 1)
        )
    )
  }

  dev.off()

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "06_ligand_edge_profiles_",
        sample_id,
        ".txt"
      )
    )
  )
}

# Prepare directories----
supp_figure_dir <- file.path(figure_dir, "supplementary")
supp_table_dir <- file.path(table_dir, "supplementary")

ensure_dir(supp_figure_dir)
ensure_dir(supp_table_dir)

# Plot supplementary within-ligand standardized mean profiles ----
for (sample_id in samples) {
  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(intermediate_dir, sample_id)

  ## Load data----
  data <- readRDS(
    file.path(
      sample_intermediate_dir,
      "spatial_distance_group.rds"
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

  association <- readRDS(
    file.path(
      sample_intermediate_dir,
      "ligand_distance_association.rds"
    )
  )

  ## Check score matrix----
  if (is.null(rownames(score_mat))) {
    stop(
      "LiDAR score matrix has no row names for ",
      sample_id,
      "."
    )
  }

  if (!all(colnames(data) %in% rownames(score_mat))) {
    stop(
      "Some Seurat cells are missing from the LiDAR score matrix for ",
      sample_id,
      "."
    )
  }

  score_mat <- score_mat[
    colnames(data),
    ,
    drop = FALSE
  ]

  ## Save all ligand association results before selection----
  all_ligand_selection_table <- association %>%
    filter(
      region %in% c("t", "n")
    ) %>%
    select(
      Ligand,
      region,
      rho,
      diffusion_r,
      diffusion_p,
      diffusion_sig
    )

  write.csv(
    all_ligand_selection_table,
    file.path(
      supp_table_dir,
      paste0(
        "Supp_all_ligand_profile_selection_",
        sample_id,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  ## Select edge-associated ligands----
  n_profile_each_side <- ceiling(
    n_profile_ligands / 2
  )

  profile_ligands_t <- association %>%
    filter(
      diffusion_sig,
      region == "t",
      !is.na(rho),
      rho < cor_cutoff
    ) %>%
    arrange(rho) %>%
    slice_head(
      n = n_profile_each_side
    ) %>%
    pull(Ligand)

  profile_ligands_n <- association %>%
    filter(
      diffusion_sig,
      region == "n",
      !is.na(rho),
      rho < cor_cutoff
    ) %>%
    arrange(rho) %>%
    slice_head(
      n = n_profile_each_side
    ) %>%
    pull(Ligand)

  ## Add main-figure ligands----
  profile_ligands <- unique(c(
    edge_ligands_highlight,
    profile_ligands_t,
    profile_ligands_n
  ))

  profile_ligands <- intersect(
    profile_ligands,
    colnames(score_mat)
  )

  if (length(profile_ligands) == 0) {
    warning(
      "No ligands selected for ",
      sample_id,
      "."
    )
    next
  }

  message(
    sample_id,
    ": selected ",
    length(profile_ligands),
    " ligands."
  )

  ## Prepare ligand selection table----
  selection_table <- association %>%
    filter(
      Ligand %in% profile_ligands,
      region %in% c("t", "n")
    ) %>%
    select(
      Ligand,
      region,
      rho,
      diffusion_r,
      diffusion_p,
      diffusion_sig
    ) %>%
    mutate(
      selected_tumor =
        Ligand %in% profile_ligands_t,
      selected_normal =
        Ligand %in% profile_ligands_n,
      main_figure =
        Ligand %in% edge_ligands_highlight
    )

  write.csv(
    selection_table,
    file.path(
      supp_table_dir,
      paste0(
        "Supp_ligand_profile_selection_",
        sample_id,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  ## Subset score matrix----
  score_mat_use <- score_mat[
    ,
    profile_ligands,
    drop = FALSE
  ]

  ## Prepare metadata----
  metadata <- data.frame(
    cell = colnames(data),
    region = data$dist_class_8grp,
    stringsAsFactors = FALSE
  )

  ## Prepare long-format scores----
  score_long <- data.frame(
    cell = rep(
      rownames(score_mat_use),
      times = ncol(score_mat_use)
    ),
    Ligand = rep(
      colnames(score_mat_use),
      each = nrow(score_mat_use)
    ),
    score = as.vector(as.matrix(score_mat_use)),
    stringsAsFactors = FALSE
  )

  score_long <- score_long %>%
    left_join(
      metadata,
      by = "cell"
    )

  if (any(is.na(score_long$region))) {
    message(
      sample_id,
      ": removing ",
      sum(is.na(score_long$region)),
      " ligand-cell observations without distance group."
    )
  }

  ## Calculate regional mean profiles----
  profile_data <- score_long %>%
    filter(
      !is.na(region),
      !is.na(score)
    ) %>%
    mutate(
      log10_score = log10(score + 1)
    ) %>%
    group_by(
      Ligand,
      region
    ) %>%
    summarise(
      mean_score = mean(
        log10_score,
        na.rm = TRUE
      ),
      n_cells = n(),
      .groups = "drop"
    )

  if (!nrow(profile_data)) {
    warning("No valid regional scores for ", sample_id)
    next
  }

  ## Scale within each ligand----
  profile_data <- profile_data %>%
    group_by(Ligand) %>%
    mutate(
      mean_score_mean = mean(
        mean_score,
        na.rm = TRUE
      ),
      mean_score_sd = sd(
        mean_score,
        na.rm = TRUE
      ),
      mean_score_z = ifelse(
        is.na(mean_score_sd) |
          mean_score_sd == 0,
        0,
        (mean_score - mean_score_mean) /
          mean_score_sd
      )
    ) %>%
    ungroup() %>%
    select(
      -mean_score_mean,
      -mean_score_sd
    )

  ## Set region order----
  if (
    region_clusters[[sample_id]]$transition
  ) {
    region_levels <- c(
      "N4",
      "N3",
      "N2",
      "N1",
      "Transition",
      "T1",
      "T2",
      "T3",
      "T4"
    )
  } else {
    region_levels <- c(
      "N4",
      "N3",
      "N2",
      "N1",
      "T1",
      "T2",
      "T3",
      "T4"
    )
  }

  profile_data$region <- factor(
    profile_data$region,
    levels = region_levels
  )

  ## Order ligands by strongest edge association----
  ligand_order <- association %>%
    filter(
      Ligand %in% profile_ligands,
      region %in% c("t", "n"),
      !is.na(rho)
    ) %>%
    group_by(Ligand) %>%
    summarise(
      min_rho = min(
        rho,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(min_rho) %>%
    pull(Ligand)

  remaining_ligands <- setdiff(
    profile_ligands,
    ligand_order
  )

  ligand_order <- c(
    ligand_order,
    remaining_ligands
  )

  profile_data$Ligand <- factor(
    profile_data$Ligand,
    levels = ligand_order
  )

  ## Prepare distance colors----
  distance_colors <- make_distance_colors(
    region_clusters[[sample_id]]$transition
  )

  ## Save profile source data----
  source_data <- profile_data %>%
    mutate(
      Ligand = as.character(Ligand),
      region = as.character(region)
    ) %>%
    arrange(
      match(Ligand, ligand_order),
      match(region, region_levels)
    )

  write.csv(
    source_data,
    file.path(
      supp_table_dir,
      paste0(
        "Supp_ligand_edge_profiles_",
        sample_id,
        ".csv"
      )
    ),
    row.names = FALSE
  )

  ## Plot ligand profiles----
  p <- plot_ligand_profiles(
    profile_data = profile_data,
    colors = distance_colors,
    ncol = profile_ncol
  )

  ## Save figure----
  n_rows <- ceiling(
    length(profile_ligands) /
      profile_ncol
  )

  figure_height <- max(
    3,
    n_rows * 1
  )

  ggsave(
    file.path(
      supp_figure_dir,
      paste0(
        "Supp_ligand_edge_profiles_",
        sample_id,
        ".pdf"
      )
    ),
    p,
    width = 8,
    height = figure_height
  )
}

# Save session info----
capture.output(
  sessionInfo(),
  file = file.path(
    log_dir,
    "11_supp_ligand_profiles.txt"
  )
)
