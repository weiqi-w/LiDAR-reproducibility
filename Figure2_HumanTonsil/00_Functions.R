# Define helper functions for ligand detection, diffusion analysis, and plotting.
# Run from Figure2_HumanTonsil/; execute this file before the numbered analysis scripts.

library(LiDAR)

library(dplyr)
library(ggplot2)

# Fraction of spatial units with detectable expression.
calc_pct <- function(exp) {
  pct <- rowSums(exp > 0) / ncol(exp)
  return(pct)
}

# Ligand diffusion analysis and plotting ----
# Filter ligands ----
filter_ligand_diff <- function(lidardata, gene_pct, core_pct,
                               secreted_ligand, membrane_ligand,
                               pct_threshold = 0.001, r_threshold = NULL,
                               r_n = NULL, p_threshold = 0.001) {
  ligand_diff <- lidardata@Diffusion@ligand_diff
  stopifnot(!anyNA(gene_pct$gene), !anyDuplicated(gene_pct$gene),
            !anyNA(core_pct$gene), !anyDuplicated(core_pct$gene))

  ligand_diff <- ligand_diff %>%
    left_join(gene_pct, by = c("Ligand" = "gene")) %>%
    left_join(core_pct, by = c("Ligand" = "gene"))

  ligand_diff <- ligand_diff %>%
    mutate(Type = case_when(
      Ligand %in% secreted_ligand ~ "Secreted",
      Ligand %in% membrane_ligand ~ "Membrane",
      TRUE ~ ""
    )) %>%
    filter(Type != "", pct > pct_threshold, re_pct > pct_threshold, p.value < p_threshold)

  # Apply an optional coupling threshold.
  if (!is.null(r_threshold)) {
    ligand_diff <- ligand_diff %>%
      filter(r > r_threshold)
  }

  # Optionally retain the top-ranked ligands.
  if (!is.null(r_n)) {
    ligand_diff <- ligand_diff %>%
      arrange(desc(r)) %>%
      head(r_n)
  }
  return(ligand_diff)
}

# Reconstruct diffusion curves ----
analyze_ligand_diff <- function(df, bin, thres) {

  if (nrow(df) == 0L) {
    stop("No ligands passed the filtering criteria.")
  }
  all_curve <- list()

  for (i in seq_len(nrow(df))) {
    ligand <- df$Ligand[i]
    ki <- df$ki[i]
    n <- df$n[i]
    type <- df$Type[i]

    thres_adj <- thres + 1
    dist <- 0:((thres_adj - 1) * bin)

    # diffusion curve
    one_curve <- 1 / (1 + ((dist / ((thres_adj - 1) * bin)) / ki)^n)

    # normalize
    curve_norm <- round((one_curve - min(one_curve)) /
                          (max(one_curve) - min(one_curve)), 3)

    plotdata <- data.frame(
      Ligand = ligand,
      Type = type,
      Distance = dist,
      Diffusion = curve_norm
    )

    all_curve[[i]] <- plotdata
  }

  curve_df <- bind_rows(all_curve)
  return(curve_df)
}

# Plot diffusion profiles ----
# curve plot
plot_curve <- function(curve_df) {
  ggplot(curve_df, aes(x = Distance, y = Diffusion,
                       color = Type, group = Ligand)) +
    geom_line(size = 1) +
    geom_point(size = 0.5) +
    theme_Lidar1(ratio = 2) +
    labs(title = "Ligand diffusion",
         x = "Distance", y = "Diffusion")
}

# Distribution at selected distance quantiles
plot_quantile_box <- function(df, n_bins = 10) {
  # Select observed distance values matching the quantile cut points (not intervals).
  quantiles <- quantile(df$Distance, probs = seq(0, 1, length.out = n_bins + 1))
  df_quantile <- df[df$Distance %in% quantiles, ]
  df_quantile$Quantile <- factor(round(df_quantile$Distance, 3))

  # Compute median per Quantile & Type
  df_median <- df_quantile %>%
    group_by(Quantile, Type) %>%
    summarise(med = median(Diffusion, na.rm = TRUE), .groups = "drop")

  # Plot
  ggplot(df_quantile, aes(x = Quantile, y = Diffusion, fill = Type)) +
    # Individual ligand values
    geom_point(size = 0.8, alpha = 0.3, color = "grey60", shape = 16, stroke = 0,
               position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8)) +

    # Distribution by ligand type
    geom_boxplot(width = 0.8,
                 position = position_dodge(width = 0.8),
                 outlier.shape = NA,
                 color = "grey80",
                 alpha = 0.3
    ) +

    # Connect type-specific medians
    geom_line(data = df_median, size = 1,
              aes(x = Quantile, y = med, color = Type, group = Type),
              position = position_dodge(width = 0.8)) +
    geom_point(data = df_median, size = 1.1,
               aes(x = Quantile, y = med, color = Type, group = Type),
               position = position_dodge(width = 0.8)) +

    theme_Lidar1() +
    scale_color_manual(values = c("Secreted" = "#1f78b4", "Membrane" = "#6a3d9a")) +
    scale_fill_manual(values = c("Secreted" = "#1f78b4", "Membrane" = "#6a3d9a")) +
    labs(x = "Distance (µm)", y = "Diffusion") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Optional boxplot of effective range
plot_min_distance <- function(curve_df, cutoff = 0.1) {
  df_min <- curve_df %>%
    filter(Diffusion < cutoff) %>%
    group_by(Ligand, Type) %>%
    summarise(MinDistance = min(Distance), .groups = "drop")

  ggplot(df_min, aes(x = Type, y = MinDistance, fill = Type)) +
    geom_boxplot(alpha = 0.4) +
    geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
    theme_Lidar1() +
    labs(x = "Ligand Type",
         y = paste0("Minimum Distance (Diffusion < ", cutoff, ")"),
         title = "Diffusion scope by Type")
}

plotdata_one_ligand_diff <- function(ligand_name, ki, n, r, p, bin = 10, thres = 10) {

  # Generate distance vector
  dist <- 0:((thres - 1) * bin)

  # Calculate Hill-type distance decay.
  one_ligand_diff <- 1 / (1 + ((dist / ((thres - 1) * bin)) / ki)^n)

  # Min-max normalization and rounding.
  diffusion_lidar <- round((one_ligand_diff - min(one_ligand_diff)) /
                             (max(one_ligand_diff) - min(one_ligand_diff)), 3)

  # Prepare data frame for plotting
  plotdata <- data.frame(Distance = dist,
                         Diffusion = diffusion_lidar)
}
