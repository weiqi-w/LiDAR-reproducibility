# Define project configuration, sample annotations, and downstream analysis helpers.
# Run from Figure2_HumanKidney/; execute this file before the numbered analysis scripts.

library(LiDAR)

library(dplyr)
library(ggplot2)

## Paths----
project_dir <- "2_LiDAR"
lidar_dir <- file.path(project_dir, "lidardata")

intermediate_dir <- file.path(project_dir, "data_intermediate")
diffusion_dir <- file.path(intermediate_dir, "diffusion")
scope_dir <- file.path(intermediate_dir, "scope")
association_dir <- file.path(intermediate_dir, "association")

figure_dir <- file.path(project_dir, "result", "figures")
table_dir <- file.path(project_dir, "result", "tables")
source_data_dir <- file.path(project_dir, "result", "source_data")

dir.create(diffusion_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(scope_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(association_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_data_dir, recursive = TRUE, showWarnings = FALSE)

## LiDAR parameters----
distance_bin <- 10
dist_threshold <- 50
scope_cutoff <- 0.01

## Sample information----
sample_info <- data.frame(
  ID = c(
    "Puck_200115_15",
    "Puck_200115_16",
    "Puck_200115_17",
    "Puck_200115_18",
    "Puck_200113_11",
    "Puck_200113_12",
    "Puck_200121_01",
    "Puck_200121_03",
    "Puck_200104_19",
    "Puck_200104_20",
    "Puck_200104_21",
    "Puck_200104_23"
  ),
  Disease = c(
    rep("injured", 4),
    rep("normal", 4),
    rep("DKD", 4)
  ),
  Region = c(
    "cortex", "cortex", "medulla", "medulla",
    "cortex", "cortex", "medulla", "medulla",
    "cortex", "cortex", "medulla", "medulla"
  ),
  Group = c(
    rep("Tumor Injury Kidney", 4),
    rep("Normal Kidney", 4),
    rep("Early Diabetic Kidney", 4)
  ),
  Label = c(
    paste0("Tumor Injury Kidney ", 1:4),
    paste0("Normal Kidney ", 1:4),
    paste0("Early Diabetic Kidney ", 1:4)
  ),
  stringsAsFactors = FALSE
)

## Group order----
group_levels <- c(
  "Normal Kidney",
  "Early Diabetic Kidney",
  "Tumor Injury Kidney"
)

## Colors ----
group_colors <- c(
  "Normal Kidney" = "#6C6EB0",
  "Early Diabetic Kidney" = "#379992",
  "Tumor Injury Kidney" = "#BB5561"
)

## Extract ligand diffusion profile----
get_ligand_diffusion_data <- function(ligand, diff_list, bin = 10, thres = 50) {
  all_data <- list()

  for (sample_id in names(diff_list)) {
    df <- diff_list[[sample_id]]
    sub_df <- df[which(df$Ligand == ligand), , drop = FALSE]
    if (nrow(sub_df) == 0) next

    ki <- sub_df$ki[1]
    n <- sub_df$n[1]
    r <- sub_df$r[1]
    p <- sub_df$p.value[1]

    p_diff <- plot_one_ligand_diff(
      ligand,
      ki,
      n,
      r,
      p,
      bin,
      thres
    )

    plot_data <- p_diff$data
    if (is.null(plot_data) || nrow(plot_data) == 0L) next
    if (!all(c("Distance", "Diffusion") %in% names(plot_data))) {
      stop("plot_one_ligand_diff() must return data with Distance and Diffusion columns.")
    }
    plot_data$ID <- sample_id
    plot_data$r <- r
    plot_data$p <- p

    all_data[[sample_id]] <- plot_data
  }

  if (length(all_data) == 0) return(NULL)

  dplyr::bind_rows(all_data)
}

## Calculate the first distance with a decay weight below the cutoff ----
analyze_scope <- function(all_data, cutoff = 0.01) {
  scope_table <- all_data %>%
    dplyr::filter(Diffusion < cutoff) %>%
    dplyr::group_by(ID) %>%
    dplyr::summarise(
      scope = min(Distance),
      .groups = "drop"
    )

  if (nrow(scope_table) == 0L) {
    return(list(scope_table = scope_table, min_scope = scope_table, max_scope = scope_table))
  }

  min_scope <- scope_table %>%
    dplyr::filter(scope == min(scope))

  max_scope <- scope_table %>%
    dplyr::filter(scope == max(scope))

  list(
    scope_table = scope_table,
    min_scope = min_scope,
    max_scope = max_scope
  )
}

## Calculate effective spatial ranges across samples ----
analyze_ligand_scope <- function(
    ligands,
    diff_list,
    bin = 10,
    thres = 50,
    cutoff = 0.01
) {
  results <- list()

  for (ligand in ligands) {
    all_data <- get_ligand_diffusion_data(
      ligand,
      diff_list,
      bin,
      thres
    )

    if (is.null(all_data)) {
      warning("No profile data for ligand: ", ligand)
      next
    }

    scope_res <- analyze_scope(
      all_data,
      cutoff = cutoff
    )

    if (nrow(scope_res$scope_table) == 0L) {
      warning("No cutoff crossing for ligand: ", ligand)
      next
    }

    results[[ligand]] <- scope_res$scope_table
  }

  if (length(results) == 0L) stop("No effective spatial ranges could be calculated.")

  scope_long <- purrr::map_dfr(
    names(results),
    function(ligand) {
      df <- results[[ligand]]
      df$Ligand <- ligand
      df
    }
  )

  scope_wide <- scope_long %>%
    tidyr::pivot_wider(
      names_from = ID,
      values_from = scope
    )

  # Missing cutoff crossings remain NA; do not substitute the maximum distance.
  for (id in setdiff(names(diff_list), names(scope_wide))) {
    scope_wide[[id]] <- NA_real_
  }

  scope_summary <- scope_long %>%
    dplyr::group_by(Ligand) %>%
    dplyr::summarise(
      min_scope = min(scope, na.rm = TRUE),
      min_id = ID[which.min(scope)],
      max_scope = max(scope, na.rm = TRUE),
      max_id = ID[which.max(scope)],
      .groups = "drop"
    )

  list(
    long_table = scope_long,
    wide_table = scope_wide,
    scope_report = scope_summary
  )
}

## Extract ligand diffusion parameters----
extract_ligand_params <- function(
    diff_list,
    common_ligands,
    param = c("ki", "n")
) {
  dplyr::bind_rows(
    lapply(
      names(diff_list),
      function(id) {
        diff_list[[id]] %>%
          dplyr::filter(
            Ligand %in% common_ligands
          ) %>%
          dplyr::select(
            Ligand,
            dplyr::all_of(param)
          ) %>%
          dplyr::right_join(
            data.frame(
              Ligand = common_ligands
            ),
            by = "Ligand"
          ) %>%
          dplyr::arrange(
            factor(
              Ligand,
              levels = common_ligands
            )
          ) %>%
          dplyr::mutate(Sample = id)
      }
    )
  ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(param),
      names_to = "Param",
      values_to = "Value"
    ) %>%
    tidyr::unite(
      "Ligand_Param",
      Ligand,
      Param,
      sep = "_"
    ) %>%
    tidyr::pivot_wider(
      names_from = Ligand_Param,
      values_from = Value
    )
}

## Compare signaling scope between groups----
find_markers_one_vs_all <- function(
    scope_long,
    ligand_col = "Ligand",
    group_col = "Group",
    value_col = "Diffusion",
    min_samples = 2,
    test_method = c("wilcox", "t"),
    log_eps = 1e-6
) {
  test_method <- match.arg(test_method)

  if (
    !all(
      c(
        ligand_col,
        group_col,
        value_col
      ) %in% colnames(scope_long)
    )
  ) {
    stop(
      "scope_long must contain: ",
      paste(
        c(
          ligand_col,
          group_col,
          value_col
        ),
        collapse = ", "
      )
    )
  }

  Lcol <- ligand_col
  Gcol <- group_col
  Vcol <- value_col

  groups <- unique(
    as.character(scope_long[[Gcol]])
  )

  ligands <- unique(
    as.character(scope_long[[Lcol]])
  )

  lig_list <- split(
    scope_long,
    scope_long[[Lcol]]
  )

  res_list <- vector(
    "list",
    length(ligands)
  )

  names(res_list) <- ligands

  for (i in seq_along(ligands)) {
    lig <- ligands[i]
    df_lig <- lig_list[[lig]]

    df_lig[[Gcol]] <- as.character(
      df_lig[[Gcol]]
    )

    vals <- df_lig[[Vcol]]

    per_group <- lapply(
      groups,
      function(g) {
        grp_vals <- vals[
          df_lig[[Gcol]] == g
        ]

        other_vals <- vals[
          df_lig[[Gcol]] != g
        ]

        n_grp <- sum(!is.na(grp_vals))
        n_other <- sum(!is.na(other_vals))

        out <- list(
          Ligand = lig,
          group = g,
          n_group = n_grp,
          n_other = n_other,
          mean_group = if (n_grp > 0) {
            mean(grp_vals, na.rm = TRUE)
          } else {
            NA_real_
          },
          mean_other = if (n_other > 0) {
            mean(other_vals, na.rm = TRUE)
          } else {
            NA_real_
          },
          mean_diff = NA_real_,
          log2FC = NA_real_,
          p_val = NA_real_,
          method = NA_character_
        )

        if (
          n_grp >= min_samples &&
          n_other >= min_samples
        ) {
          mg <- mean(
            grp_vals,
            na.rm = TRUE
          )

          mo <- mean(
            other_vals,
            na.rm = TRUE
          )

          out$mean_diff <- mg - mo

          out$log2FC <- log2(
            (mg + log_eps) /
              (mo + log_eps)
          )

          if (test_method == "wilcox") {
            p <- tryCatch(
              wilcox.test(
                grp_vals,
                other_vals,
                alternative = "two.sided",
                exact = FALSE
              )$p.value,
              error = function(e) NA_real_
            )

            out$p_val <- p
            out$method <- "wilcox"
          } else {
            p <- tryCatch(
              t.test(
                grp_vals,
                other_vals,
                alternative = "two.sided",
                var.equal = FALSE
              )$p.value,
              error = function(e) NA_real_
            )

            out$p_val <- p
            out$method <- "t.test"
          }
        }

        as.data.frame(
          out,
          stringsAsFactors = FALSE
        )
      }
    )

    res_list[[i]] <- do.call(
      rbind,
      per_group
    )
  }

  res_all <- do.call(
    rbind,
    res_list
  )

  res_all$n_group <- as.integer(
    res_all$n_group
  )

  res_all$n_other <- as.integer(
    res_all$n_other
  )

  res_all$mean_group <- as.numeric(
    res_all$mean_group
  )

  res_all$mean_other <- as.numeric(
    res_all$mean_other
  )

  res_all$mean_diff <- as.numeric(
    res_all$mean_diff
  )

  res_all$log2FC <- as.numeric(
    res_all$log2FC
  )

  res_all$p_val <- as.numeric(
    res_all$p_val
  )

  res_all <- res_all %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(
      p_adj = p.adjust(
        p_val,
        method = "fdr"
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      direction = dplyr::case_when(
        is.na(mean_diff) ~ NA_character_,
        mean_diff > 0 ~ "up",
        mean_diff < 0 ~ "down",
        TRUE ~ "no_change"
      )
    ) %>%
    dplyr::select(
      Ligand,
      group,
      n_group,
      n_other,
      mean_group,
      mean_other,
      mean_diff,
      log2FC,
      direction,
      method,
      p_val,
      p_adj
    )

  as.data.frame(res_all)
}

# Dendrogram helpers adapted from:
# https://atrebas.github.io/post/2019-06-08-lightweight-dendrograms/

dendro_data_k <- function(hc, k) {

  hcdata    <-  ggdendro::dendro_data(hc, type = "rectangle")
  seg       <-  hcdata$segments
  labclust  <-  cutree(hc, k)[hc$order]
  segclust  <-  rep(0L, nrow(seg))
  heights   <-  sort(hc$height, decreasing = TRUE)
  height    <-  mean(c(heights[k], heights[k - 1L]), na.rm = TRUE)

  for (i in 1:k) {
    xi      <-  hcdata$labels$x[labclust == i]
    idx1    <-  seg$x    >= min(xi) & seg$x    <= max(xi)
    idx2    <-  seg$xend >= min(xi) & seg$xend <= max(xi)
    idx3    <-  seg$yend < height
    idx     <-  idx1 & idx2 & idx3
    segclust[idx] <- i
  }

  idx                    <-  which(segclust == 0L)
  segclust[idx]          <-  segclust[idx + 1L]
  hcdata$segments$clust  <-  segclust
  hcdata$segments$line   <-  as.integer(segclust < 1L)
  hcdata$labels$clust    <-  labclust

  hcdata
}

set_labels_params <- function(nbLabels,
                              direction = c("tb", "bt", "lr", "rl"),
                              fan       = FALSE) {
  if (fan) {
    angle       <-  360 / nbLabels * 1:nbLabels + 90
    idx         <-  angle >= 90 & angle <= 270
    angle[idx]  <-  angle[idx] + 180
    hjust       <-  rep(0, nbLabels)
    hjust[idx]  <-  1
  } else {
    angle       <-  rep(0, nbLabels)
    hjust       <-  0
    if (direction %in% c("tb", "bt")) { angle <- angle + 45 }
    if (direction %in% c("tb", "rl")) { hjust <- 1 }
  }
  list(angle = angle, hjust = hjust, vjust = 0.5)
}
plot_ggdendro <- function(hcdata,
                          direction   = c("lr", "rl", "tb", "bt"),
                          fan         = FALSE,
                          scale.color = NULL,
                          branch.size = 1,
                          label.size  = 3,
                          nudge.label = 0.01,
                          expand.y    = 0.1) {

  direction <- match.arg(direction) # if fan = FALSE
  ybreaks   <- pretty(hcdata$segments$y, n = 5)
  ymax      <- max(hcdata$segments$y)

  ## branches
  p <- ggplot() +
    geom_segment(data         =  hcdata$segments,
                 aes(x        =  x,
                     y        =  y,
                     xend     =  xend,
                     yend     =  yend,
                     linetype =  factor(line),
                     colour   =  factor(clust)),
                 lineend      =  "round",
                 show.legend  =  FALSE,
                 size         =  branch.size)

  ## orientation
  if (fan) {
    p <- p +
      coord_polar(direction = -1) +
      scale_x_continuous(breaks = NULL,
                         limits = c(0, nrow(hcdata$labels))) +
      scale_y_reverse(breaks = ybreaks)
  } else {
    p <- p + scale_x_continuous(breaks = NULL)
    if (direction %in% c("rl", "lr")) {
      p <- p + coord_flip()
    }
    if (direction %in% c("bt", "lr")) {
      p <- p + scale_y_reverse(breaks = ybreaks)
    } else {
      p <- p + scale_y_continuous(breaks = ybreaks)
      nudge.label <- -(nudge.label)
    }
  }

  # labels
  labelParams <- set_labels_params(nrow(hcdata$labels), direction, fan)
  hcdata$labels$angle <- labelParams$angle

  p <- p +
    geom_text(data        =  hcdata$labels,
            aes(x       =  x,
                y       =  y,
                label   =  label,
                colour  =  Group,
                angle   =  angle),
            vjust       =  labelParams$vjust,
            hjust       =  labelParams$hjust,
            nudge_y     =  ymax * nudge.label,
            size        =  label.size,
            fontface    = "bold",
            show.legend =  FALSE)

  # colors and limits
  if (is.null(scale.color)) scale.color <- group_colors
  p <- p + scale_color_manual(values = scale.color)

  ylim <- -round(ymax * expand.y, 1)
  p    <- p + expand_limits(y = ylim)

  p
}

# Check PCA inputs without silently dropping ligands with missing values.
prepare_pca_matrix <- function(mat, description) {
  if (!is.numeric(mat)) stop(description, " must be a numeric matrix.")
  complete <- apply(mat, 2, function(x) all(is.finite(x)))
  keep <- complete & vapply(seq_len(ncol(mat)), function(j) {
    complete[j] && is.finite(sd(mat[, j])) && sd(mat[, j]) > 0
  }, logical(1))
  if (any(!keep)) message(description, ": excluded ", sum(!keep), " incomplete or constant features.")
  if (sum(keep) < 2L) stop(description, " has fewer than two variable columns.")
  mat[, keep, drop = FALSE]
}

# Convert enrichment ratios of the form numerator/denominator to numeric values.
parse_gene_ratio <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed = TRUE), function(parts) {
    if (length(parts) != 2L) return(NA_real_)
    vals <- suppressWarnings(as.numeric(parts))
    if (any(!is.finite(vals)) || vals[2] == 0) return(NA_real_)
    vals[1] / vals[2]
  }, numeric(1))
}
