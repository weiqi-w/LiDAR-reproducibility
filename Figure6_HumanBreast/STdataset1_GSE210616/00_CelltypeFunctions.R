# Configure cell-type analyses and define downstream functions.
# Run from STdataset1_GSE210616/; execute Celltype/00_Functions.R before the corresponding analysis scripts.

library(dplyr)
library(Matrix)

# Match score vectors by ligand and spot identifiers.
to_named_vector <- function(x, ligand = NULL) {
  if (inherits(x, "Matrix") || is.matrix(x) || is.data.frame(x)) {
    row_match <- !is.null(ligand) && ligand %in% rownames(x)
    col_match <- !is.null(ligand) && ligand %in% colnames(x)
    if (row_match && col_match) stop("Ambiguous ligand axis.")
    if (row_match || (!col_match && nrow(x) == 1L)) {
      v <- as.numeric(as.matrix(x[if (row_match) match(ligand, rownames(x)) else 1L, , drop = FALSE]))
      names(v) <- colnames(x)
    } else if (col_match || ncol(x) == 1L) {
      v <- as.numeric(as.matrix(x[, if (col_match) match(ligand, colnames(x)) else 1L, drop = FALSE]))
      names(v) <- rownames(x)
    } else stop("Cannot identify ligand axis.")
  } else if (is.numeric(x)) {
    v <- x
  } else stop("Cannot convert object to named vector.")
  if (is.null(names(v)) || anyNA(names(v)) || any(!nzchar(names(v))) || anyDuplicated(names(v))) {
    stop("Missing or duplicated spot identifiers.")
  }
  v
}

# Project config----

## Paths----

source("../00_Common.R", local=TRUE)
cohort <- "STdataset1_GSE210616"
paths <- cohort_paths(cohort)
project_dir <- paths$root
intermediate_dir <- paths$intermediate
result_dir <- paths$plotdata
table_dir <- file.path(result_dir,"tables")
figure_dir <- file.path(result_dir,"figures")
log_dir <- paths$logs
lidar_object_dir <- lidar_dir <- file.path(intermediate_dir,"lidar_object")
diffusion_dir <- file.path(intermediate_dir,"ligand_diffusion")
patient_dir <- file.path(intermediate_dir,"patient_level")
association_dir <- file.path(intermediate_dir,"clinical_association")
clinical_file <- file.path(paths$intermediate,"meta_sample_clinical.csv")
c2l_major_raw_file <- file.path(paths$data,"cell2location_major.tsv")
c2l_minor_raw_file <- file.path(paths$data,"cell2location_minor.tsv")
patient_file <- file.path(patient_dir,"ligand_patient_max_coupling.rds")
sender_score_file <- file.path(diffusion_dir,"EFNB2_sender_score_list.rds")
receiver_score_file <- file.path(diffusion_dir,"EFNB2_receiver_score_list.rds")
pairwise_score_file <- file.path(diffusion_dir,"EFNB2_pairwise_score_list.rds")
c2l_major_file <- file.path(intermediate_dir,"c2l_major_list.rds")
c2l_minor_file <- file.path(intermediate_dir,"c2l_minor_list.rds")
selected_samples_qc <- get_selection(cohort)$Sample
invisible(lapply(c(lidar_object_dir,diffusion_dir,patient_dir,association_dir,table_dir,figure_dir),dir.create,recursive=TRUE,showWarnings=FALSE))

## Target ligand----

target_ligand <- "EFNB2"

## Hotspot parameters----

hotspot_high_quantile <- 0.90
hotspot_low_quantile <- 0.50

hotspot_min_high_spots <- 20
hotspot_min_low_spots <- 20

hotspot_pseudocount <- 1e-6

## Driver parameters----

driver_top_quantile <- 0.90
driver_n_perm <- 1000

driver_min_enrichment <- 1
driver_robust_enrichment <- 1.2

driver_min_effective_spots <- 10
driver_min_contribution <- 0.05

driver_min_common_prop <- 0.30
driver_delta_cutoff <- 0.20

## Pairwise parameters----

pairwise_exclude_self <- TRUE
pairwise_top_percentile <- 0.90

## Major cell-type colors----

major_colors <- c(
  "PVL" = "#605A7A",
  "Endothelial" = "#64718A",
  "CAFs" = "#678798",
  "Normal Epithelial" = "#699BA0",
  "Myeloid" = "#70AAA0",
  "Cancer Epithelial" = "#82B69B",
  "Plasmablasts" = "#9FC18F",
  "B-cells" = "#C1CB83",
  "T-cells" = "#DDD486"
)

## Minor-to-major mapping----

minor_to_major <- c(
  "B cells Memory" = "B-cells",
  "B cells Naive" = "B-cells",
  "CAFs MSC iCAF-like" = "CAFs",
  "CAFs myCAF-like" = "CAFs",
  "Cancer Basal SC" = "Cancer Epithelial",
  "Cancer Cycling" = "Cancer Epithelial",
  "Cancer Her2 SC" = "Cancer Epithelial",
  "Cancer LumA SC" = "Cancer Epithelial",
  "Cancer LumB SC" = "Cancer Epithelial",
  "Cycling PVL" = "PVL",
  "Cycling T-cells" = "T-cells",
  "Cycling_Myeloid" = "Myeloid",
  "DCs" = "Myeloid",
  "Endothelial ACKR1" = "Endothelial",
  "Endothelial CXCL12" = "Endothelial",
  "Endothelial Lymphatic LYVE1" = "Endothelial",
  "Endothelial RGS5" = "Endothelial",
  "Luminal Progenitors" = "Normal Epithelial",
  "Macrophage" = "Myeloid",
  "Mature Luminal" = "Normal Epithelial",
  "Monocyte" = "Myeloid",
  "Myoepithelial" = "Normal Epithelial",
  "NK cells" = "T-cells",
  "NKT cells" = "T-cells",
  "Plasmablasts" = "Plasmablasts",
  "PVL Differentiated" = "PVL",
  "PVL Immature" = "PVL",
  "T cells CD4+" = "T-cells",
  "T cells CD8+" = "T-cells"
)

## Reproducibility----

set.seed(1234)

normalize_rows <- function(x){

  rs <- rowSums(
    x,
    na.rm = TRUE
  )

  out <- matrix(
    0,
    nrow = nrow(x),
    ncol = ncol(x),
    dimnames = dimnames(x)
  )

  keep <- is.finite(rs) & rs > 0

  out[keep, ] <- x[
    keep,
    ,
    drop = FALSE
  ] / rs[keep]

  out
}

# Hotspot analysis functions----

## Calculate cell-type correlation----

calculate_celltype_cor <- function(
    score_list,
    c2l_list,
    samples = NULL,
    ligand = "EFNB2"
){

  if(is.null(samples)){
    samples <- intersect(
      names(score_list),
      names(c2l_list)
    )
  } else {
    samples <- Reduce(
      intersect,
      list(
        samples,
        names(score_list),
        names(c2l_list)
      )
    )
  }

  result_list <- list()

  for(sample_name in samples){

    message(
      "Correlation: ",
      sample_name
    )

    score <- to_named_vector(
      score_list[[sample_name]],
      ligand = ligand
    )

    c2l_mat <- c2l_list[[sample_name]]

    common_spots <- intersect(
      names(score),
      rownames(c2l_mat)
    )

    if(length(common_spots) < 3){
      next
    }

    score_use <- score[
      common_spots
    ]

    c2l_use <- c2l_mat[
      common_spots,
      ,
      drop = FALSE
    ]

    stat_list <- lapply(
      colnames(c2l_use),
      function(ct){

        cell_abundance <- as.numeric(
          c2l_use[, ct]
        )

        keep <- is.finite(score_use) &
          is.finite(cell_abundance)

        x <- score_use[keep]
        y <- cell_abundance[keep]

        if(
          length(x) < 3 ||
          length(unique(x)) < 2 ||
          length(unique(y)) < 2
        ){
          return(
            data.frame(
              sample = sample_name,
              cell_type = ct,
              n_spots = length(x),
              rho = NA_real_,
              p = NA_real_
            )
          )
        }

        cor_res <- suppressWarnings(
          cor.test(
            x,
            y,
            method = "spearman",
            exact = FALSE
          )
        )

        data.frame(
          sample = sample_name,
          cell_type = ct,
          n_spots = length(x),
          rho = unname(
            cor_res$estimate
          ),
          p = cor_res$p.value
        )
      }
    )

    result_list[[sample_name]] <- dplyr::bind_rows(
      stat_list
    ) %>%
      dplyr::mutate(
        FDR = p.adjust(
          p,
          method = "BH"
        )
      )
  }

  dplyr::bind_rows(
    result_list
  )
}

## Summarize correlation consistency----

summarise_cor_consistency <- function(df){

  summary_df <- df %>%
    dplyr::filter(
      is.finite(rho)
    ) %>%
    dplyr::group_by(
      cell_type
    ) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_rho = mean(
        rho,
        na.rm = TRUE
      ),
      median_rho = median(
        rho,
        na.rm = TRUE
      ),
      median_abs_rho = median(
        abs(rho),
        na.rm = TRUE
      ),
      positive_prop = mean(
        rho > 0,
        na.rm = TRUE
      ),
      negative_prop = mean(
        rho < 0,
        na.rm = TRUE
      ),
      sign_consistency = pmax(
        positive_prop,
        negative_prop
      ),
      direction = ifelse(
        median_rho >= 0,
        "Positive",
        "Negative"
      ),
      .groups = "drop"
    )

  test_df <- df %>%
    dplyr::filter(
      is.finite(rho)
    ) %>%
    dplyr::group_by(
      cell_type
    ) %>%
    dplyr::group_modify(
      ~ {

        if(
          nrow(.x) < 3 ||
          length(unique(.x$rho)) < 2
        ){
          return(
            data.frame(
              p = NA_real_
            )
          )
        }

        data.frame(
          p = wilcox.test(
            .x$rho,
            mu = 0,
            exact = FALSE
          )$p.value
        )
      }
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      FDR = p.adjust(
        p,
        method = "BH"
      )
    )

  summary_df %>%
    dplyr::left_join(
      test_df,
      by = "cell_type"
    ) %>%
    dplyr::arrange(
      dplyr::desc(sign_consistency),
      dplyr::desc(median_abs_rho)
    )
}

## Test spot correlation versus patient coupling----

test_celltype_cor_vs_r <- function(
    cor_df,
    clinical_df
){

  analysis_df <- cor_df %>%
    dplyr::left_join(
      clinical_df,
      by = c(
        "sample" = "GSE.ID"
      )
    ) %>%
    dplyr::filter(
      is.finite(rho),
      is.finite(r)
    )

  stat_df <- analysis_df %>%
    dplyr::group_by(
      cell_type
    ) %>%
    dplyr::group_modify(
      ~ {

        tmp <- .x

        if(
          nrow(tmp) < 4 ||
          length(unique(tmp$rho)) < 2 ||
          length(unique(tmp$r)) < 2
        ){
          return(
            data.frame(
              n = nrow(tmp),
              rho = NA_real_,
              p = NA_real_
            )
          )
        }

        res <- suppressWarnings(
          cor.test(
            tmp$rho,
            tmp$r,
            method = "spearman",
            exact = FALSE
          )
        )

        data.frame(
          n = nrow(tmp),
          rho = unname(
            res$estimate
          ),
          p = res$p.value
        )
      }
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      FDR = p.adjust(
        p,
        method = "BH"
      )
    ) %>%
    dplyr::arrange(
      dplyr::desc(abs(rho))
    )

  list(
    data = analysis_df,
    stats = stat_df
  )
}

## Calculate hotspot composition----

calculate_high_low_composition <- function(
    score_list,
    c2l_list,
    samples,
    ligand = "EFNB2",
    high_quantile = 0.90,
    low_quantile = 0.50,
    level = "major",
    min_high_spots = 20,
    min_low_spots = 20,
    pseudocount = 1e-6
){

  samples <- Reduce(
    intersect,
    list(
      samples,
      names(score_list),
      names(c2l_list)
    )
  )

  result_list <- list()

  for(sample_name in samples){

    message(
      "Hotspot ",
      level,
      ": ",
      sample_name
    )

    score <- to_named_vector(
      score_list[[sample_name]],
      ligand = ligand
    )

    c2l_mat <- c2l_list[[sample_name]]

    common_spots <- intersect(
      names(score),
      rownames(c2l_mat)
    )

    if(length(common_spots) < 3){
      next
    }

    score <- score[
      common_spots
    ]

    c2l_use <- c2l_mat[
      common_spots,
      ,
      drop = FALSE
    ]

    keep <- is.finite(score)

    score <- score[keep]

    c2l_use <- c2l_use[
      keep,
      ,
      drop = FALSE
    ]

    if (length(score) == 0L) next

    high_cut <- quantile(
      score,
      high_quantile,
      na.rm = TRUE
    )

    low_cut <- quantile(
      score,
      low_quantile,
      na.rm = TRUE
    )

    if (!is.finite(high_cut) || !is.finite(low_cut) || high_cut <= low_cut) {
      warning(sample_name, ": overlapping or invalid hotspot cutoffs; skipped.")
      next
    }
    high_idx <- score >= high_cut
    low_idx <- score <= low_cut

    if(
      sum(high_idx) < min_high_spots ||
      sum(low_idx) < min_low_spots
    ){
      message(
        "Skip ",
        sample_name,
        ": high=",
        sum(high_idx),
        ", low=",
        sum(low_idx)
      )
      next
    }

    c2l_dense <- as.matrix(
      c2l_use
    )

    storage.mode(
      c2l_dense
    ) <- "numeric"

    row_total <- rowSums(
      c2l_dense,
      na.rm = TRUE
    )

    valid_rows <- is.finite(row_total) &
      row_total > 0

    c2l_dense <- c2l_dense[
      valid_rows,
      ,
      drop = FALSE
    ]

    row_total <- row_total[
      valid_rows
    ]

    high_idx <- high_idx[
      valid_rows
    ]

    low_idx <- low_idx[
      valid_rows
    ]

    if (sum(high_idx) < min_high_spots || sum(low_idx) < min_low_spots) {
      warning(sample_name, ": too few valid spots after abundance filtering; skipped.")
      next
    }

    cell_prop <- sweep(
      c2l_dense,
      1,
      row_total,
      "/"
    )

    high_prop <- colMeans(
      cell_prop[
        high_idx,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )

    low_prop <- colMeans(
      cell_prop[
        low_idx,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )

    result_list[[sample_name]] <- data.frame(
      sample = sample_name,
      cell_type = colnames(cell_prop),
      level = level,
      n_total = nrow(cell_prop),
      n_high = sum(high_idx),
      n_low = sum(low_idx),
      high_cut = high_cut,
      low_cut = low_cut,
      high_mean_prop = high_prop,
      low_mean_prop = low_prop,
      enrichment = (
        high_prop + pseudocount
      ) / (
        low_prop + pseudocount
      ),
      log2_enrichment = log2(
        (
          high_prop + pseudocount
        ) / (
          low_prop + pseudocount
        )
      ),
      row.names = NULL
    )
  }

  dplyr::bind_rows(
    result_list
  )
}

## Test hotspot enrichment----

test_high_low_enrichment <- function(df){

  summary_df <- df %>%
    dplyr::group_by(
      level,
      cell_type
    ) %>%
    dplyr::summarise(
      n_patient = dplyr::n(),
      mean_high_prop = mean(
        high_mean_prop,
        na.rm = TRUE
      ),
      median_high_prop = median(
        high_mean_prop,
        na.rm = TRUE
      ),
      mean_low_prop = mean(
        low_mean_prop,
        na.rm = TRUE
      ),
      median_low_prop = median(
        low_mean_prop,
        na.rm = TRUE
      ),
      mean_log2_enrichment = mean(
        log2_enrichment,
        na.rm = TRUE
      ),
      median_log2_enrichment = median(
        log2_enrichment,
        na.rm = TRUE
      ),
      enriched_prop = mean(
        log2_enrichment > 0,
        na.rm = TRUE
      ),
      depleted_prop = mean(
        log2_enrichment < 0,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  test_df <- df %>%
    dplyr::group_by(
      level,
      cell_type
    ) %>%
    dplyr::group_modify(
      ~ {

        tmp <- .x %>%
          dplyr::filter(
            is.finite(high_mean_prop),
            is.finite(low_mean_prop)
          )

        if(nrow(tmp) < 3){
          return(
            data.frame(
              p = NA_real_
            )
          )
        }

        p <- tryCatch(
          wilcox.test(
            tmp$high_mean_prop,
            tmp$low_mean_prop,
            paired = TRUE,
            exact = FALSE
          )$p.value,
          error = function(e){
            NA_real_
          }
        )

        data.frame(
          p = p
        )
      }
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      FDR = p.adjust(
        p,
        method = "BH"
      )
    )

  summary_df %>%
    dplyr::left_join(
      test_df,
      by = c(
        "level",
        "cell_type"
      )
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        median_log2_enrichment
      )
    )
}

## Summarize hotspot composition----

summarise_high_composition <- function(df){

  df %>%
    dplyr::group_by(
      cell_type
    ) %>%
    dplyr::summarise(
      n_patient = dplyr::n(),
      mean_prop = mean(
        high_mean_prop,
        na.rm = TRUE
      ),
      median_prop = median(
        high_mean_prop,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        median_prop
      )
    )
}

## Test enrichment versus patient coupling----

test_enrichment_vs_r <- function(
    highlow_df,
    clinical_df
){

  analysis_df <- highlow_df %>%
    dplyr::left_join(
      clinical_df,
      by = c(
        "sample" = "GSE.ID"
      )
    ) %>%
    dplyr::filter(
      is.finite(r),
      is.finite(log2_enrichment)
    )

  stat_df <- analysis_df %>%
    dplyr::group_by(
      cell_type
    ) %>%
    dplyr::group_modify(
      ~ {

        tmp <- .x

        if(
          nrow(tmp) < 4 ||
          length(unique(tmp$r)) < 2 ||
          length(unique(tmp$log2_enrichment)) < 2
        ){
          return(
            data.frame(
              n_patient = nrow(tmp),
              rho = NA_real_,
              p = NA_real_
            )
          )
        }

        cor_res <- suppressWarnings(
          cor.test(
            tmp$r,
            tmp$log2_enrichment,
            method = "spearman",
            exact = FALSE
          )
        )

        data.frame(
          n_patient = nrow(tmp),
          rho = unname(
            cor_res$estimate
          ),
          p = cor_res$p.value
        )
      }
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      FDR = p.adjust(
        p,
        method = "BH"
      )
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        abs(rho)
      )
    )

  list(
    data = analysis_df,
    stats = stat_df
  )
}

# Sender-receiver attribution functions----

## Calculate score metrics----

calculate_celltype_score_metrics <- function(
    score,
    P,
    cell_prop,
    direction,
    top_quantile = 0.9,
    n_perm = 1000,
    seed = 1234
){

  common_spots <- intersect(
    names(score),
    rownames(P)
  )

  score <- score[
    common_spots
  ]

  P <- P[
    common_spots,
    ,
    drop = FALSE
  ]

  keep <- is.finite(score)

  score <- score[keep]

  P <- P[
    keep,
    ,
    drop = FALSE
  ]

  if(length(score) == 0){
    return(NULL)
  }

  celltypes <- colnames(P)

  score_signed <- as.numeric(
    score
  )

  score_activity <- abs(
    score_signed
  )

  global_mean_activity <- mean(
    score_activity,
    na.rm = TRUE
  )

  hotspot_cutoff <- quantile(
    score_activity,
    probs = top_quantile,
    na.rm = TRUE
  )

  hotspot <- score_activity >=
    hotspot_cutoff

  hotspot_fraction <- mean(
    hotspot,
    na.rm = TRUE
  )

  effective_spots <- colSums(
    P,
    na.rm = TRUE
  )

  n_present_spots <- colSums(
    P > 0,
    na.rm = TRUE
  )

  weighted_mean_activity <- sapply(
    celltypes,
    function(ct){

      w <- P[, ct]

      if(sum(w, na.rm = TRUE) == 0){
        return(NA_real_)
      }

      weighted.mean(
        score_activity,
        w = w,
        na.rm = TRUE
      )
    }
  )

  weighted_mean_signed <- sapply(
    celltypes,
    function(ct){

      w <- P[, ct]

      if(sum(w, na.rm = TRUE) == 0){
        return(NA_real_)
      }

      weighted.mean(
        score_signed,
        w = w,
        na.rm = TRUE
      )
    }
  )

  contribution_raw <- sapply(
    celltypes,
    function(ct){
      sum(
        P[, ct] *
          score_activity,
        na.rm = TRUE
      )
    }
  )

  if(
    sum(
      contribution_raw,
      na.rm = TRUE
    ) > 0
  ){

    contribution_prop <-
      contribution_raw /
      sum(
        contribution_raw,
        na.rm = TRUE
      )

  } else {

    contribution_prop <- rep(
      NA_real_,
      length(celltypes)
    )

    names(
      contribution_prop
    ) <- celltypes
  }

  enrichment <- weighted_mean_activity / global_mean_activity
  if (!is.finite(global_mean_activity) || global_mean_activity <= 0) enrichment[] <- NA_real_

  top10_enrichment <- sapply(
    celltypes,
    function(ct){

      w <- P[, ct]

      total_w <- sum(
        w,
        na.rm = TRUE
      )

      if(total_w == 0){
        return(NA_real_)
      }

      prop_in_hotspot <- sum(
        w[hotspot],
        na.rm = TRUE
      ) / total_w

      prop_in_hotspot /
        hotspot_fraction
    }
  )

  set.seed(seed)

  perm_matrix <- matrix(
    NA_real_,
    nrow = n_perm,
    ncol = length(celltypes),
    dimnames = list(
      NULL,
      celltypes
    )
  )

  for(b in seq_len(n_perm)){

    score_perm <- score_activity[sample.int(length(score_activity), replace = FALSE)]

    for(j in seq_along(celltypes)){

      w <- P[, j]

      if(sum(w, na.rm = TRUE) == 0){
        next
      }

      perm_matrix[b, j] <- weighted.mean(
        score_perm,
        w = w,
        na.rm = TRUE
      )
    }
  }

  perm_mean <- colMeans(
    perm_matrix,
    na.rm = TRUE
  )

  perm_sd <- apply(
    perm_matrix,
    2,
    sd,
    na.rm = TRUE
  )

  perm_z <- (
    weighted_mean_activity -
      perm_mean
  ) / perm_sd

  perm_z[!is.finite(perm_z) | !is.finite(perm_sd) | perm_sd <= 0] <- NA_real_

  perm_p <- sapply(
    seq_along(celltypes),
    function(j){

      null <- perm_matrix[, j]
      obs <- weighted_mean_activity[j]
      if (!is.finite(obs) || !any(is.finite(null))) return(NA_real_)
      null <- null[is.finite(null)]

      (
        sum(
          null >= obs,
          na.rm = TRUE
        ) + 1
      ) /
        (
          sum(
            is.finite(null)
          ) + 1
        )
    }
  )

  names(perm_p) <- celltypes

  perm_FDR <- p.adjust(
    perm_p,
    method = "BH"
  )

  data.frame(
    cell_type = celltypes,
    direction = direction,
    cell_prop = cell_prop[celltypes],
    effective_spots = effective_spots[celltypes],
    n_present_spots = n_present_spots[celltypes],
    weighted_mean_signed = weighted_mean_signed[celltypes],
    weighted_mean_activity = weighted_mean_activity[celltypes],
    contribution_prop = contribution_prop[celltypes],
    enrichment = enrichment[celltypes],
    top10_enrichment = top10_enrichment[celltypes],
    perm_z = perm_z[celltypes],
    perm_p = perm_p[celltypes],
    perm_FDR = perm_FDR[celltypes]
  )
}

## Calculate sender-receiver attribution----

calculate_sample_celltype_driver <- function(
    sample_name,
    sender_score_list,
    receiver_score_list,
    c2l_list,
    ligand = "EFNB2",
    n_perm = 1000,
    top_quantile = 0.9,
    seed = 1234
){

  c2l_mat <- c2l_list[[sample_name]]

  if(is.null(c2l_mat)){
    return(NULL)
  }

  sender_score <- sender_score_list[[sample_name]]

  receiver_score <- receiver_score_list[[sample_name]]

  if(
    is.null(sender_score) &&
    is.null(receiver_score)
  ){
    return(NULL)
  }

  A <- as.matrix(
    c2l_mat
  )

  storage.mode(A) <- "numeric"

  cell_prop <- colSums(
    A,
    na.rm = TRUE
  )

  cell_prop <- cell_prop /
    sum(
      cell_prop,
      na.rm = TRUE
    )

  P <- normalize_rows(
    A
  )

  result_list <- list()

  if(!is.null(sender_score)){

    sender_score <- to_named_vector(
      sender_score,
      ligand = ligand
    )

    result_list$sender <-
      calculate_celltype_score_metrics(
        score = sender_score,
        P = P,
        cell_prop = cell_prop,
        direction = "sender",
        top_quantile = top_quantile,
        n_perm = n_perm,
        seed = seed
      )
  }

  if(!is.null(receiver_score)){

    receiver_score <- to_named_vector(
      receiver_score,
      ligand = ligand
    )

    result_list$receiver <-
      calculate_celltype_score_metrics(
        score = receiver_score,
        P = P,
        cell_prop = cell_prop,
        direction = "receiver",
        top_quantile = top_quantile,
        n_perm = n_perm,
        seed = seed + 1
      )
  }

  dplyr::bind_rows(
    result_list
  ) %>%
    dplyr::mutate(
      sample = sample_name,
      ligand = ligand,
      .before = 1
    )
}

## Summarize driver recurrence----

summarize_driver_recurrence <- function(
    driver_df,
    direction_use,
    outcome_col,
    driver_col = "robust_driver",
    min_common_prop = 0.3,
    delta_cutoff = 0.2
){

  group_n <- driver_df %>%
    dplyr::filter(
      !is.na(
        .data[[outcome_col]]
      )
    ) %>%
    dplyr::distinct(
      sample,
      outcome = .data[[outcome_col]]
    ) %>%
    dplyr::count(
      outcome,
      name = "group_n"
    )

  frequency <- driver_df %>%
    dplyr::filter(
      direction == direction_use,
      !is.na(
        .data[[outcome_col]]
      )
    ) %>%
    dplyr::mutate(
      outcome =
        .data[[outcome_col]],
      driver_use =
        .data[[driver_col]]
    ) %>%
    dplyr::group_by(
      outcome,
      cell_type
    ) %>%
    dplyr::summarise(
      n_valid = dplyr::n_distinct(
        sample[driver_use]
      ),
      median_cell_prop = median(
        cell_prop,
        na.rm = TRUE
      ),
      median_contribution = median(
        contribution_prop,
        na.rm = TRUE
      ),
      median_enrichment = median(
        enrichment,
        na.rm = TRUE
      ),
      median_top10_enrichment = median(
        top10_enrichment,
        na.rm = TRUE
      ),
      median_perm_z = median(
        perm_z,
        na.rm = TRUE
      ),
      median_driver_score = median(
        driver_score,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    dplyr::left_join(
      group_n,
      by = "outcome"
    ) %>%
    dplyr::mutate(
      valid_prop =
        n_valid /
        group_n,
      group = ifelse(
        outcome == 1,
        "death",
        "alive"
      )
    )

  wide <- frequency %>%
    dplyr::select(
      -outcome
    ) %>%
    tidyr::pivot_wider(
      names_from = group,
      values_from = c(
        n_valid,
        group_n,
        valid_prop,
        median_cell_prop,
        median_contribution,
        median_enrichment,
        median_top10_enrichment,
        median_perm_z,
        median_driver_score
      )
    ) %>%
    dplyr::mutate(
      delta_valid_prop =
        valid_prop_death -
        valid_prop_alive,
      delta_contribution =
        median_contribution_death -
        median_contribution_alive,
      delta_enrichment =
        median_enrichment_death -
        median_enrichment_alive,
      delta_driver_score =
        median_driver_score_death -
        median_driver_score_alive,
      driver_class = dplyr::case_when(
        valid_prop_death >= min_common_prop &
          valid_prop_alive >= min_common_prop &
          abs(delta_valid_prop) < delta_cutoff ~
          "Common",
        valid_prop_death >= min_common_prop &
          delta_valid_prop >= delta_cutoff ~
          "Death-enriched",
        valid_prop_alive >= min_common_prop &
          delta_valid_prop <= -delta_cutoff ~
          "Alive-enriched",
        TRUE ~
          "Unstable"
      )
    )

  list(
    frequency = frequency,
    all = wide
  )
}

# Pairwise analysis functions----

## Calculate cell-type pair strength----

calculate_pair_strength <- function(
    pairwise_score,
    c2l_mat,
    sample_name,
    ligand = "EFNB2"
){

  if(is.null(pairwise_score)){
    return(NULL)
  }

  if(
    is.null(rownames(pairwise_score)) ||
    is.null(colnames(pairwise_score))
  ){
    stop(
      sample_name,
      ": pairwise score has no spot names."
    )
  }

  sender_common <- intersect(
    rownames(pairwise_score),
    rownames(c2l_mat)
  )

  receiver_common <- intersect(
    colnames(pairwise_score),
    rownames(c2l_mat)
  )

  if(
    length(sender_common) == 0 ||
    length(receiver_common) == 0
  ){
    return(NULL)
  }

  S <- pairwise_score[
    sender_common,
    receiver_common,
    drop = FALSE
  ]

  A_sender <- as.matrix(
    c2l_mat[
      sender_common,
      ,
      drop = FALSE
    ]
  )

  A_receiver <- as.matrix(
    c2l_mat[
      receiver_common,
      ,
      drop = FALSE
    ]
  )

  storage.mode(A_sender) <- "numeric"
  storage.mode(A_receiver) <- "numeric"

  P_sender <- normalize_rows(
    A_sender
  )

  P_receiver <- normalize_rows(
    A_receiver
  )

  denominator <- outer(
    colSums(
      P_sender,
      na.rm = TRUE
    ),
    colSums(
      P_receiver,
      na.rm = TRUE
    )
  )

  strength_num <- crossprod(
    P_sender,
    abs(S) %*% P_receiver
  )

  pair_strength <- as.matrix(
    strength_num /
      denominator
  )

  pair_strength[
    denominator == 0
  ] <- NA_real_

  dimnames(
    pair_strength
  ) <- list(
    colnames(P_sender),
    colnames(P_receiver)
  )

  pair_df <- as.data.frame(
    as.table(
      pair_strength
    )
  )

  colnames(pair_df) <- c(
    "sender_type",
    "receiver_type",
    "strength"
  )

  pair_df %>%
    dplyr::mutate(
      sample = sample_name,
      ligand = ligand,
      .before = 1
    )
}

## Rank pair strength----

rank_pairwise_strength <- function(
    pairwise_df,
    exclude_self = TRUE
){

  out <- pairwise_df %>%
    dplyr::filter(
      !is.na(strength),
      is.finite(strength)
    )

  if(exclude_self){

    out <- out %>%
      dplyr::filter(
        sender_type !=
          receiver_type
      )
  }

  out %>%
    dplyr::group_by(
      sample
    ) %>%
    dplyr::mutate(
      n_pair = dplyr::n(),
      rank = dplyr::min_rank(
        dplyr::desc(strength)
      ),
      percentile = ifelse(
        n_pair > 1,
        1 -
          (
            rank - 1
          ) /
          (
            n_pair - 1
          ),
        1
      ),
      top_fraction =
        rank /
        n_pair,
      rank_score =
        -log(
          top_fraction
        )
    ) %>%
    dplyr::ungroup()
}

## Summarize pair ranks----

summarise_pair_rank <- function(
    pairwise_rank,
    samples,
    top_percentile = 0.90
){

  df <- pairwise_rank %>%
    dplyr::filter(
      sample %in% samples
    )

  n_sample_total <- dplyr::n_distinct(
    df$sample
  )

  if(n_sample_total == 0){
    return(
      data.frame()
    )
  }

  df %>%
    dplyr::group_by(
      sender_type,
      receiver_type
    ) %>%
    dplyr::summarise(
      n_sample = dplyr::n_distinct(
        sample
      ),
      mean_rank = mean(
        rank,
        na.rm = TRUE
      ),
      median_rank = median(
        rank,
        na.rm = TRUE
      ),
      mean_percentile = mean(
        percentile,
        na.rm = TRUE
      ),
      median_percentile = median(
        percentile,
        na.rm = TRUE
      ),
      mean_rank_score = mean(
        rank_score,
        na.rm = TRUE
      ),
      median_rank_score = median(
        rank_score,
        na.rm = TRUE
      ),
      top10pct_prop = mean(
        percentile >= top_percentile,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      sample_coverage =
        n_sample /
        n_sample_total
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        median_rank_score
      )
    )
}

## Compare pair rankings----

compare_pair_rank_groups <- function(
    death_rank,
    alive_rank
){

  death_rank %>%
    dplyr::select(
      sender_type,
      receiver_type,
      death_percentile =
        median_percentile,
      death_rank_score =
        median_rank_score,
      death_top10_prop =
        top10pct_prop
    ) %>%
    dplyr::full_join(
      alive_rank %>%
        dplyr::select(
          sender_type,
          receiver_type,
          alive_percentile =
            median_percentile,
          alive_rank_score =
            median_rank_score,
          alive_top10_prop =
            top10pct_prop
        ),
      by = c(
        "sender_type",
        "receiver_type"
      )
    ) %>%
    dplyr::mutate(
      delta_percentile =
        death_percentile -
        alive_percentile,
      delta_rank_score =
        death_rank_score -
        alive_rank_score,
      delta_top10_prop =
        death_top10_prop -
        alive_top10_prop
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        abs(delta_percentile)
      )
    )
}

# Plot functions----

## Plot enrichment scatter----

plot_r_scatter <- function(
    df,
    ct,
    point_fill = "#DCE6EF",
    point_color = "#4F6D7A"
){

  plot_df <- df %>%
    dplyr::filter(
      cell_type == ct,
      is.finite(r),
      is.finite(log2_enrichment)
    )

  cor_test <- suppressWarnings(
    stats::cor.test(
      plot_df$r,
      plot_df$log2_enrichment,
      method = "spearman",
      exact = FALSE
    )
  )

  rho <- unname(
    cor_test$estimate
  )

  p_value <- cor_test$p.value

  cor_label <- paste0(
    "rho = ",
    sprintf("%.2f", rho),
    "\nP = ",
    format.pval(
      p_value,
      digits = 2,
      eps = 0.001
    )
  )

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = r,
      y = log2_enrichment
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey65"
    ) +
    ggplot2::geom_point(
      size = 3.2,
      alpha = 0.9,
      shape = 21,
      fill = point_fill,
      color = point_color,
      stroke = 1
    ) +
    ggplot2::geom_smooth(
      method = "lm",
      se = FALSE,
      linewidth = 0.9,
      color = point_color
    ) +
    ggplot2::annotate(
      "text",
      x = Inf,
      y = Inf,
      label = cor_label,
      hjust = 1.1,
      vjust = 1.2,
      size = 4
    ) +
    ggplot2::labs(
      x = "EFNB2 spatial coupling",
      y = expression(
        log[2] * " fold enrichment"
      ),
      title = ct
    ) +
    ggplot2::theme_classic(
      base_size = 13
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = 14
      )
    )
}

# Plot pair bubble----

plot_pair_bubble <- function(
    overall_rank,
    title = NULL,
    cell_order = NULL
){

  ## Order cell types----

  if(is.null(cell_order)){

    cell_order <- overall_rank %>%
      dplyr::group_by(
        sender_type
      ) %>%
      dplyr::summarise(
        overall_percentile = mean(
          median_percentile,
          na.rm = TRUE
        ),
        .groups = "drop"
      ) %>%
      dplyr::arrange(
        overall_percentile
      ) %>%
      dplyr::pull(
        sender_type
      )
  }


  ## Apply shared axis order----

  plot_df <- overall_rank %>%
    dplyr::mutate(
      sender_type = factor(
        sender_type,
        levels = cell_order
      ),
      receiver_type = factor(
        receiver_type,
        levels = cell_order
      )
    )


  ## Draw bubble plot----

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = receiver_type,
      y = sender_type
    )
  ) +
    ggplot2::geom_point(
      ggplot2::aes(
        size = top10pct_prop,
        color = median_percentile
      )
    ) +
    ggplot2::scale_size(
      range = c(2, 7),
      limits = c(0, 1),
      name = "Top 10% proportion"
    ) +
    ggplot2::scale_color_gradientn(
      colours = c(
        "#D9EAF7",
        "#F7F7F7",
        "#EF8A62",
        "#B2182B"
      ),
      values = scales::rescale(
        c(
          0,
          0.5,
          0.8,
          1
        )
      ),
      limits = c(0, 1),
      name = "Median percentile"
    ) +
    ggplot2::labs(
      x = "Receiver",
      y = "Sender",
      title = title
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      )
    )
}

# Build Cell2location sample list----

build_c2l_list <- function(
    c2l_df,
    reference_score_list,
    level = "major"
){

  exclude_cols <- c(
    "spot_id",
    "sample",
    "barcode"
  )

  if (!all(c("sample", "barcode") %in% names(c2l_df))) stop("Missing sample or barcode column.")
  celltypes <- setdiff(
    colnames(c2l_df),
    exclude_cols
  )

  result_list <- list()

  for(sample_name in names(reference_score_list)){

    message(
      "Processing ",
      level,
      ": ",
      sample_name
    )

    ## Get reference spot order----

    score_obj <- reference_score_list[[sample_name]]

    if(is.null(score_obj)){
      next
    }

    if(
      inherits(score_obj, "Matrix") ||
      is.matrix(score_obj)
    ){

      if(nrow(score_obj) == 1){
        reference_barcodes <- colnames(
          score_obj
        )
      } else if(ncol(score_obj) == 1){
        reference_barcodes <- rownames(
          score_obj
        )
      } else {
        reference_barcodes <- rownames(
          score_obj
        )
      }

    } else {

      reference_barcodes <- names(
        score_obj
      )
    }

    if(is.null(reference_barcodes)){

      message(
        "Skip ",
        sample_name,
        ": reference score has no barcodes."
      )

      next
    }

    ## Get Cell2location sample----

    c2l_sample <- c2l_df %>%
      dplyr::filter(
        sample == sample_name
      ) %>%
      as.data.frame()

    if(nrow(c2l_sample) == 0){

      message(
        "Skip ",
        sample_name,
        ": sample not found in Cell2location."
      )

      next
    }

    # Check spot identifiers.
    if (anyNA(c2l_sample$barcode) || anyDuplicated(c2l_sample$barcode) ||
        anyNA(reference_barcodes) || anyDuplicated(reference_barcodes)) {
      stop(sample_name, ": missing or duplicated spot IDs.")
    }

    ## Match spots----

    common_barcodes <- reference_barcodes[
      reference_barcodes %in%
        c2l_sample$barcode
    ]

    if(length(common_barcodes) == 0){

      message(
        "Skip ",
        sample_name,
        ": no common barcodes."
      )

      next
    }

    idx <- match(
      common_barcodes,
      c2l_sample$barcode
    )

    ## Extract abundance matrix----

    tmp <- c2l_sample[
      idx,
      celltypes,
      drop = FALSE
    ]

    tmp[] <- lapply(
      tmp,
      as.numeric
    )

    tmp <- as.matrix(
      tmp
    )

    rownames(tmp) <- common_barcodes

    ## Convert to sparse matrix----

    tmp_sparse <- Matrix::Matrix(
      tmp,
      sparse = TRUE
    )

    result_list[[sample_name]] <- tmp_sparse

    message(
      "  reference spots = ",
      length(reference_barcodes),
      "; matched = ",
      length(common_barcodes),
      "; cell types = ",
      length(celltypes)
    )
  }

  result_list
}
