# Configure PNAS cohort analysis and define clinical statistics helpers.
# Run from STdataset2_PNAS/; execute this file before the numbered analysis scripts.

library(LiDAR)

project_dir <- "."
intermediate_dir <- file.path(project_dir, "data_intermediate")
lidar_dir <- file.path(intermediate_dir, "lidar")
diffusion_dir <- file.path(intermediate_dir, "ligand_diffusion")
patient_dir <- file.path(intermediate_dir, "patient_level")
association_dir <- file.path(intermediate_dir, "clinical_association")
clinical_file <- file.path(intermediate_dir, "clinical_meta_clean.rds")
result_dir <- file.path(project_dir, "result")
table_dir <- file.path(result_dir, "tables")
figure_dir <- file.path(result_dir, "figures")
log_dir <- file.path(project_dir, "logs")
invisible(lapply(c(diffusion_dir, patient_dir, association_dir, table_dir, figure_dir, log_dir),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

# Analysis settings.
diffusion_r_cutoff <- 0
diffusion_p_cutoff <- 0.05
min_pass_ligands <- 2
roc_min_positive <- 3
roc_min_negative <- 3
roc_ci <- TRUE
cox_min_events <- 3
cox_minprop <- 0.2
cox_scale_r <- TRUE
days_per_month <- 30.44
target_ligand <- "EFNB2"
expression_genes <- c("EFNB2", "EPHB4")
expression_cutoff_method <- "median"
random_seed <- 1234
set.seed(random_seed)

library(dplyr)

# Check identifiers without changing the input cohort.
check_unique_ids <- function(ids, label) {
  if (anyNA(ids) || any(!nzchar(as.character(ids))) || anyDuplicated(ids)) {
    stop(label, " must contain unique, non-missing identifiers.")
  }
}

# Read existing pseudobulk logCPM; no count aggregation or normalization.
read_pseudobulk_expression <- function(directory, genes) {
  matrix_file <- file.path(directory, "pseudobulk_logCPM.rds")
  csv_file <- file.path(directory, "pseudobulk_target_gene_expression.csv")
  if (file.exists(matrix_file)) {
    logCPM <- readRDS(matrix_file)
    if (is.null(rownames(logCPM)) || is.null(colnames(logCPM))) {
      stop("Expected a named genes-by-samples logCPM matrix.")
    }
    check_unique_ids(rownames(logCPM), "logCPM gene names")
    check_unique_ids(colnames(logCPM), "logCPM sample names")
    if (!all(genes %in% rownames(logCPM))) stop("Target genes missing from logCPM.")
    expression <- data.frame(GSE.ID = colnames(logCPM),
                             as.data.frame(t(as.matrix(logCPM[genes, , drop = FALSE]))),
                             check.names = FALSE, row.names = NULL)
  } else if (file.exists(csv_file)) {
    expression <- read.csv(csv_file, check.names = FALSE, stringsAsFactors = FALSE,
                           colClasses = c(GSE.ID = "character"))
  } else {
    stop("Provide pseudobulk_logCPM.rds or pseudobulk_target_gene_expression.csv.")
  }
  if (!all(c("GSE.ID", genes) %in% names(expression))) stop("Missing expression columns.")
  expression <- expression[, c("GSE.ID", genes), drop = FALSE]
  check_unique_ids(expression$GSE.ID, "Pseudobulk GSE.ID")
  if (!all(vapply(expression[genes], is.numeric, logical(1)))) stop("Expression values must be numeric logCPM.")
  expression
}

# Analysis functions----

## ROC functions----

calculate_ligand_roc <- function(data, outcome_col, min_positive = 3, min_negative = 3, ci = TRUE) {

  data %>%
    dplyr::filter(!is.na(.data[[outcome_col]]), is.finite(r), .data[[outcome_col]] %in% c(0, 1)) %>%
    dplyr::group_by(Ligand) %>%
    dplyr::group_modify(~ {

      df <- .x %>% dplyr::transmute(outcome = as.numeric(.data[[outcome_col]]), r = as.numeric(r))

      n_positive <- sum(df$outcome == 1)
      n_negative <- sum(df$outcome == 0)

      if (n_positive < min_positive || n_negative < min_negative || length(unique(df$r)) < 2) {
        return(tibble::tibble(n = nrow(df), n_positive = n_positive, n_negative = n_negative, AUC = NA_real_, CI_low = NA_real_, CI_high = NA_real_, direction = NA_character_))
      }

      roc_obj <- pROC::roc(response = df$outcome, predictor = df$r, levels = c(0, 1), direction = "<", quiet = TRUE)

      if (ci) {
        auc_ci <- pROC::ci.auc(roc_obj, method = "delong")
        ci_low <- as.numeric(auc_ci[1])
        ci_high <- as.numeric(auc_ci[3])
      } else {
        ci_low <- NA_real_
        ci_high <- NA_real_
      }

      tibble::tibble(n = nrow(df), n_positive = n_positive, n_negative = n_negative, AUC = as.numeric(pROC::auc(roc_obj)), CI_low = ci_low, CI_high = ci_high, direction = roc_obj$direction)
    }) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(dplyr::desc(AUC))
}

## Cox functions----

calculate_ligand_cox <- function(data, event_col, time_col, min_events = 3, minprop = 0.2, scale_r = TRUE) {

  data %>%
    dplyr::filter(!is.na(.data[[event_col]]), !is.na(.data[[time_col]]), is.finite(r), .data[[event_col]] %in% c(0, 1), is.finite(.data[[time_col]]), .data[[time_col]] > 0) %>%
    dplyr::group_by(Ligand) %>%
    dplyr::group_modify(~ {

      df <- .x %>%
        dplyr::transmute(Patient.ID, time = as.numeric(.data[[time_col]]), event = as.numeric(.data[[event_col]]), r = as.numeric(r)) %>%
        dplyr::distinct(Patient.ID, .keep_all = TRUE)

      n_total <- nrow(df)
      n_event <- sum(df$event == 1, na.rm = TRUE)
      n_censored <- sum(df$event == 0, na.rm = TRUE)
      r_sd <- sd(df$r, na.rm = TRUE)

      empty_result <- tibble::tibble(
        n = n_total, n_event = n_event, n_censored = n_censored,
        r_mean = mean(df$r, na.rm = TRUE), r_sd = r_sd,
        HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_, beta = NA_real_, SE = NA_real_, z = NA_real_, p.value = NA_real_, concordance = NA_real_,
        cutoff = NA_real_, n_high = NA_real_, n_low = NA_real_, group_HR = NA_real_, group_CI_low = NA_real_, group_CI_high = NA_real_, group_p = NA_real_,
        scale = ifelse(scale_r, "per 1 SD", "per 1 unit")
      )

      if (n_total < 5 || n_event < min_events || n_censored < 1 || length(unique(df$r)) < 2 || is.na(r_sd) || r_sd == 0) return(empty_result)

      ### Continuous Cox----

      if (scale_r) {
        df <- df %>% dplyr::mutate(r_model = as.numeric(scale(r)))
      } else {
        df <- df %>% dplyr::mutate(r_model = r)
      }

      fit <- tryCatch(survival::coxph(survival::Surv(time, event) ~ r_model, data = df, ties = "efron"), error = function(e) NULL)

      if (is.null(fit)) return(empty_result)

      fit_summary <- summary(fit)
      beta <- unname(coef(fit)[1])
      se <- unname(sqrt(vcov(fit)[1, 1]))
      hr <- exp(beta)
      ci_low <- exp(beta - 1.96 * se)
      ci_high <- exp(beta + 1.96 * se)
      p_value <- fit_summary$coefficients[1, "Pr(>|z|)"]
      z_value <- fit_summary$coefficients[1, "z"]
      concordance <- unname(fit_summary$concordance[1])

      ### Survival cutoff----

      cut <- tryCatch(
        survminer::surv_cutpoint(df, time = "time", event = "event", variables = "r", minprop = minprop),
        error = function(e) NULL
      )

      if (is.null(cut)) {
        return(empty_result %>% dplyr::mutate(HR = hr, CI_low = ci_low, CI_high = ci_high, beta = beta, SE = se, z = z_value, p.value = p_value, concordance = concordance))
      }

      cutoff <- cut$cutpoint$cutpoint

      df <- df %>% dplyr::mutate(r_group = ifelse(r > cutoff, "High", "Low"), r_group = factor(r_group, levels = c("Low", "High")))

      n_high <- sum(df$r_group == "High")
      n_low <- sum(df$r_group == "Low")

      ### Grouped Cox----

      fit_group <- tryCatch(survival::coxph(survival::Surv(time, event) ~ r_group, data = df, ties = "efron"), error = function(e) NULL)

      if (is.null(fit_group)) {
        group_HR <- NA_real_
        group_CI_low <- NA_real_
        group_CI_high <- NA_real_
        group_p <- NA_real_
      } else {
        group_summary <- summary(fit_group)
        group_HR <- exp(coef(fit_group))[1]
        group_CI <- exp(confint(fit_group))[1, ]
        group_CI_low <- group_CI[1]
        group_CI_high <- group_CI[2]
        group_p <- group_summary$coefficients[1, "Pr(>|z|)"]
      }

      tibble::tibble(
        n = n_total, n_event = n_event, n_censored = n_censored,
        r_mean = mean(df$r), r_sd = r_sd,
        HR = hr, CI_low = ci_low, CI_high = ci_high, beta = beta, SE = se, z = z_value, p.value = p_value, concordance = concordance,
        cutoff = cutoff, n_high = n_high, n_low = n_low,
        group_HR = group_HR, group_CI_low = group_CI_low, group_CI_high = group_CI_high, group_p = group_p,
        scale = ifelse(scale_r, "per 1 SD", "per 1 unit")
      )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      FDR = p.adjust(p.value, method = "BH"),
      risk_direction = dplyr::case_when(is.na(HR) ~ NA_character_, HR > 1 ~ "Higher r = higher risk", HR < 1 ~ "Higher r = lower risk", TRUE ~ "No association")
    ) %>%
    dplyr::arrange(p.value)
}

## ROC plot functions----

plot_single_ligand_roc <- function(data, ligand_name, outcome_col, direction = "auto", main = NULL) {

  df <- data %>%
    dplyr::filter(Ligand == ligand_name, is.finite(r), !is.na(.data[[outcome_col]]), .data[[outcome_col]] %in% c(0, 1)) %>%
    dplyr::transmute(Patient.ID, GSE.ID, Ligand, r = as.numeric(r), outcome = as.numeric(.data[[outcome_col]]))

  if (length(unique(df$outcome)) < 2) stop("Outcome must contain both 0 and 1.")
  if (length(unique(df$r)) < 2) stop("No variation in r.")

  roc_obj <- pROC::roc(response = df$outcome, predictor = df$r, levels = c(0, 1), direction = direction, quiet = TRUE)

  auc_value <- as.numeric(pROC::auc(roc_obj))
  auc_ci <- pROC::ci.auc(roc_obj, method = "delong")

  roc_df <- data.frame(FPR = 1 - roc_obj$specificities, TPR = roc_obj$sensitivities) %>% dplyr::arrange(FPR, TPR)

  if (is.null(main)) main <- paste0(ligand_name, " ROC for ", outcome_col)

  auc_label <- paste0("AUC = ", sprintf("%.2f", auc_value), "\n95% CI: ", sprintf("%.2f", auc_ci[1]), "-", sprintf("%.2f", auc_ci[3]))

  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = FPR, y = TPR)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey65") +
    ggplot2::geom_step(linewidth = 1.1, color = "#C95F4B") +
    ggplot2::annotate("text", x = 0.97, y = 0.05, label = auc_label, hjust = 1, vjust = 0, size = 4) +
    ggplot2::scale_x_continuous(limits = c(-0.10, 1.1), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(-0.10, 1.1), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = "1 - Specificity", y = "Sensitivity", title = main) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold", hjust = 0.5), axis.title = ggplot2::element_text(size = 12), axis.text = ggplot2::element_text(size = 11))

  list(data = df, roc_data = roc_df, roc = roc_obj, plot = p, AUC = auc_value, CI_low = as.numeric(auc_ci[1]), CI_high = as.numeric(auc_ci[3]), direction = roc_obj$direction)
}

## Survival plot functions----

plot_ligand_survival <- function(data, ligand, event_col, time_col, cutoff_method = c("optimal", "median"), minprop = 0.2, days_per_month = 30.44, colors = c("#6B8FB3", "#D98670")) {

  cutoff_method <- match.arg(cutoff_method)

  df <- data %>%
    dplyr::filter(Ligand == ligand, !is.na(.data[[event_col]]), !is.na(.data[[time_col]]), is.finite(r)) %>%
    dplyr::transmute(Patient.ID, r = as.numeric(r), event = as.numeric(.data[[event_col]]), time = as.numeric(.data[[time_col]]) / days_per_month) %>%
    dplyr::filter(event %in% c(0, 1), is.finite(time), is.finite(r), time > 0)

  if (nrow(df) < 10) stop("Too few samples.")

  ### Define cutoff----

  if (cutoff_method == "optimal") {
    cut <- survminer::surv_cutpoint(df, time = "time", event = "event", variables = "r", minprop = minprop)
    cutoff <- cut$cutpoint$cutpoint
  } else {
    cutoff <- median(df$r, na.rm = TRUE)
  }

  ### Define groups----

  df <- df %>% dplyr::mutate(Group = factor(ifelse(r >= cutoff, "High", "Low"), levels = c("Low", "High")))

  group_n <- table(df$Group)
  if (length(group_n) < 2 || any(group_n == 0)) stop("The selected cutoff did not produce two valid groups.")

  ### Fit Cox----

  fit_cox <- survival::coxph(survival::Surv(time, event) ~ Group, data = df)
  cox_summary <- summary(fit_cox)

  hr <- exp(coef(fit_cox))[1]
  hr_lower <- cox_summary$conf.int[1, "lower .95"]
  hr_upper <- cox_summary$conf.int[1, "upper .95"]
  cox_p <- cox_summary$coefficients[1, "Pr(>|z|)"]

  ### Fit KM----

  fit <- survival::survfit(survival::Surv(time, event) ~ Group, data = df)
  surv_values <- summary(fit)$surv
  surv_min <- if (length(surv_values)) min(surv_values, na.rm = TRUE) else 1

  p <- survminer::ggsurvplot(
    fit, data = df, risk.table = TRUE, pval = TRUE, pval.coord = c(0.05, max(0.05, surv_min - 0.05)),
    conf.int = FALSE, censor = TRUE, censor.shape = "+", censor.size = 5, palette = colors,
    xlab = "Time (Months)", ylab = "Composite event-free survival", legend.title = paste0(ligand, " spatial coupling"),
    legend.labs = c("Low", "High"), legend = "top", size = 1.2, risk.table.height = 0.25,
    ggtheme = ggplot2::theme_classic(base_size = 14)
  )

  list(ligand = ligand, n = nrow(df), cutoff_method = cutoff_method, cutoff = cutoff, group_n = group_n, HR = hr, HR_lower = hr_lower, HR_upper = hr_upper, cox_p = cox_p, data = df, cox = cox_summary, km = fit, plot = p)
}

## Summary functions----

summarise_ligand_by_group <- function(data, ligand_name, group_col) {

  data %>%
    dplyr::filter(Ligand == ligand_name, is.finite(r), !is.na(.data[[group_col]])) %>%
    dplyr::group_by(group = .data[[group_col]]) %>%
    dplyr::summarise(
      n = dplyr::n(), mean = mean(r, na.rm = TRUE), median = median(r, na.rm = TRUE),
      Q1 = quantile(r, 0.25, na.rm = TRUE), Q3 = quantile(r, 0.75, na.rm = TRUE),
      IQR = IQR(r, na.rm = TRUE), min = min(r, na.rm = TRUE), max = max(r, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(Ligand = ligand_name, group_variable = group_col, .before = 1)
}

# Expression survival plot----

plot_expression_survival <- function(
    data,
    value_col,
    event_col = "death",
    time_col = "OS_time",
    cutoff_method = c("median"),
    days_per_month = 30.44,
    title = NULL,
    legend_title = NULL,
    colors = c("#6B8FB3", "#D98670")
){

  cutoff_method <- match.arg(
    cutoff_method
  )

  df <- data %>%
    dplyr::filter(
      is.finite(.data[[value_col]]),
      .data[[event_col]] %in% c(0, 1),
      is.finite(.data[[time_col]]),
      .data[[time_col]] > 0
    ) %>%
    dplyr::transmute(
      Patient.ID,
      value = as.numeric(
        .data[[value_col]]
      ),
      event = as.numeric(
        .data[[event_col]]
      ),
      time = as.numeric(
        .data[[time_col]]
      ) / days_per_month
    ) %>%
    dplyr::distinct(
      Patient.ID,
      .keep_all = TRUE
    )

  if(nrow(df) < 10){
    stop("Too few samples.")
  }

  cutoff <- median(
    df$value,
    na.rm = TRUE
  )

  df <- df %>%
    dplyr::mutate(
      Group = ifelse(
        value >= cutoff,
        "High",
        "Low"
      ),
      Group = factor(
        Group,
        levels = c(
          "Low",
          "High"
        )
      )
    )

  if (any(table(df$Group) == 0)) stop("The median cutoff did not produce two valid expression groups.")

  fit <- survival::survfit(
    survival::Surv(
      time,
      event
    ) ~ Group,
    data = df
  )

  fit_cox <- survival::coxph(
    survival::Surv(
      time,
      event
    ) ~ Group,
    data = df
  )

  cox_summary <- summary(
    fit_cox
  )

  if(is.null(legend_title)){
    legend_title <- paste0(
      value_col,
      " expression"
    )
  }

  p <- survminer::ggsurvplot(
    fit,
    data = df,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    censor = TRUE,
    censor.shape = "+",
    censor.size = 4,
    palette = colors,
    xlab = "Time (Months)",
    ylab = "Composite event-free survival",
    legend.title = legend_title,
    legend.labs = c(
      "Low",
      "High"
    ),
    legend = "top",
    size = 1.1,
    risk.table.height = 0.25,
    title = title,
    ggtheme = ggplot2::theme_classic(
      base_size = 13
    )
  )

  list(
    data = df,
    cutoff = cutoff,
    fit = fit,
    cox = fit_cox,
    HR = exp(
      coef(fit_cox)
    )[1],
    CI_low = cox_summary$conf.int[
      1,
      "lower .95"
    ],
    CI_high = cox_summary$conf.int[
      1,
      "upper .95"
    ],
    Cox_p = cox_summary$coefficients[
      1,
      "Pr(>|z|)"
    ],
    plot = p
  )
}
