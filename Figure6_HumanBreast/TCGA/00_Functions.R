# Configure TCGA five-year survival analyses and define shared functions.
# Run from TCGA/; execute this file before the numbered analysis scripts.

library(dplyr)
library(purrr)
library(survival)
library(survminer)
library(ggplot2)

source("../00_Common.R", local=TRUE)
cohort <- "TCGA"
paths <- cohort_paths(cohort)
project_dir <- paths$root
intermediate_dir <- paths$intermediate
result_dir <- paths$plotdata
table_dir <- file.path(result_dir,"tables")
figure_dir <- file.path(result_dir,"figures")
log_dir <- paths$logs
data_dir <- paths$data
invisible(lapply(c(table_dir,figure_dir),dir.create,recursive=TRUE,showWarnings=FALSE))

days_per_month <- 30.44
survival_minprop <- 0.2
target_ligand <- "EFNB2"
target_receptor <- "EPHB4"
survival_colors <- c("#6E78A8", "#C79A52")

# Convert clinical values without using factor level codes.
clinical_numeric <- function(x, field) {
  if (is.factor(x)) x <- as.character(x)
  out <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & is.na(out))) {
    stop("Non-numeric clinical values in ", field, ".")
  }
  out
}

check_ids <- function(x, label) {
  if (is.null(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    stop(label, " must contain non-missing, unique identifiers.")
  }
}

# Load expression, clinical endpoints and the LR network.
load_tcga_data <- function() {
  meta <- readRDS(file.path(data_dir, "meta_5year.rds"))
  expr <- readRDS(file.path(data_dir, "expr_symbol.rds"))
  lr <- readRDS(
    file.path(prior_dir, "lr_network.rds")
  )
  if (!all(c("OS.time", "OS") %in% colnames(meta))) {
    stop("meta_5year.rds must contain OS.time and OS.")
  }
  if (!all(c("from", "to") %in% colnames(lr))) {
    stop("lr_network.rds must contain from and to.")
  }
  if (is.data.frame(expr)) expr <- as.matrix(expr)
  if (length(dim(expr)) != 2L || !nrow(expr) || !ncol(expr)) {
    stop("Expression input must be a non-empty gene-by-sample matrix.")
  }
  if (!is.numeric(expr) && !inherits(expr, "Matrix")) {
    stop("Expression matrix must contain numeric values.")
  }
  # Preserve the original first-match behavior of gene-symbol indexing.
  gene_symbols <- rownames(expr)
  
  if (is.null(gene_symbols)) {
    stop("Expression matrix has no gene symbols.")
  }
  
  valid_gene <- !is.na(gene_symbols) & nzchar(gene_symbols)
  duplicate_gene <- duplicated(gene_symbols) & valid_gene
  keep_gene <- valid_gene & !duplicate_gene
  
  message("Original gene rows: ", nrow(expr))
  message("Missing or empty gene symbols: ", sum(!valid_gene))
  message("Duplicated gene rows: ", sum(duplicate_gene))
  
  # Save removed gene identifiers for reproducibility.
  gene_qc <- data.frame(
    original_row = seq_along(gene_symbols),
    gene_symbol = gene_symbols,
    valid = valid_gene,
    duplicated = duplicate_gene,
    retained = keep_gene
  )
  
  write.csv(
    gene_qc,
    file.path(log_dir, "TCGA_gene_symbol_QC.csv"),
    row.names = FALSE
  )
  
  expr <- expr[keep_gene, , drop = FALSE]
  
  message("Retained gene rows: ", nrow(expr))
  
  # Validate cleaned gene symbols and original sample identifiers.
  check_ids(rownames(expr), "Expression gene symbols")
  check_ids(colnames(expr), "Expression sample IDs")
  check_ids(rownames(meta), "Clinical sample IDs")
  meta$OS.time <- clinical_numeric(meta$OS.time, "OS.time")
  meta$OS <- clinical_numeric(meta$OS, "OS")
  if (any(!is.na(meta$OS) & !meta$OS %in% c(0, 1))) {
    warning("Clinical OS values other than 0 and 1 will be excluded.")
  }
  ids <- union(colnames(expr), rownames(meta))
  idx <- match(ids, rownames(meta))
  qc <- data.frame(sample = ids, in_expression = ids %in% colnames(expr),
                   in_clinical = !is.na(idx), OS.time = meta$OS.time[idx],
                   OS = meta$OS[idx])
  qc$valid_endpoint <- qc$in_clinical & is.finite(qc$OS.time) &
    qc$OS.time > 0 & qc$OS %in% c(0, 1)
  qc$matched <- qc$in_expression & qc$in_clinical
  write.csv(qc, file.path(table_dir, "TCGA_5y_sample_matching.csv"), row.names = FALSE)
  if (!any(qc$matched)) stop("No matched expression and clinical samples.")
  message("Matched samples: ", sum(qc$matched), "; with valid endpoint: ",
          sum(qc$matched & qc$valid_endpoint))
  if (any(!qc$matched)) warning("Unmatched sample IDs; see matching table.")
  list(expr = expr, meta = meta, lr_network = lr)
}

# Return a stable zero-row result if no ligand completes screening.
empty_screen <- function() {
  tibble::tibble(Ligand = character(), Receptor = character(),
    n = integer(), n_event = integer(), ligand_HR = double(),
    ligand_CI_low = double(), ligand_CI_high = double(), ligand_p = double(),
    LR_HR = double(), LR_CI_low = double(), LR_CI_high = double(), LR_p = double(),
    ligand_cutoff = double(), ligand_group_HR = double(), ligand_group_p = double(),
    LR_cutoff = double(), LR_group_HR = double(), LR_group_p = double())
}

# Record model warnings.
model_diagnostic <- function(fit) {
  s <- summary(fit)
  v <- c(s$conf.int[, c("exp(coef)", "lower .95", "upper .95")],
         s$coefficients[, "Pr(>|z|)"])
  all(is.finite(v)) && all(s$conf.int[, "exp(coef)"] > 0)
}

ligand_survival_analysis <- function(
    expr.symbol,
    lr_network,
    meta,
    ligand_list = NULL,
    time_col = "OS.time",
    event_col = "OS",
    minprop = 0.2
){

  # Match samples.
  common_samples <- intersect(
    colnames(expr.symbol),
    rownames(meta)
  )

  if(length(common_samples) == 0){
    stop("No matched samples between expression and metadata.")
  }

  expr <- expr.symbol[
    ,
    common_samples,
    drop = FALSE
  ]

  meta_use <- meta[
    common_samples,
    ,
    drop = FALSE
  ]

  # Define ligand list.
  if(is.null(ligand_list)){
    ligand_list <- intersect(
      rownames(expr),
      unique(lr_network$from)
    )
  }

  ligand_list <- intersect(
    ligand_list,
    rownames(expr)
  )

  # Screen each ligand using the expression product and four Cox models.
  diagnostics <- list()

  result <- map_dfr(
    ligand_list,
    function(ligand){

      notes <- character()
      n_valid <- NA_integer_
      n_events <- NA_integer_
      n_receptors <- NA_integer_
      record <- function(status, reason) {
        diagnostics[[ligand]] <<- tibble::tibble(
          Ligand = ligand, status = status, reason = reason,
          n = n_valid, n_event = n_events, n_receptors = n_receptors,
          model_notes = paste(unique(notes), collapse = "; "))
        invisible(NULL)
      }
      attempt <- function(expr, stage) {
        tryCatch(withCallingHandlers(expr, warning = function(w) {
          notes <<- c(notes, paste0(stage, ": ", conditionMessage(w)))
          invokeRestart("muffleWarning")
        }), error = function(e) {
          notes <<- c(notes, paste0(stage, ": ", conditionMessage(e)))
          NULL
        })
      }

      # Match receptors to expressed genes.

      receptors <- lr_network %>%
        filter(from == ligand) %>%
        pull(to) %>%
        unique()

      receptors <- intersect(
        receptors,
        rownames(expr)
      )

      n_receptors <- length(receptors)
      if(length(receptors) == 0){
        return(record("excluded", "no matched receptor"))
      }

      # Calculate expression scores.
      ligand_expr <- as.numeric(
        expr[
          ligand,
          common_samples
        ]
      )

      receptor_expr <- colSums(as.matrix(
        expr[
          receptors,
          common_samples,
          drop = FALSE
        ]
      ))

      lr_score <- ligand_expr * receptor_expr

      df <- data.frame(
        sample = common_samples,
        ligand = ligand_expr,
        lr_score = lr_score,
        time = as.numeric(meta_use[[time_col]]),
        event = as.numeric(meta_use[[event_col]])
      ) %>%
        filter(
          is.finite(time),
          is.finite(event),
          is.finite(ligand),
          is.finite(lr_score),
          time > 0,
          event %in% c(0, 1)
        )

      n_valid <- nrow(df)
      n_events <- sum(df$event == 1)
      if (n_valid < 5) return(record("excluded", "fewer than 5 valid samples"))
      if (n_events < 3) return(record("excluded", "fewer than 3 events"))
      if (length(unique(df$ligand)) < 2 || length(unique(df$lr_score)) < 2) {
        return(record("excluded", "constant ligand or LR product"))
      }

      # Continuous Cox models.
      cox_ligand <- attempt(
        coxph(
          Surv(time, event) ~ ligand,
          data = df
        ),
        stage = "cox_ligand"
      )

      cox_lr <- attempt(
        coxph(
          Surv(time, event) ~ lr_score,
          data = df
        ),
        stage = "cox_lr"
      )

      if(
        is.null(cox_ligand) ||
        is.null(cox_lr)
      ){
        return(record("excluded", "continuous Cox failure"))
      }

      ligand_cox <- summary(
        cox_ligand
      )

      lr_cox <- summary(
        cox_lr
      )

      # Define ligand cutoff.
      cut_ligand <- attempt(
        surv_cutpoint(
          df,
          time = "time",
          event = "event",
          variables = "ligand",
          minprop = minprop
        ),
        stage = "cut_ligand"
      )

      if(is.null(cut_ligand)){
        return(record("excluded", "cut_ligand failure"))
      }

      cutoff_ligand <- cut_ligand$cutpoint$cutpoint
      if (length(cutoff_ligand) != 1L || !is.finite(cutoff_ligand)) {
        return(record("excluded", "invalid ligand cutoff"))
      }

      df <- df %>%
        mutate(
          ligand_group = factor(
            ifelse(
              ligand > cutoff_ligand,
              "High",
              "Low"
            ),
            levels = c(
              "Low",
              "High"
            )
          )
        )

      if (any(table(df$ligand_group) == 0L)) {
        return(record("excluded", "empty ligand_group group"))
      }
      cox_ligand_group <- attempt(
        coxph(
          Surv(time, event) ~ ligand_group,
          data = df
        ),
        stage = "cox_ligand_group"
      )

      if(is.null(cox_ligand_group)){
        return(record("excluded", "cox_ligand_group failure"))
      }

      # Define LR cutoff.
      cut_lr <- attempt(
        surv_cutpoint(
          df,
          time = "time",
          event = "event",
          variables = "lr_score",
          minprop = minprop
        ),
        stage = "cut_lr"
      )

      if(is.null(cut_lr)){
        return(record("excluded", "cut_lr failure"))
      }

      cutoff_lr <- cut_lr$cutpoint$cutpoint
      if (length(cutoff_lr) != 1L || !is.finite(cutoff_lr)) {
        return(record("excluded", "invalid lr cutoff"))
      }

      df <- df %>%
        mutate(
          lr_group = factor(
            ifelse(
              lr_score > cutoff_lr,
              "High",
              "Low"
            ),
            levels = c(
              "Low",
              "High"
            )
          )
        )

      if (any(table(df$lr_group) == 0L)) {
        return(record("excluded", "empty lr_group group"))
      }
      cox_lr_group <- attempt(
        coxph(
          Surv(time, event) ~ lr_group,
          data = df
        ),
        stage = "cox_lr_group"
      )

      if(is.null(cox_lr_group)){
        return(record("excluded", "cox_lr_group failure"))
      }

      # Keep successful fits even when estimates are non-finite; flag them for review.
      fits <- list(cox_ligand = cox_ligand, cox_lr = cox_lr,
                   cox_ligand_group = cox_ligand_group, cox_lr_group = cox_lr_group)
      for (nm in names(fits)) {
        if (!isTRUE(tryCatch(model_diagnostic(fits[[nm]]), error = function(e) FALSE))) {
          notes <- c(notes, paste(nm, "non-finite or degenerate estimate"))
        }
      }
      record("included", "completed all four models")
      # Return survival statistics.

      tibble(
        Ligand = ligand,
        Receptor = paste(
          receptors,
          collapse = ","
        ),
        n = nrow(df),
        n_event = sum(df$event == 1),

        ligand_HR = exp(
          coef(cox_ligand)
        )[1],
        ligand_CI_low = ligand_cox$conf.int[
          1,
          "lower .95"
        ],
        ligand_CI_high = ligand_cox$conf.int[
          1,
          "upper .95"
        ],
        ligand_p = ligand_cox$coefficients[
          1,
          "Pr(>|z|)"
        ],

        LR_HR = exp(
          coef(cox_lr)
        )[1],
        LR_CI_low = lr_cox$conf.int[
          1,
          "lower .95"
        ],
        LR_CI_high = lr_cox$conf.int[
          1,
          "upper .95"
        ],
        LR_p = lr_cox$coefficients[
          1,
          "Pr(>|z|)"
        ],

        ligand_cutoff = cutoff_ligand,
        ligand_group_HR = exp(
          coef(cox_ligand_group)
        )[1],
        ligand_group_p = summary(
          cox_ligand_group
        )$coefficients[
          1,
          "Pr(>|z|)"
        ],

        LR_cutoff = cutoff_lr,
        LR_group_HR = exp(
          coef(cox_lr_group)
        )[1],
        LR_group_p = summary(
          cox_lr_group
        )$coefficients[
          1,
          "Pr(>|z|)"
        ]
      )
    }
  )

  if (nrow(result) == 0L) result <- empty_screen()
  result <- result %>%
    mutate(
      ligand_FDR = p.adjust(
        ligand_p,
        method = "BH"
      ),
      LR_FDR = p.adjust(
        LR_p,
        method = "BH"
      )
    ) %>%
    arrange(
      LR_p
    )
  diag <- if (length(diagnostics)) bind_rows(diagnostics) else
    tibble::tibble(Ligand = character(), status = character(), reason = character(),
                   n = integer(), n_event = integer(), n_receptors = integer(),
                   model_notes = character())
  list(results = result, diagnostics = diag)
}

plot_ligand_km <- function(
    expr.symbol,
    lr_network,
    meta,
    ligand,
    receptors = NULL,
    cutoff_method = c("optimal", "median"),
    score = c("ligand", "LR"),
    time_col = "OS.time",
    event_col = "OS",
    minprop = 0.2,
    days_per_month = 30.44,
    colors = c("#6E78A8", "#C79A52")
){

  cutoff_method <- match.arg(
    cutoff_method
  )

  score <- match.arg(
    score
  )

  # Match samples.
  common_samples <- intersect(
    colnames(expr.symbol),
    rownames(meta)
  )

  if(length(common_samples) == 0){
    stop("No matched samples between expression and metadata.")
  }

  expr <- expr.symbol[
    ,
    common_samples,
    drop = FALSE
  ]

  meta_use <- meta[
    common_samples,
    ,
    drop = FALSE
  ]

  if(!ligand %in% rownames(expr)){
    stop(
      "Ligand not found in expression matrix: ",
      ligand
    )
  }

  # Calculate ligand expression.
  ligand_expr <- as.numeric(
    expr[
      ligand,
      common_samples
    ]
  )

  # Calculate LR score.
  if(score == "LR"){

    if(is.null(receptors)){
      receptors <- lr_network %>%
        filter(from == ligand) %>%
        pull(to) %>%
        unique()
    }

    receptors <- intersect(
      unique(receptors),
      rownames(expr)
    )

    if(length(receptors) == 0){
      stop(
        "No expressed receptor found for ",
        ligand
      )
    }

    receptor_expr <- colSums(as.matrix(
      expr[
        receptors,
        common_samples,
        drop = FALSE
      ]
    ))

    # Combined expression uses a sum, not the screening expression product.
    score_value <- ligand_expr + receptor_expr

  } else {

    score_value <- ligand_expr
  }

  # Build survival data.
  df <- data.frame(
    sample = common_samples,
    value = score_value,
    time = as.numeric(
      meta_use[[time_col]]
    ) / days_per_month,
    event = as.numeric(
      meta_use[[event_col]]
    )
  ) %>%
    filter(
      is.finite(value),
      is.finite(time),
      is.finite(event),
      time > 0,
      event %in% c(0, 1)
    )

  if(nrow(df) < 10){
    stop("Too few samples.")
  }

  if(length(unique(df$value)) < 2){
    stop("No variation in survival score.")
  }

  # Define cutoff.
  if(cutoff_method == "optimal"){

    cut <- surv_cutpoint(
      df,
      time = "time",
      event = "event",
      variables = "value",
      minprop = minprop
    )

    cutoff <- cut$cutpoint$cutpoint

  } else {

    cutoff <- median(
      df$value,
      na.rm = TRUE
    )
  }

  df <- df %>%
    mutate(
      Group = factor(
        ifelse(
          value > cutoff,
          "High",
          "Low"
        ),
        levels = c(
          "Low",
          "High"
        )
      )
    )

  group_n <- table(
    df$Group
  )

  if(
    length(group_n) < 2 ||
    any(group_n == 0)
  ){
    stop(
      "The selected cutoff did not produce two valid groups."
    )
  }

  if (sum(df$event == 1) == 0L) {
    stop("No observed deaths for ", ligand, " (", score, "); Cox/KM comparison is not estimable.")
  }
  # Fit Cox model.

  fit_cox <- coxph(
    Surv(time, event) ~ Group,
    data = df
  )

  cox_summary <- summary(fit_cox)
  if (!model_diagnostic(fit_cox)) {
    warning("Non-finite or degenerate Cox estimate for ", ligand, " (", score, ").")
  }

  # Fit KM curve.
  fit <- survfit(
    Surv(time, event) ~ Group,
    data = df
  )

  surv_values <- summary(fit)$surv
  surv_values <- surv_values[is.finite(surv_values)]
  surv_min <- if (length(surv_values)) min(surv_values) else 1

  if(score == "LR"){
    legend_title <- paste0(
      ligand,
      "-",
      paste(
        receptors,
        collapse = "/"
      ),
      " expression"
    )
  } else {
    legend_title <- paste0(
      ligand,
      " expression"
    )
  }

  p <- ggsurvplot(
    fit,
    data = df,
    risk.table = TRUE,
    pval = TRUE,
    pval.coord = c(
      0.05,
      max(
        0.05,
        surv_min - 0.05
      )
    ),
    conf.int = FALSE,
    censor = TRUE,
    censor.shape = "+",
    censor.size = 5,
    palette = colors,
    xlab = "Time (Months)",
    ylab = "Overall survival",
    legend.title = legend_title,
    legend.labs = c(
      "Low",
      "High"
    ),
    legend = "top",
    size = 1.2,
    risk.table.height = 0.25,
    ggtheme = theme_classic(
      base_size = 14
    )
  )

  p$plot <- p$plot +
    scale_y_continuous(
      limits = c(
        max(
          0,
          surv_min - 0.1
        ),
        1
      ),
      breaks = scales::pretty_breaks(
        n = 4
      )
    )

  list(
    ligand = ligand,
    score = score,
    receptors = receptors,
    cutoff_method = cutoff_method,
    cutoff = cutoff,
    n = nrow(df),
    group_n = group_n,
    HR = exp(
      coef(fit_cox)
    )[1],
    HR_lower = cox_summary$conf.int[
      1,
      "lower .95"
    ],
    HR_upper = cox_summary$conf.int[
      1,
      "upper .95"
    ],
    Cox_p = cox_summary$coefficients[
      1,
      "Pr(>|z|)"
    ],
    data = df,
    cox = fit_cox,
    fit = fit,
    plot = p
  )
}
