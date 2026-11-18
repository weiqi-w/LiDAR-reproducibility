# Reproduce five-year KM plots for EFNB2, EPHB4 and combined expression.

# Read the same precomputed inputs; no clinical or expression preprocessing.
tcga <- load_tcga_data()
expr.symbol <- tcga$expr
lr_network <- tcga$lr_network
meta_5year <- tcga$meta

# Plot EFNB2 and EPHB4 survival.
# EFNB2-EPHB4 LR score.
res_lr <- plot_ligand_km(
  expr.symbol = expr.symbol,
  lr_network = lr_network,
  meta = meta_5year,
  ligand = target_ligand,
  receptors = target_receptor,
  score = "LR",
  cutoff_method = "median",
  time_col = "OS.time",
  event_col = "OS",
  minprop = survival_minprop,
  days_per_month = days_per_month,
  colors = survival_colors
)

# EFNB2 expression.
res_efnb2 <- plot_ligand_km(
  expr.symbol = expr.symbol,
  lr_network = lr_network,
  meta = meta_5year,
  ligand = target_ligand,
  score = "ligand",
  cutoff_method = "median",
  time_col = "OS.time",
  event_col = "OS",
  minprop = survival_minprop,
  days_per_month = days_per_month,
  colors = survival_colors
)

# EPHB4 expression.
res_ephb4 <- plot_ligand_km(
  expr.symbol = expr.symbol,
  lr_network = lr_network,
  meta = meta_5year,
  ligand = target_receptor,
  score = "ligand",
  cutoff_method = "median",
  time_col = "OS.time",
  event_col = "OS",
  minprop = survival_minprop,
  days_per_month = days_per_month,
  colors = survival_colors
)

# Save EFNB2 survival results.
# Save summary table.
efnb2_survival_summary <- data.frame(
  Variable = c(
    "EFNB2 expression",
    "EPHB4 expression",
    "EFNB2-EPHB4 LR score"
  ),
  n = c(
    res_efnb2$n,
    res_ephb4$n,
    res_lr$n
  ),
  cutoff_method = c(
    res_efnb2$cutoff_method,
    res_ephb4$cutoff_method,
    res_lr$cutoff_method
  ),
  cutoff = c(
    res_efnb2$cutoff,
    res_ephb4$cutoff,
    res_lr$cutoff
  ),
  n_low = c(
    as.numeric(
      res_efnb2$group_n["Low"]
    ),
    as.numeric(
      res_ephb4$group_n["Low"]
    ),
    as.numeric(
      res_lr$group_n["Low"]
    )
  ),
  n_high = c(
    as.numeric(
      res_efnb2$group_n["High"]
    ),
    as.numeric(
      res_ephb4$group_n["High"]
    ),
    as.numeric(
      res_lr$group_n["High"]
    )
  ),
  HR = c(
    res_efnb2$HR,
    res_ephb4$HR,
    res_lr$HR
  ),
  CI_low = c(
    res_efnb2$HR_lower,
    res_ephb4$HR_lower,
    res_lr$HR_lower
  ),
  CI_high = c(
    res_efnb2$HR_upper,
    res_ephb4$HR_upper,
    res_lr$HR_upper
  ),
  Cox_p = c(
    res_efnb2$Cox_p,
    res_ephb4$Cox_p,
    res_lr$Cox_p
  )
)

write.csv(
  efnb2_survival_summary,
  file.path(
    table_dir,
    "EFNB2_EPHB4_5y_survival_summary.csv"
  ),
  row.names = FALSE
)


# Save combined KM figure.
p_all <- arrange_ggsurvplots(
  list(
    res_efnb2$plot,
    res_ephb4$plot,
    res_lr$plot
  ),
  print = FALSE,
  ncol = 3,
  nrow = 1,
  risk.table.height = 0.25
)

pdf(
  file.path(
    figure_dir,
    "EFNB2_EPHB4_TCGA_5y_KM.pdf"
  ),
  width = 18,
  height = 6
)

print(
  p_all
)

dev.off()

# Save individual KM figures.
pdf(
  file.path(
    figure_dir,
    "EFNB2_expression_TCGA_5y_KM.pdf"
  ),
  width = 6,
  height = 6
)

print(
  res_efnb2$plot
)

dev.off()

pdf(
  file.path(
    figure_dir,
    "EPHB4_expression_TCGA_5y_KM.pdf"
  ),
  width = 6,
  height = 6
)

print(
  res_ephb4$plot
)

dev.off()

pdf(
  file.path(
    figure_dir,
    "EFNB2_EPHB4_LR_TCGA_5y_KM.pdf"
  ),
  width = 6,
  height = 6
)

print(
  res_lr$plot
)

dev.off()


write.csv(res_lr[["data"]], file.path(
  figure_dir,
  "EFNB2_EPHB4_LR_TCGA_5y_KM_sourcedata.csv"
), row.names = FALSE)

write.csv(res_efnb2[["data"]], file.path(
  figure_dir,
  "EFNB2_expression_TCGA_5y_KM_sourcedata.csv"
), row.names = FALSE)

write.csv(res_ephb4[["data"]], file.path(
  figure_dir,
  "EPHB4_expression_TCGA_5y_KM_sourcedata.csv"
), row.names = FALSE)
# Save session info.
writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "TCGA_ligand_survival_sessionInfo.txt"
  )
)
