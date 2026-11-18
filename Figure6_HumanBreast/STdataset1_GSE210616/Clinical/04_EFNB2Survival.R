# Plot EFNB2 results----

library(dplyr)
library(ggplot2)
library(pROC)
library(survival)
library(survminer)

## Load data----

r_patient_max <- readRDS(
  file.path(
    patient_dir,
    "ligand_patient_max_coupling.rds"
  )
)

## ROC analysis----

res_roc <- plot_single_ligand_roc(
  data = r_patient_max,
  ligand_name = target_ligand,
  outcome_col = "death_5y",
  direction = "<",
  main = paste0(
    target_ligand,
    " spatial coupling predicts 5-year death"
  )
)

write.csv(res_roc$data, file.path(
  figure_dir,
  paste0(
    target_ligand,
    "_spatial_coupling_ROC_5y_death_sourcedata.csv"
  )
))

ggsave(
  file.path(
    figure_dir,
    paste0(
      target_ligand,
      "_spatial_coupling_ROC_5y_death.pdf"
    )
  ),
  res_roc$plot,
  width = 4,
  height = 4
)

roc_summary <- data.frame(
  Ligand = target_ligand,
  outcome = "death_5y",
  n = nrow(res_roc$data),
  AUC = res_roc$AUC,
  CI_low = res_roc$CI_low,
  CI_high = res_roc$CI_high,
  direction = res_roc$direction
)

write.csv(
  roc_summary,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_ROC_5y_death.csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  res_roc$roc_data,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_ROC_curve_5y_death.csv"
    )
  ),
  row.names = FALSE
)

## Survival analysis----

res_survival <- plot_ligand_survival(
  data = r_patient_max,
  ligand = target_ligand,
  event_col = "death_5y",
  time_col = "OS_time_5y",
  cutoff_method = "median",
  minprop = cox_minprop,
  days_per_month = days_per_month
)

survival_summary <- data.frame(
  Ligand = target_ligand,
  endpoint = "5-year overall survival",
  cutoff_method = res_survival$cutoff_method,
  cutoff = res_survival$cutoff,
  n = res_survival$n,
  n_low = as.numeric(
    res_survival$group_n["Low"]
  ),
  n_high = as.numeric(
    res_survival$group_n["High"]
  ),
  HR = res_survival$HR,
  CI_low = res_survival$HR_lower,
  CI_high = res_survival$HR_upper,
  Cox_p = res_survival$cox_p
)

write.csv(
  survival_summary,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_survival_5y_death.csv"
    )
  ),
  row.names = FALSE
)

pdf(
  file.path(
    figure_dir,
    paste0(
      target_ligand,
      "_spatial_coupling_KM_5y_death.pdf"
    )
  ),
  width = 6,
  height = 6
)

print(
  res_survival$plot
)

dev.off()

survival_df = r_patient_max %>%
  filter(Ligand == target_ligand) %>%
  dplyr::select("GSE.ID","Ligand","r","death_5y", "OS_time_5y")
write.csv(survival_df, file.path(
  figure_dir,
  paste0(
    target_ligand,
    "_spatial_coupling_KM_5y_death_sourcedata.csv"
  )
))

## Group summaries----

summary_death <- summarise_ligand_by_group(
  r_patient_max,
  target_ligand,
  "death"
)

summary_death5y <- summarise_ligand_by_group(
  r_patient_max,
  target_ligand,
  "death_5y"
)

summary_recurrence <- summarise_ligand_by_group(
  r_patient_max,
  target_ligand,
  "recurrence"
)

efnb2_group_summary <- bind_rows(
  summary_death,
  summary_death5y,
  summary_recurrence
)

write.csv(
  efnb2_group_summary,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_group_summary.csv"
    )
  ),
  row.names = FALSE
)

## Save patient data----

efnb2_patient_data <- r_patient_max %>%
  filter(
    Ligand == target_ligand
  )

write.csv(
  efnb2_patient_data,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_patient_coupling.csv"
    )
  ),
  row.names = FALSE
)

## Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "05_EFNB2_Coupling_km_sessionInfo.txt"
  )
)
