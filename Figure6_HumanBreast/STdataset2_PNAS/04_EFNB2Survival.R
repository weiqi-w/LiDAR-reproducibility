# Reproduce EFNB2 composite-event ROC and survival plots.

library(dplyr)
library(ggplot2)
library(pROC)
library(survival)
library(survminer)

# Create output directories----

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

ligand_clinical_coupling <- readRDS(
  file.path(
    intermediate_dir,
    "ligand_clinical_coupling.rds"
  )
)

# Check target ligand----

if (!target_ligand %in% ligand_clinical_coupling$Ligand) {
  stop(
    target_ligand,
    " is not found in ligand_clinical_coupling."
  )
}

# Prepare target ligand data----

target_ligand_data <- ligand_clinical_coupling %>%
  filter(
    Ligand == target_ligand
  )

if (anyDuplicated(target_ligand_data$SEQ.ID)) {
  stop(
    "Duplicated SEQ.ID found for ",
    target_ligand,
    "."
  )
}

# ROC analysis----

res_roc <- plot_single_ligand_roc(
  data = ligand_clinical_coupling,
  ligand_name = target_ligand,
  outcome_col = "composite_event",
  direction = "<",
  main = paste0(
    target_ligand,
    " spatial coupling and composite event"
  )
)

ggsave(
  file.path(
    figure_dir,
    paste0(
      target_ligand,
      "_spatial_coupling_ROC_composite.pdf"
    )
  ),
  res_roc$plot,
  width = 4,
  height = 4
)

# Save exact ROC analysis data.
roc_sourcedata <- res_roc$data %>%
  transmute(Ligand, SEQ.ID = GSE.ID, r, composite_event = outcome)
write.csv(roc_sourcedata, file.path(figure_dir,
  paste0(target_ligand, "_spatial_coupling_ROC_composite_sourcedata.csv")), row.names = FALSE)

# Save ROC results----

roc_summary <- data.frame(
  Ligand = target_ligand,
  outcome = "composite_event",
  n = nrow(res_roc$data),
  n_event = sum(
    res_roc$data$outcome == 1,
    na.rm = TRUE
  ),
  n_nonevent = sum(
    res_roc$data$outcome == 0,
    na.rm = TRUE
  ),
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
      "_ROC_composite.csv"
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
      "_ROC_curve_composite.csv"
    )
  ),
  row.names = FALSE
)

# Survival analysis----

res_survival <- plot_ligand_survival(
  data = ligand_clinical_coupling,
  ligand = target_ligand,
  event_col = "composite_event",
  time_col = "composite_time",
  cutoff_method = "median",
  minprop = cox_minprop,
  days_per_month = days_per_month,
  colors = c("#5E8C8A", "#D08A5B")
)

# Save survival summary----

survival_summary <- data.frame(
  Ligand = target_ligand,
  endpoint = "Composite event-free survival",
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
      "_survival_composite.csv"
    )
  ),
  row.names = FALSE
)

# Save KM plot----

pdf(
  file.path(
    figure_dir,
    paste0(
      target_ligand,
      "_spatial_coupling_KM_composite.pdf"
    )
  ),
  width = 6,
  height = 6
)

print(
  res_survival$plot
)

dev.off()

# Export survival analysis data in days and months.
km_sourcedata <- res_survival$data %>%
  transmute(Ligand = target_ligand, SEQ.ID = Patient.ID, r,
            composite_event = event, time_months = time, Group) %>%
  left_join(target_ligand_data %>% select(SEQ.ID, composite_time), by = "SEQ.ID") %>%
  select(Ligand, SEQ.ID, r, composite_event, composite_time, time_months, Group)
write.csv(km_sourcedata, file.path(figure_dir,
  paste0(target_ligand, "_spatial_coupling_KM_composite_sourcedata.csv")), row.names = FALSE)

# Group summary----

efnb2_group_summary <- summarise_ligand_by_group(
  data = ligand_clinical_coupling,
  ligand_name = target_ligand,
  group_col = "composite_event"
)

write.csv(
  efnb2_group_summary,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_composite_event_group_summary.csv"
    )
  ),
  row.names = FALSE
)

# Save sample data----

write.csv(
  target_ligand_data,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_sample_coupling.csv"
    )
  ),
  row.names = FALSE
)

saveRDS(
  target_ligand_data,
  file.path(
    intermediate_dir,
    paste0(
      target_ligand,
      "_sample_coupling.rds"
    )
  )
)

# Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "06_plot_EFNB2_results_sessionInfo.txt"
  )
)
