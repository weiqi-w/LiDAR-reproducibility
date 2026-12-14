source("00_Functions.R", local=TRUE)
options(digits=7)
# Compare EFNB2 and EPHB4 expression with composite-event survival.

library(dplyr)
library(ggplot2)
library(survival)
library(survminer)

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

# Read precomputed expression and check sample coverage.
gene_expression <- read_pseudobulk_expression(patient_dir, expression_genes)
missing_expression <- setdiff(target_ligand_data$GSE.ID, gene_expression$GSE.ID)
if (length(missing_expression) > 0) {
  warning("No expression data for: ", paste(missing_expression, collapse = ", "))
}

gene_expression <- gene_expression[gene_expression$GSE.ID %in% selected_samples_qc,,drop=FALSE]
## Add expression to clinical data----

expression_clinical <- target_ligand_data %>%
  left_join(
    gene_expression,
    by = "GSE.ID"
  )

write.csv(
  expression_clinical,
  file.path(
    table_dir,
    paste0(
      target_ligand,
      "_expression_clinical.csv"
    )
  ),
  row.names = FALSE
)

## Define combined expression----

expression_clinical <- expression_clinical %>%
  mutate(
    EFNB2_EPHB4 = EFNB2 + EPHB4
  )

## EFNB2 survival----

res_EFNB2 <- plot_expression_survival(
  data = expression_clinical,
  value_col = "EFNB2",
  event_col = "composite_event",
  time_col = "composite_time",
  cutoff_method = expression_cutoff_method,
  days_per_month = days_per_month,
  title = NULL,
  legend_title = "EFNB2 expression",
  colors = c("#5E8C8A", "#D08A5B")
)

## EPHB4 survival----

res_EPHB4 <- plot_expression_survival(
  data = expression_clinical,
  value_col = "EPHB4",
  event_col = "composite_event",
  time_col = "composite_time",
  cutoff_method = expression_cutoff_method,
  days_per_month = days_per_month,

  colors = c("#5E8C8A", "#D08A5B")
)

## Combined expression survival----

res_EFNB2_EPHB4 <- plot_expression_survival(
  data = expression_clinical,
  value_col = "EFNB2_EPHB4",
  event_col = "composite_event",
  time_col = "composite_time",
  cutoff_method = expression_cutoff_method,
  days_per_month = days_per_month,

  legend_title = "EFNB2-EPHB4 expression",
  colors = c("#5E8C8A", "#D08A5B")
)

## Save survival summary----

# Freeze group assignments and time/event values from the actual analysis.
km_inputs <- list(EFNB2=res_EFNB2$data,EPHB4=res_EPHB4$data,EFNB2_EPHB4=res_EFNB2_EPHB4$data)
km_plot_data <- dplyr::bind_rows(lapply(names(km_inputs),function(nm) dplyr::mutate(km_inputs[[nm]],Variable=nm,.before=1)))
write.csv(km_plot_data,file.path(figure_dir,"EFNB2_EPHB4_pseudobulk_KM_plot_data.csv"),row.names=FALSE)

expression_survival_summary <- data.frame(
  Variable = c(
    "EFNB2",
    "EPHB4",
    "EFNB2_EPHB4"
  ),
  cutoff = c(
    res_EFNB2$cutoff,
    res_EPHB4$cutoff,
    res_EFNB2_EPHB4$cutoff
  ),
  HR = c(
    res_EFNB2$HR,
    res_EPHB4$HR,
    res_EFNB2_EPHB4$HR
  ),
  CI_low = c(
    res_EFNB2$CI_low,
    res_EPHB4$CI_low,
    res_EFNB2_EPHB4$CI_low
  ),
  CI_high = c(
    res_EFNB2$CI_high,
    res_EPHB4$CI_high,
    res_EFNB2_EPHB4$CI_high
  ),
  Cox_p = c(
    res_EFNB2$Cox_p,
    res_EPHB4$Cox_p,
    res_EFNB2_EPHB4$Cox_p
  )
)

write.csv(
  expression_survival_summary,
  file.path(
    table_dir,
    "EFNB2_EPHB4_expression_survival.csv"
  ),
  row.names = FALSE
)

## Combine KM plots----

# Save the joined expression source table and exact model inputs for each curve.
km_sourcedata <- expression_clinical %>%
  dplyr::select(Ligand, SEQ.ID, composite_event, composite_time, EFNB2, EPHB4, EFNB2_EPHB4)
write.csv(km_sourcedata, file.path(figure_dir, "EFNB2_EPHB4_pseudobulk_KM_sourcedata.csv"), row.names = FALSE)
expr_results <- list(EFNB2 = res_EFNB2, EPHB4 = res_EPHB4, EFNB2_EPHB4 = res_EFNB2_EPHB4)
expression_km_analysis <- bind_rows(lapply(names(expr_results), function(variable) {
  expr_results[[variable]]$data %>%
    transmute(Variable = variable, SEQ.ID = Patient.ID, value,
              composite_event = event, time_months = time, Group)
})) %>% left_join(target_ligand_data %>% dplyr::select(SEQ.ID, composite_time), by = "SEQ.ID")
write.csv(expression_km_analysis, file.path(figure_dir, "EFNB2_EPHB4_pseudobulk_KM_analysis_data.csv"), row.names = FALSE)

## Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "07_pseudobulk_expression_survival_sessionInfo.txt"
  )
)
