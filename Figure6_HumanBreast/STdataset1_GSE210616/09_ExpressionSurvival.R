source("00_Functions.R", local=TRUE)
options(digits=7)
# Pseudobulk expression survival analysis----

library(Matrix)
library(dplyr)
library(ggplot2)
library(survival)
library(survminer)

## Load patient data----

r_patient_max <- readRDS(
  file.path(
    patient_dir,
    "ligand_patient_max_coupling.rds"
  )
)

patient_clinical <- r_patient_max %>%
  filter(
    Ligand == target_ligand
  ) %>%
  distinct(
    Patient.ID,
    .keep_all = TRUE
  )

## Read precomputed pseudobulk logCPM or target-gene expression.
if (file.exists(pseudobulk_input_file)) {
  logCPM <- readRDS(pseudobulk_input_file)
  if (!all(expression_genes %in% rownames(logCPM))) stop("Missing target genes in logCPM.")
  gene_expression <- as.data.frame(t(logCPM[expression_genes, , drop = FALSE]))
  gene_expression$GSE.ID <- rownames(gene_expression)
  gene_expression <- gene_expression %>% dplyr::select(GSE.ID, all_of(expression_genes))
} else stop("Run 02_Pseudobulk.R first")
if (!all(c("GSE.ID", expression_genes) %in% names(gene_expression)) ||
    anyNA(gene_expression$GSE.ID) || anyDuplicated(gene_expression$GSE.ID)) {
  stop("Invalid pseudobulk sample identifiers or target-gene columns.")
}
gene_expression <- gene_expression[gene_expression$GSE.ID %in% selected_samples_qc,,drop=FALSE]
write.csv(gene_expression, file.path(patient_dir, "pseudobulk_target_gene_expression.csv"), row.names = FALSE)

gene_expression <- gene_expression[gene_expression$GSE.ID %in% selected_samples_qc,,drop=FALSE]
## Add expression to clinical data----

expression_clinical <- patient_clinical %>%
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
  event_col = "death_5y",
  time_col = "OS_time_5y",
  cutoff_method = expression_cutoff_method,
  days_per_month = days_per_month,
  title = NULL,
  legend_title = "EFNB2 expression"
)

## EPHB4 survival----

res_EPHB4 <- plot_expression_survival(
  data = expression_clinical,
  value_col = "EPHB4",
  event_col = "death_5y",
  time_col = "OS_time_5y",
  cutoff_method = expression_cutoff_method,
  days_per_month = days_per_month,

  legend_title = "EPHB4 expression"
)

## Combined expression survival----

res_EFNB2_EPHB4 <- plot_expression_survival(
  data = expression_clinical,
  value_col = "EFNB2_EPHB4",
  event_col = "death_5y",
  time_col = "OS_time_5y",
  cutoff_method = expression_cutoff_method,
  days_per_month = days_per_month,

  legend_title = "EFNB2−EPHB4 expression"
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

pseudobulk_df = expression_clinical %>%
  dplyr::select("Ligand","Patient.ID","r",
                "death_5y","OS_time_5y","EFNB2",
                "EPHB4","EFNB2_EPHB4" )

write.csv(pseudobulk_df, file.path(
  figure_dir,
  "EFNB2_EPHB4_pseudobulk_KM_sourcedata.csv"
))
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
