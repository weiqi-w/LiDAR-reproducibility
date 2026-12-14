# Full calculation from Visium and clinical inputs (including external Cell2location results).
source('00_Common.R',local=TRUE)
source('00_RunStages.R',local=TRUE)
for (cohort in requested_cohorts()) {
  fs <- list.files(file.path(code_root,cohort),pattern='^[0-9][0-9]_.*\\.R$')
  fs <- fs[!startsWith(fs,'00_') & !grepl('_Plot\\.R$',fs)]
  for(f in sort(fs)) run_stage(cohort,f)
}

source('99_PlotAll.R',local=TRUE)
