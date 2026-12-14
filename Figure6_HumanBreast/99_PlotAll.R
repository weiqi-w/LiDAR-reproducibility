# Plot-only entry: requires CSV files in Plotdata, not fitted or expression objects.
source('00_Common.R',local=TRUE)
source('00_RunStages.R',local=TRUE)
for(cohort in requested_cohorts()) {
  f <- list.files(file.path(code_root,cohort),pattern='^[0-9][0-9]_Plot\\.R$')
  stopifnot(length(f)==1L)
  run_stage(cohort,f)
}
