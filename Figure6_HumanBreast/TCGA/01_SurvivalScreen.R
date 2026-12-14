source("00_Functions.R", local=TRUE)
options(digits=7)
# Screen ligand expression and LR expression products for five-year OS.

tcga <- load_tcga_data()
tcga_5y <- ligand_survival_analysis(
  expr.symbol = tcga$expr,
  lr_network = tcga$lr_network,
  meta = tcga$meta,
  time_col = "OS.time", event_col = "OS",
  minprop = survival_minprop
)

# Prefix five-year survival statistics.
tcga_5y_cox <- tcga_5y$results
tcga_5y_cox_prefixed <- tcga_5y_cox %>%
  rename_with(~ paste0("tcga_5y_", .x), -Ligand)
write.csv(tcga_5y_cox_prefixed,
          file.path(table_dir, "TCGA_ligand_survival_screen.csv"), row.names = FALSE)
write.csv(tcga_5y$diagnostics,
          file.path(table_dir, "TCGA_5y_ligand_screen_diagnostics.csv"), row.names = FALSE)
if (!nrow(tcga_5y_cox)) warning("No ligands completed screening; see diagnostics.")
writeLines(capture.output(sessionInfo()),
           file.path(log_dir, "01_SurvivalScreen_sessionInfo.txt"))
