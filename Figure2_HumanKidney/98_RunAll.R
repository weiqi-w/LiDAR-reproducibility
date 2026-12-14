scripts <- c("01_Preprocess.R",
  "02_RunLiDAR.R",
  "03_LigandScope.R",
  "04_SampleSimilarity.R",
  "05_ScopeMarkers.R",
  "06_FunctionalEnrichment.R",
  "07_ScopeHeatmap.R",
  "08_LigandProfiles.R",
  "09_Plot.R")
for (script in scripts) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Failed stage ",script)
}
