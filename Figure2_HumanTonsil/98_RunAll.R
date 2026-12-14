scripts <- c("01_Preprocess.R",
  "02_RunLiDAR.R",
  "03_SpatialOverview.R",
  "04_LigandTypes.R",
  "05_LigandFeatures.R",
  "06_Sensitivity.R",
  "07_Plot.R")
for (script in scripts) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Failed stage ",script)
}
