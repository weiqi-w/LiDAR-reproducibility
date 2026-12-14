scripts <- c("00_RunLiDAR.R",
  "01_EdgeDistance.R",
  "02_DistanceGroups.R",
  "03_LigandAssociation.R",
  "04_FunctionalEnrichment.R",
  "05_LigandProfiles.R",
  "06_LigandHeatmap.R",
  "07_SpatialVisualization.R",
  "08_Plot.R")
for (script in scripts) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Failed stage ",script)
}
