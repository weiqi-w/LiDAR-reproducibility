scripts <- c("HumanST/01_Preprocess.R",
  "HumanST/02_RunLiDAR.R",
  "HumanST/03_SpatialOverview.R",
  "HumanST/04_LigandFeatures.R",
  "HumanST/05_FibroblastGroups.R",
  "HumanST/06_FibroblastDEG.R",
  "HumanST/07_FunctionalEnrichment.R",
  "HumanST/08_Benchmark.R",
  "HumanST/09_RankDecay.R",
  "HumanST/10_ROC.R",
  "HumanST/11_CellPhoneDB.R",
  "HumanSC/01_Preprocess.R",
  "HumanSC/02_IL1BExpression.R",
  "HumanSC/03_FibroblastSignature.R",
  "HumanST/12_Plot.R",
  "HumanSC/04_Plot.R")
if(Sys.getenv("HH_REBUILD_TRANSFER")=="1") {
  at <- match("HumanST/10_ROC.R",scripts)
  scripts <- append(scripts,c("LabelTransfer/01_PrepareReferences.R","LabelTransfer/02_MapPredictions.R"),after=at-1L)
}
for (script in scripts) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Failed stage ",script)
}
