scripts <- c("01_Preprocess.R",
  "02_RunLiDAR.R",
  "03_CalculateMoran.R",
  "04_BenchmarkData.R",
  "05_MoranBenchmark.R",
  "06_FunctionalEnrichment.R",
  "07_AnnotationAnalysis.R",
  "08_CCCClustering.R",
  "09_ClusterAnalysis.R",
  "10_SenderReceiver.R",
  "11_CommunicationSankey.R",
  "12_Plot.R")
for (script in scripts) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Failed stage ",script)
}
