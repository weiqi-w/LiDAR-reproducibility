scripts <- c("06_Plots.R")
for (script in scripts) {
  message("Running ",script)
  status <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Failed stage ",script)
}
