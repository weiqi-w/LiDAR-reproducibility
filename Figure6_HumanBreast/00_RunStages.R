# Execute each numbered script in its own environment and dataset directory.
code_root <- normalizePath('.',mustWork=TRUE)
run_stage <- function(cohort, file) {
  wd <- getwd(); on.exit(setwd(wd),add=TRUE)
  setwd(file.path(code_root,cohort))
  message('\n=== ',cohort,' / ',file,' ===')
  sys.source(file,envir=new.env(parent=globalenv()))
  invisible(NULL)
}
