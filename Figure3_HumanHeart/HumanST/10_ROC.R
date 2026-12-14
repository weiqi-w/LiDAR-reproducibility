source("00_Functions.R")
# Recompute only ROC coordinates/AUC using the formal prediction-score rules.
# No label transfer or external method calculation is performed.
library(Seurat); library(pROC)
seu <- qs::qread(anno_file); ids <- colnames(seu); fib_ids <- ids[seu$celltype_noprolif=="Fib"]
label_path <- if(Sys.getenv("HH_REBUILD_TRANSFER")=="1") work_st else external_st
label <- threshold_labels(read_csv(label_path("ROC","NHDF_transfer_metadata.csv")),read_csv(label_path("ROC","FAP_transfer_metadata.csv")),read_csv(label_path("ROC","IL1BmAb_transfer_metadata.csv")),fib_ids)
write_table(label,st("ROC","transfer_label_thresholded.csv"))
# Preserve historical predictor ordering for exact method colors.
raw <- read_benchmark(st("Benchmark","all_result.csv"),ids)
imp <- read_benchmark(st("Benchmark","all_result_imp.csv"),ids)
imp <- imp[,names(raw),drop=FALSE]
aucs <- list()
for(suffix in c("","imp")) {
  mat <- if(suffix=="imp") imp else raw
  mat <- mat[fib_ids,,drop=FALSE]
  for(exp in roc_experiments) {
    y <- label[[exp]]; stopifnot(setequal(unique(y),c("Control","IL1B")))
    rows <- list()
    for(j in seq_along(mat)) {
      pred <- names(mat)[j]
      keep <- !is.na(mat[[pred]])
      stopifnot(setequal(unique(y[keep]),c("Control","IL1B")))
      roc <- pROC::roc(response=y[keep],predictor=mat[[pred]][keep],levels=c("Control","IL1B"),direction="<",quiet=TRUE)
      rows[[j]] <- data.frame(Sensitivity=roc$sensitivities,Specificity=roc$specificities,Predictor=pred,check.names=FALSE)
      aucs[[length(aucs)+1L]] <- data.frame(experiment=exp,suffix=if(suffix=="") "noimp" else suffix,Predictor=pred,method_order=j,AUC=as.numeric(pROC::auc(roc)),n_positive=sum(y[keep]=="IL1B"),n_negative=sum(y[keep]=="Control"),n_excluded=sum(!keep))
    }
    out <- do.call(rbind,rows); out[["1-Specificity"]] <- 1-out$Specificity
    nm <- paste0("ROC_data_",exp,"_",suffix,".csv")
    write_table(out,st("ROC",nm))

  }
}
write_table(do.call(rbind,aucs),st("ROC","ROC_AUC.csv"))
record_session("HumanST_10_ROC")
