# Fit each kidney section independently using the current LiDAR package.
source("00_Functions.R")
suppressPackageStartupMessages({library(LiDAR); library(Seurat)})
set.seed(123L)
ids <- sample_info$ID
stopifnot(all(file.exists(vapply(ids,anno_path,character(1)))),all(file.exists(prior_files)))
ltm <- readRDS(prior_files[1]); lr <- readRDS(prior_files[2])
writeLines(paste(prior_files,unname(tools::md5sum(prior_files))),"logs/prior_md5.txt")
for (id in ids) {
  message("Fitting: ",id)
  seu <- qs::qread(anno_path(id)); DefaultAssay(seu) <- "SCT"
  mat <- if(utils::packageVersion("SeuratObject") >= "5.0.0") GetAssayData(seu,assay="SCT",layer="data") else GetAssayData(seu,assay="SCT",slot="data")
  gene_pct <- data.frame(gene=rownames(mat),pct=Matrix::rowMeans(mat>0)); rm(mat)
  coords <- seu@images$spatial@coordinates
  stopifnot(!anyDuplicated(rownames(coords)),setequal(rownames(coords),Cells(seu)))
  coords <- coords[Cells(seu),c("x","y"),drop=FALSE]
  stopifnot(all(is.finite(as.matrix(coords))))
  x <- CreateLiDAR(seu,assay="SCT",layer="data",ligand_target_matrix=ltm,lr_network=lr,coord=coords,coord_cols=c("x","y"))
  x <- ImputeExpr(x,nn=30)
  x <- BuildNetworks(x,n=c(500,700))
  x <- InferResponse(x,normalize=TRUE)
  x <- BinLigandExpr(x,bin=distance_bin,n_bins=dist_threshold,imp=TRUE)
  x <- FitPropagation(x,CalcLigandConc=TRUE,imp=TRUE,permutation_p=FALSE)
  # Aggregate scores are not required by kidney scope analyses.
  if(identical(Sys.getenv("HK_COMPUTE_SCORES"),"TRUE")) x <- ComputeScores(x,mode="aggregate")
  dir.create(dirname(fit_path(id)),recursive=TRUE,showWarnings=FALSE)
  qs::qsave(x,fit_path(id))
  write.csv(kidney_fit(x),file.path(lidar_dir,id,"decay.csv"),row.names=FALSE)
  write.csv(gene_pct,file.path(lidar_dir,id,"gene_pct.csv"),row.names=FALSE)
  rm(x,seu,coords); gc()
}
writeLines(capture.output(sessionInfo()),"logs/02_RunLiDAR_sessionInfo.txt")
