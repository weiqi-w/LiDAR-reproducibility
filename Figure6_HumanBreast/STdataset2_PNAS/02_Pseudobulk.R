source("00_Functions.R",local=TRUE)
library(Seurat)
# Original pseudobulk definition: sum the full filtered 10x count matrix per selected sample.
# Do not substitute SCT values or PNAS annotation-subset counts.
counts <- lapply(selected_samples_qc,function(id){
  raw <- file.path(paths$data,"raw_visium",id)
  if(cohort=="STdataset2_PNAS" && dir.exists(file.path(raw,"outs"))) raw <- file.path(raw,"outs")
  f <- file.path(raw,"filtered_feature_bc_matrix.h5")
  if(!file.exists(f)) stop("Missing raw H5: ",f)
  x <- Seurat::Read10X_h5(f)
  if(is.list(x)) x <- x[["Gene Expression"]]
  if(is.null(x)) stop("No Gene Expression matrix: ",id)
  Matrix::rowSums(x)
})
names(counts) <- selected_samples_qc
common <- Reduce(intersect,lapply(counts,names))
m <- do.call(cbind,lapply(counts,function(x)x[common])); colnames(m) <- selected_samples_qc
stopifnot(all(expression_genes %in% rownames(m)))
dge <- edgeR::DGEList(counts=m)
keep <- edgeR::filterByExpr(dge); keep[match(expression_genes,rownames(m))] <- TRUE
dge <- dge[keep,,keep.lib.sizes=FALSE]; dge <- edgeR::calcNormFactors(dge,method="TMM")
logCPM <- edgeR::cpm(dge,log=TRUE,prior.count=1)
saveRDS(logCPM,file.path(patient_dir,"pseudobulk_logCPM.rds"))
write.csv(data.frame(GSE.ID=colnames(logCPM),t(logCPM[expression_genes,,drop=FALSE]),check.names=FALSE),file.path(patient_dir,"pseudobulk_target_gene_expression.csv"),row.names=FALSE)
