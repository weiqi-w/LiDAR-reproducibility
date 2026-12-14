source("00_Functions.R")
library(Seurat)
root <- external_st("LabelTransfer")
refdir <- work_st("LabelTransfer","Reference")
refpaths <- c(NHDF=file.path(refdir,"NHDF_harmony.rds"),FAP=file.path(refdir,"preprocessed_4group_converted.rds"),IL1BmAb=file.path(refdir,"sham_iso_converted.rds"))
require_files(refpaths)
set.seed(123)
seu <- qs::qread(anno_file)
ids <- colnames(seu)[seu$celltype_noprolif=="Fib"]
query_file <- file.path(data_root,"data_intermediate","human_spatial_fib_afterumap.rds")
  query <- subset(seu,cells=ids)
  query <- SCTransform(query,assay="Spatial",verbose=FALSE)
  query <- RunPCA(query,assay="SCT",npcs=50,verbose=FALSE)
  query <- Seurat::FindNeighbors(query,reduction="pca",dims=1:30)
  query <- FindClusters(query,verbose=FALSE)
  query <- RunUMAP(query,reduction="pca",dims=1:30,return.model=TRUE)
  write_rds(query,query_file)
map_reference <- function(reference,query,reduction,refdata) {
  require_cols(reference@meta.data,unname(unlist(refdata)))
  anchors <- FindTransferAnchors(reference=reference,query=query,reference.assay="SCT",normalization.method="SCT",reference.reduction=reduction,dims=1:50)
  MapQuery(anchorset=anchors,query=query,reference=reference,refdata=refdata,reference.reduction=reduction,reduction.model="umap")
}
# Only the prediction fields used by the paper's ROC are transferred here.
# Other exploratory labels are not needed for the formal analysis.
for(e in names(refpaths)) {
  ref <- readRDS(refpaths[[e]])
  reduction <- if(e=="NHDF") "harmony" else "pca"
  refdata <- switch(e,NHDF=list(NHDF="condition",NHDF_IL1B="IL1B"),FAP=list(condition_4group="condition2"),IL1BmAb=list(condition_sham_iso="condition",human_sham_iso="predicted.celltype.l1"))
  mapped <- map_reference(ref,query,reduction,refdata)
  d <- get_meta(mapped); fields <- roc_transfer_fields[[e]]
  require_cols(d,fields,e)
  d <- data.frame(cell=rownames(d),d[,fields,drop=FALSE],check.names=FALSE)
  d <- align_rows(d,ids,e,"cell")
  write_table(d,work_st("ROC",paste0(e,"_transfer_metadata.csv")))
  rm(ref,mapped,d); gc()
}
record_session("LabelTransfer_02_MapPredictions")
