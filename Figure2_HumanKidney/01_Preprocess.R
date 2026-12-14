# Rebuild twelve annotated Seurat objects from the exported h5ad matrices.
source("00_Functions.R")
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(AnnotationDbi); library(org.Hs.eg.db)})
set.seed(123L)
ids <- sample_info$ID
inputs <- c("counts.mtx","genes.tsv","barcodes.tsv","metadata.csv","spatial.csv")
stopifnot(all(file.exists(unlist(lapply(ids,function(id) file.path(raw_path(id),inputs))))))
for (id in ids) {
  message("Preprocessing: ",id)
  root <- raw_path(id)
  counts <- Matrix::readMM(file.path(root,"counts.mtx"))
  genes <- read.table(file.path(root,"genes.tsv"),header=FALSE,stringsAsFactors=FALSE)[,1]
  bc <- read.table(file.path(root,"barcodes.tsv"),header=FALSE,stringsAsFactors=FALSE)[,1]
  stopifnot(nrow(counts)==length(bc),ncol(counts)==length(genes),!anyNA(bc),!anyDuplicated(bc))
  # Preserve the historical first-symbol mapping and first duplicate retention.
  symbols <- AnnotationDbi::mapIds(org.Hs.eg.db,keys=genes,column="SYMBOL",keytype="ENSEMBL",multiVals="first")
  counts <- t(counts)
  rownames(counts) <- unname(symbols); colnames(counts) <- bc
  counts <- counts[!is.na(rownames(counts)),,drop=FALSE]
  counts <- counts[!duplicated(rownames(counts)),,drop=FALSE]
  seu <- CreateSeuratObject(counts=counts,project=id)
  metadata <- read.csv(file.path(root,"metadata.csv"),row.names=1,check.names=FALSE)
  stopifnot(all(Cells(seu) %in% rownames(metadata)),"author_cell_type" %in% names(metadata))
  seu <- AddMetaData(seu,metadata=metadata[Cells(seu),,drop=FALSE])
  sp <- read.csv(file.path(root,"spatial.csv"),row.names=1,check.names=FALSE)
  xc <- intersect(names(sp),c("x","pos_x","px","spatial_x","um_x"))[1]
  yc <- intersect(names(sp),c("y","pos_y","py","spatial_y","um_y"))[1]
  stopifnot(!anyNA(c(xc,yc)),all(Cells(seu) %in% rownames(sp)),all(is.finite(sp[[xc]])),all(is.finite(sp[[yc]])))
  span <- diff(range(sp[[xc]])); stopifnot(span>0)
  # Preserve original scaling before annotated-cell filtering; no translation.
  sf <- 3000/span
  coords <- data.frame(x=sp[[xc]]*sf,y=sp[[yc]]*sf,row.names=rownames(sp))
  coords <- coords[Cells(seu),,drop=FALSE]
  seu@images$spatial <- new("SlideSeq",assay=DefaultAssay(seu),coordinates=coords,key="spatial_")
  keep <- Cells(seu)[!is.na(seu$author_cell_type) & as.character(seu$author_cell_type)!="NA"]
  stopifnot(length(keep)>30L)
  seu <- subset(seu,cells=keep)
  seu <- SCTransform(seu) %>% RunPCA(verbose=FALSE) %>% RunUMAP(dims=1:30)
  DefaultAssay(seu) <- "SCT"
  stopifnot(setequal(Cells(seu),rownames(seu@images$spatial@coordinates)))
  dir.create(dirname(anno_path(id)),recursive=TRUE,showWarnings=FALSE)
  qs::qsave(seu,anno_path(id))
  write.csv(data.frame(ID=id,raw_x_span=span,scale_factor=sf,n_cells=length(Cells(seu))),file.path("logs",paste0(id,"_preprocess.csv")),row.names=FALSE)
  rm(seu,counts); gc()
}
writeLines(capture.output(sessionInfo()),"logs/01_Preprocess_sessionInfo.txt")
