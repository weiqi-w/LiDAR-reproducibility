source("00_Functions.R")
# Build SC objects from exported matrix and metadata.
library(Seurat); library(Matrix); library(org.Hs.eg.db); library(AnnotationDbi)
set.seed(123)
raw <- external_sc("Rawdata")
require_files(file.path(raw,c("counts.mtx","genes.tsv","barcodes.tsv","metadata.csv","harmony.csv")))
counts <- readMM(file.path(raw,"counts.mtx")); genes <- read.table(file.path(raw,"genes.tsv"),header=FALSE,stringsAsFactors=FALSE)[,1]; barcodes <- read.table(file.path(raw,"barcodes.tsv"),header=FALSE,stringsAsFactors=FALSE)[,1]
stopifnot(nrow(counts)==length(barcodes),ncol(counts)==length(genes)); check_ids(barcodes)
symbols <- mapIds(org.Hs.eg.db,keys=genes,column="SYMBOL",keytype="ENSEMBL",multiVals="first")
counts <- t(counts); rownames(counts) <- unname(symbols[genes]); colnames(counts) <- barcodes
counts <- counts[!is.na(rownames(counts)),,drop=FALSE]; counts <- counts[!duplicated(rownames(counts)),,drop=FALSE]
x <- CreateSeuratObject(counts=counts,project="All-snRNA-Spatial"); rm(counts); invisible(gc())
ids <- colnames(x); md <- align_rows(read_csv(file.path(raw,"metadata.csv"),row.names=1),ids,"SC metadata")
x <- AddMetaData(x,metadata=md)
h <- align_rows(read_csv(file.path(raw,"harmony.csv"),row.names=1),ids,"Harmony")
colnames(h) <- paste0("HARM_",seq_len(ncol(h)))
x[["harmony"]] <- CreateDimReducObject(embeddings=as.matrix(h),key="HARM_",assay=DefaultAssay(x))
if(file.exists(file.path(raw,"spatial.csv"))) {
  p <- read_csv(file.path(raw,"spatial.csv"),row.names=1)
  xc <- intersect(names(p),c("x","pos_x","px","spatial_x","um_x"))[1]; yc <- intersect(names(p),c("y","pos_y","py","spatial_y","um_y"))[1]
  stopifnot(!is.na(xc),!is.na(yc)); sf <- 3000/diff(range(p[[xc]])); stopifnot(is.finite(sf),sf>0)
  p <- align_rows(p,ids,"SC coordinates")
  coords <- data.frame(x=p[[xc]]*sf,y=p[[yc]]*sf,row.names=ids)
  x@images$spatial <- new("SlideSeq",assay=DefaultAssay(x),coordinates=coords,key="spatial_")
}
require_cols(x@meta.data,c("cell_type","major_labl","patient_region_id"))
fib <- subset(x,subset=cell_type=="fibroblast of cardiac tissue")
fib <- NormalizeData(fib,normalization.method="LogNormalize",scale.factor=10000)
fib <- FindVariableFeatures(fib,selection.method="vst",nfeatures=2000)
fib <- ScaleData(fib,features=rownames(fib)); fib <- RunPCA(fib)
map <- read_csv(external_sc("meta_days.csv")); check_ids(map$patient_region_id)
idx <- match(fib$patient_region_id,map$patient_region_id)
if(anyNA(idx)) stop("Missing patient-region time mapping: ",paste(unique(fib$patient_region_id[is.na(idx)]),collapse=", "))
fib$days.after.infarction <- map$days.after.infarction[idx]
write_qs(x,sc_file); write_qs(fib,sc_fib_file)
record_session("HumanSC_01_Preprocess")
