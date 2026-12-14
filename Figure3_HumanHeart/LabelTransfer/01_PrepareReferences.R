source("00_Functions.R")
library(Seurat)
library(harmony)
# Optional upstream preparation. Supply organized 10x directories and original
# metadata. The mouse-to-human converter is the original external reference.
root <- external_st("LabelTransfer")
raw <- file.path(root,"Rawdata")
refdir <- work_st("LabelTransfer","Reference")
dir.create(refdir,recursive=TRUE,showWarnings=FALSE)
set.seed(123)
fit_sct <- function(x,assay="RNA") {
  x <- SCTransform(x,assay=assay,verbose=FALSE)
  x <- RunPCA(x,assay="SCT",npcs=50,verbose=FALSE)
  x <- Seurat::FindNeighbors(x,reduction="pca",dims=1:30)
  x <- FindClusters(x,verbose=FALSE)
  RunUMAP(x,reduction="pca",dims=1:30,return.model=TRUE)
}
read_samples <- function(folder,samples,converter=NULL,project_names=NULL) {
  z <- lapply(seq_along(samples),function(i) {
    m <- Read10X(file.path(folder,samples[i]))
    if(is.list(m)) stop("Expected one gene-expression matrix: ",samples[i])
    if(!is.null(converter)) {
      symbols <- converter(rownames(m))
      stopifnot(length(symbols)==nrow(m),!anyNA(symbols),!any(!nzchar(symbols)))
      rownames(m) <- symbols # Preserve the source converter's behavior.
    }
    if(is.null(project_names)) CreateSeuratObject(m) else CreateSeuratObject(m,project=project_names[i])
  })
  JoinLayers(merge(z[[1]],z[-1]))
}
# NHDF: 16 sample directories, named by the original file's middle token.
# An explicit ordered manifest avoids silently changing merge barcode suffixes.
nh <- read_csv(file.path(raw,"NHDF","samples.csv")); require_cols(nh,"sample")
stopifnot(nrow(nh)==16L); check_ids(nh$sample)
x <- read_samples(file.path(raw,"NHDF"),nh$sample,project_names=nh$sample)
x$condition <- x$orig.ident
x[["percent.mt"]] <- PercentageFeatureSet(x,pattern="^MT-")
x <- subset(x,subset=nFeature_RNA<8000 & nFeature_RNA>300 & nCount_RNA>1000 & nCount_RNA<50000 & percent.mt<10)
x <- fit_sct(x)
x$IL1B <- ifelse(grepl("IL1b",x$condition),"IL1B","Control")
x <- RunHarmony(x,"condition")
x <- RunUMAP(x,reduction="harmony",dims=1:30,return.model=TRUE)
write_rds(x,file.path(refdir,"NHDF_harmony.rds")); rm(x); gc()
# Mouse experiments: original code computes exploratory QC, then overwrites the
# filtered object with the published metadata-barcode subset. Use that final subset.
converter_file <- file.path(root,"ConvertMouseGeneToHuman_121.R")
require_files(converter_file)
conv_env <- new.env(parent=globalenv()); sys.source(converter_file,envir=conv_env)
convert <- get("ConvertMouseGeneToHuman_121",envir=conv_env,inherits=FALSE)
prepare_mouse <- function(folder,samples,metadata,barcode_col) {
  x <- read_samples(folder,samples,converter=convert)
  md <- read_csv(file.path(folder,metadata)); require_cols(md,barcode_col)
  check_ids(as.character(md[[barcode_col]]),"reference metadata barcodes")
  ids <- colnames(x)[colnames(x)%in%md[[barcode_col]]]
  stopifnot(length(ids)>0L)
  x <- subset(x,cells=ids)
  md <- md[match(colnames(x),md[[barcode_col]]),,drop=FALSE]; rownames(md) <- colnames(x)
  x <- AddMetaData(x,md)
  fit_sct(x)
}
# FAP merge order in the supplied script: Iso_plus, Iso_neg, IL1_plus, IL1_neg.
fap <- prepare_mouse(file.path(raw,"FAP"),c("GSM8354697","GSM8354696","GSM8354699","GSM8354698"),"GSE270904_metadata.csv","Barcode")
require_cols(fap@meta.data,"condition2")
stopifnot(all(c("Isotype_Pos","Isotype_Neg","IL1b_Pos","IL1b_Neg")%in%fap$condition2))
write_rds(fap,file.path(refdir,"preprocessed_4group_converted.rds")); rm(fap); gc()
# IL1BmAb reference: Sham / Iso / Il1, then Sham + Iso only for the formal ROC.
mab <- prepare_mouse(file.path(raw,"IL1BmAb"),c("GSM8366302","GSM8366303","GSM8366304"),"GSE270961_metadata.csv","barcode")
require_cols(mab@meta.data,c("condition","predicted.celltype.l1"))
write_rds(mab,file.path(refdir,"preprocessed_3group_converted.rds"))
mab <- subset(mab,subset=condition%in%c("Sham","Iso"))
stopifnot(setequal(unique(as.character(mab$condition)),c("Sham","Iso")))
mab <- fit_sct(mab)
write_rds(mab,file.path(refdir,"sham_iso_converted.rds"))
record_session("LabelTransfer_01_PrepareReferences")
