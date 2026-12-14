# Rebuild the annotated Slide-tags Seurat object from raw data.
source("00_Functions.R")
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(readr)})
set.seed(123L)
paths <- file.path(raw_dir, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz", "HumanTonsil_metadata.csv", "HumanTonsil_spatial.csv"))
require_files(paths)
mat <- ReadMtx(mtx = paths[1], features = paths[2], cells = paths[3], feature.column = 2)
obj <- CreateSeuratObject(counts = mat, project = "HumanTonsil_SlideTags")
ids <- Cells(obj)
find_column <- function(df, candidates, label) {
  v <- intersect(candidates, names(df))
  if (!length(v)) stop("Cannot find ", label, " column")
  v[1]
}
barcode_names <- c("barcode","cell","cell_id","Cell","Barcode","NAME")
meta <- as.data.frame(readr::read_csv(paths[4], show_col_types = FALSE))
bc <- find_column(meta, barcode_names, "metadata barcode")
stopifnot(!anyNA(meta[[bc]]), !anyDuplicated(meta[[bc]]), all(ids %in% meta[[bc]]), "cluster" %in% names(meta))
rownames(meta) <- meta[[bc]]
meta <- meta[ids, , drop = FALSE]; meta$barcode <- NULL
obj <- AddMetaData(obj, metadata = meta)
sp <- read.csv(paths[5], check.names = FALSE, stringsAsFactors = FALSE)
bc <- find_column(sp, barcode_names, "spatial barcode")
xc <- find_column(sp, c("x","X","pos_x","px","spatial_x","um_x"), "x")
yc <- find_column(sp, c("y","Y","pos_y","py","spatial_y","um_y"), "y")
stopifnot(!anyNA(sp[[bc]]), !anyDuplicated(sp[[bc]]), all(ids %in% sp[[bc]]))
coords <- data.frame(x = as.numeric(sp[[xc]]), y = as.numeric(sp[[yc]]), row.names = sp[[bc]])
coords <- coords[ids, , drop = FALSE]
stopifnot(all(is.finite(as.matrix(coords))))
# Use the same SlideSeq image representation as the historical script.
obj@images$spatial <- new("SlideSeq", assay = DefaultAssay(obj), coordinates = coords, key = "spatial_")
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)
obj <- FindVariableFeatures(obj, nfeatures = 3000)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30)
# Preserve the historical annotated-cell subset; exclude both literal and missing NA.
keep <- ids[!is.na(obj$cluster) & as.character(obj$cluster) != "NA"]
stopifnot(length(keep) > 30L)
obj_anno <- subset(obj, cells = keep)
obj_anno <- SCTransform(obj_anno, verbose = FALSE)
obj_anno <- RunPCA(obj_anno, verbose = FALSE)
obj_anno <- RunUMAP(obj_anno, dims = 1:30)
DefaultAssay(obj_anno) <- "SCT"
stopifnot(identical(Cells(obj_anno), rownames(obj_anno@meta.data)))
stopifnot(setequal(Cells(obj_anno), rownames(obj_anno@images$spatial@coordinates)))
qs::qsave(obj_anno, preprocessed_path)
record_session("01_Preprocess")
