source("00_Functions.R")
library(Seurat)
library(Matrix)
library(org.Mm.eg.db)
library(dplyr)


id = "E9.5_E1S1.MOSTA"


# --- Read raw data ---
counts <- readMM(file.path(raw_dir,"counts.mtx"))
genes <- read.table(file.path(raw_dir,"genes.tsv"), header = FALSE, stringsAsFactors = FALSE)[,1]
barcodes <- read.table(file.path(raw_dir,"barcodes.tsv"), header = FALSE, stringsAsFactors = FALSE)

# Map Ensembl to gene symbols
# symbols <- mapIds(org.Mm.eg.db, keys = genes, column = "SYMBOL",
#                   keytype = "ENSEMBL", multiVals = "first")

stopifnot(nrow(counts)==nrow(barcodes),ncol(counts)==length(genes))
counts <- t(counts)
#rownames(counts) <- as.vector(symbols)
rownames(counts) <- as.vector(genes)
colnames(counts) <- barcodes$V1

counts <- counts[!is.na(rownames(counts)), ]
counts <- counts[!duplicated(rownames(counts)), ]

# Create Seurat object
seu <- CreateSeuratObject(counts = counts, project = id)

# Add metadata
stopifnot(file.exists(file.path(raw_dir,"metadata.csv")),file.exists(file.path(raw_dir,"spatial.csv")))
if (file.exists(file.path(raw_dir,"metadata.csv"))) {
  metadata <- read.csv(file.path(raw_dir,"metadata.csv"), row.names = 1)
  stopifnot(!anyDuplicated(rownames(metadata)), all(Cells(seu) %in% rownames(metadata)))
  seu <- AddMetaData(seu, metadata = metadata[Cells(seu),,drop=FALSE])
}

# Add spatial coordinates
if (file.exists(file.path(raw_dir,"spatial.csv"))) {
  sp_df <- read.csv(file.path(raw_dir,"spatial.csv"), row.names = 1)
  x_col <- intersect(names(sp_df), c("x","pos_x","px","spatial_x","um_x"))[1]
  y_col <- intersect(names(sp_df), c("y","pos_y","py","spatial_y","um_y"))[1]
  #sf <- 3000 / (max(sp_df[[x_col]]) - min(sp_df[[x_col]]))
  sf = 1
  coord_ids <- rownames(sp_df)
  sp_df <- transmute(sp_df, x = as.numeric(.data[[x_col]] * sf),
                     y = as.numeric(.data[[y_col]] * sf))
  rownames(sp_df) <- coord_ids
  stopifnot(all(Cells(seu) %in% rownames(sp_df)))
  sp_df <- sp_df[Cells(seu), , drop = FALSE]
  stopifnot(all(is.finite(as.matrix(sp_df))))
  rownames(sp_df) <- Cells(seu)
  seu@images$spatial <- new(Class = 'SlideSeq', assay = DefaultAssay(seu),
                            coordinates = sp_df, key = "spatial_")
}

# Subset + normalize + PCA/UMAP
seu$annotation %>%table()
seu_anno <- subset(seu, subset = annotation != "NA")
seu_anno <- SCTransform(seu_anno) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims = 1:30)

# Save Seurat object
dir.create(preprocess_dir,recursive=TRUE,showWarnings=FALSE)
saveRDS(seu_anno,seu_file)
gc()