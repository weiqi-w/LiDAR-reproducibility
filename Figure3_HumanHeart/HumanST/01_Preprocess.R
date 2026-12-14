source("00_Functions.R")
# Full ST preprocessing from the supplied ACH0011 Seurat RDS.
library(Seurat)
set.seed(123)
x <- UpdateSeuratObject(readRDS(external_st("Rawdata","ACH0011.rds")))
DefaultAssay(x) <- "SCT"
x <- RunPCA(x)
x <- RunUMAP(x,reduction="pca",dims=1:30,verbose=FALSE)
ids <- colnames(x); coords <- get_image_coords(x)
mat <- get_layer(x,"c2l","data"); stopifnot(setequal(colnames(mat),ids))
mat <- mat[rownames(mat)!="prolif",ids,drop=FALSE]
x$celltype_noprolif <- apply(mat,2,function(v) rownames(mat)[which.max(v)])
x$spatial_y <- coords$row; x$spatial_x <- -coords$col
require_cols(coords,c("imagecol","imagerow"))
f <- x$celltype_noprolif=="Fib"; m <- x$celltype_noprolif=="Myeloid"
stopifnot(sum(m)>=3L,any(f))
nn <- RANN::nn2(as.matrix(coords[m,c("imagecol","imagerow")]),query=as.matrix(coords[f,c("imagecol","imagerow")]),k=3)
d <- rep(NA_real_,length(ids)); d[f] <- rowMeans(nn$nn.dists)
x$avg_crossgroup_dist3 <- d
write_qs(x,anno_file); record_session("HumanST_01_Preprocess")
