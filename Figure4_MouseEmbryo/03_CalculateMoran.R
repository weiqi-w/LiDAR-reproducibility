source("00_Functions.R")
library(Seurat); library(Matrix); library(spdep); library(purrr); library(tibble)
seu <- readRDS(seu_file); x <- readRDS(lidar_file)
score_mat <- x@Lidarscore@aggregated_score
coords <- GetTissueCoordinates(seu)
stopifnot(setequal(rownames(coords),rownames(score_mat)))
coords <- coords[rownames(score_mat),c("x","y"),drop=FALSE]
lw <- nb2listw(knn2nb(knearneigh(coords,k=6)),style="W")
valid <- function(z) all(is.finite(z)) && var(z)>0
moran <- function(mat) map_dfr(colnames(mat),function(gene){
 z <- as.numeric(mat[,gene]); if(!valid(z)) return(tibble(ligand=gene,Moran_I=NA_real_,p_value=NA_real_))
 test <- moran.test(z,lw); tibble(ligand=gene,Moran_I=unname(test$estimate[["Moran I statistic"]]),p_value=test$p.value)
})
write.csv(moran(score_mat),lidar_moran_file,row.names=FALSE)
local <- map_dfr(colnames(score_mat),function(gene){
 z <- as.numeric(score_mat[,gene]); if(!valid(z)) return(NULL)
 m <- localmoran(z,lw); tibble(cell=rownames(score_mat),ligand=gene,local_I=m[,1],local_p=m[,5])
})
write.csv(local,lidar_local_moran_file,row.names=FALSE)
# Binary ligand/receptor adjacency; sum un-imputed receptor expression.
lig <- fit_table(x)$Ligand; rec <- x@DB@receptorname; lr <- x@DB@lr_list
lr <- unique(lr[lr$from %in% lig & lr$to %in% rec,c("from","to")])
a <- sparseMatrix(i=match(lr$from,lig),j=match(lr$to,rec),x=1,dims=c(length(lig),length(rec)),dimnames=list(lig,rec))
r <- t(a %*% x@Data@receptor_exp[rec,rownames(score_mat),drop=FALSE])
dir.create(dirname(receptor_score_file),recursive=TRUE,showWarnings=FALSE)
write.csv(as.matrix(r),receptor_score_file)
write.csv(moran(r),receptor_moran_file,row.names=FALSE)
