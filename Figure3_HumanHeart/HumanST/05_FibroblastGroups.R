source("00_Functions.R")
# Cluster fibroblasts using IL1B aggregate score and myeloid distance.
library(LiDAR); library(Seurat)
seu <- qs::qread(anno_file)
ids <- colnames(seu); m <- get_meta(seu); f <- m$celltype_noprolif=="Fib"
fit <- qs::qread(fit_file)
# Use single-log scores for display.
score <- log10(aggregate_vec(fit, ids) + 1)
co <- data.frame(spot_id=ids,receiver_score=as.numeric(score),distance=m$avg_crossgroup_dist3)[f,,drop=FALSE]
stopifnot(all(is.finite(co$receiver_score)),all(is.finite(co$distance)))

set.seed(123)
km <- kmeans(scale(co[, c("receiver_score", "distance")]),centers = 2)
high <- as.integer(names(which.max(tapply(co$receiver_score,km$cluster,mean))))
co$cluster <- ifelse(km$cluster==high,2L,1L)
g <- integer(length(ids)); g[f] <- co$cluster; seu$fib2group <- g
write_qs(seu,group_file)
write_table(co[,c("spot_id","receiver_score","distance")],st("FibroblastGroups","receiverscore_distance.csv"))
write_table(co,st("FibroblastGroups","distance_cluster.csv"))
p <- get_image_coords(seu); col <- ifelse(m$celltype_noprolif=="Myeloid","#7EA8C5",ifelse(g==2L,"#B75D55",ifelse(g==1L,"#DDA694","grey90")))
write_table(data.frame(spot_id=ids,row=p$imagerow,col=p$imagecol,celltype=m$celltype_noprolif,fib2group=g,color=col),st("FibroblastGroups","cluster_spatial.csv"))
write_table(co,st("fibroblast_groups.csv"))
record_session("HumanST_05_FibroblastGroups")
