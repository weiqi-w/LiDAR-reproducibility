source("00_Functions.R")
# Derive spatial overview tables from preprocessing.

library(Seurat); x <- qs::qread(anno_file); c <- get_image_coords(x)
d <- data.frame(cell=colnames(x),spatial_x=-c$col,spatial_y=c$row,cluster=x$celltype_noprolif)
write_table(d,st("SpatialOverview","Spatial_plot.csv"))
write_table(data.frame(cell=colnames(x),spatial_x=d$spatial_x,spatial_y=d$spatial_y,distance=x$avg_crossgroup_dist3),st("SpatialOverview","Distance F2M.csv"))
record_session("HumanST_03_SpatialOverview")
