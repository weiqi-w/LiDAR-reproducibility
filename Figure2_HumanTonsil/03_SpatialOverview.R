# Export UMAP and spatial annotations from the preprocessed object.
source("00_Functions.R")
suppressPackageStartupMessages(library(Seurat))
require_files(preprocessed_path)
obj_anno <- qs::qread(preprocessed_path)
ids <- Cells(obj_anno)
umap_df <- as.data.frame(Embeddings(obj_anno, "umap"))
stopifnot(ncol(umap_df) == 2L, !anyDuplicated(rownames(umap_df)), setequal(rownames(umap_df), ids))
colnames(umap_df) <- c("UMAP1", "UMAP2")
umap_df$cell <- rownames(umap_df)
umap_df$cluster <- as.character(obj_anno[[]][umap_df$cell, "cluster"])
coords <- obj_anno@images$spatial@coordinates
stopifnot(!anyDuplicated(rownames(coords)), all(ids %in% rownames(coords)))
coords <- coords[ids, , drop = FALSE]
spatial_df <- data.frame(cell = ids, spatial_x = coords$x, spatial_y = coords$y, cluster = as.character(obj_anno[[]][ids,"cluster"]))
stopifnot(!anyNA(spatial_df), all(is.finite(spatial_df$spatial_x)), all(is.finite(spatial_df$spatial_y)))
write_table(umap_df, "UMAP_plot_data.csv")
write_table(spatial_df, "Spatial_plot_data.csv")
# Preserve the cluster palette when the original package helpers are available.
original_cluster <- obj_anno[[]][umap_df$cell, "cluster"]
lev <- if (is.factor(original_cluster)) levels(droplevels(original_cluster)) else as.character(sort(unique(original_cluster)))
if (all(c("select_distinct_colors","order_colors_by_similarity") %in% getNamespaceExports("LiDAR"))) {
  cols <- LiDAR::order_colors_by_similarity(LiDAR::select_distinct_colors(length(lev)))
  write_table(data.frame(cluster = lev, color = unname(cols)), "cluster_colors.csv")
} else {
  write_table(data.frame(cluster=lev,color=grDevices::hcl.colors(length(lev),"Dark 3")), "cluster_colors.csv")
}
record_session("03_SpatialOverview")
