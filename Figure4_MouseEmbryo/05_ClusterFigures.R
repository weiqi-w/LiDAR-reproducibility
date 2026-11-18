# Compare saved LiDAR and ligand-expression clusters with anatomical annotations.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(pheatmap)
library(ggrastr)

figure_dir <- file.path(main_figure_dir, "ccc_clustering")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
seu_anno <- readRDS(file.path(ccc_intermediate_dir, "seu_ccc_clustered.rds"))
cluster_parameters <- readRDS(file.path(ccc_intermediate_dir, "ccc_clustering_parameters.rds"))
sig_ligand_df <- cluster_parameters$selected_ligands
shared_dims <- cluster_parameters$shared_dims
ccc_resolution <- cluster_parameters$resolution
expression_resolution <- cluster_parameters$expression_resolution

# Prepare cluster and annotation table----

cluster_annotation_df <- data.frame(
  cell = Cells(seu_anno),
  annotation = seu_anno$annotation,
  lidar_cluster = seu_anno$ccc_cluster,
  ligand_exp_cluster = seu_anno$ligand_exp_cluster,
  stringsAsFactors = FALSE
)

# LiDAR cluster annotation composition----

lidar_annotation_table <- table(
  cluster_annotation_df$lidar_cluster,
  cluster_annotation_df$annotation
)

lidar_annotation_prop <- prop.table(lidar_annotation_table, margin = 1)
lidar_annotation_mat <- as.matrix(lidar_annotation_prop)

# Ligand-expression cluster annotation composition----

exp_annotation_table <- table(
  cluster_annotation_df$ligand_exp_cluster,
  cluster_annotation_df$annotation
)

exp_annotation_prop <- prop.table(exp_annotation_table, margin = 1)
exp_annotation_mat <- as.matrix(exp_annotation_prop)

# Order annotation columns----

annotation_keep <- annotation_order[annotation_order %in% colnames(lidar_annotation_mat)]
annotation_extra <- setdiff(colnames(lidar_annotation_mat), annotation_order)
annotation_cols <- c(annotation_keep, annotation_extra)

lidar_annotation_mat <- lidar_annotation_mat[, annotation_cols, drop = FALSE]
exp_annotation_mat <- exp_annotation_mat[, annotation_cols, drop = FALSE]

# Order LiDAR clusters----

if (setequal(row_order, rownames(lidar_annotation_mat))) {
  lidar_row_order <- row_order
} else {
  lidar_row_order <- rownames(lidar_annotation_mat)[order(apply(lidar_annotation_mat, 1, which.max), -apply(lidar_annotation_mat, 1, max))]
}
lidar_annotation_mat <- lidar_annotation_mat[lidar_row_order, , drop = FALSE]

# Order ligand-expression clusters----

exp_dominant_annotation <- apply(exp_annotation_mat, 1, which.max)
exp_max_prop <- apply(exp_annotation_mat, 1, max)

exp_row_order <- order(exp_dominant_annotation, -exp_max_prop)
exp_annotation_mat <- exp_annotation_mat[exp_row_order, , drop = FALSE]

# Prepare LiDAR heatmap labels----

lidar_display_mat <- lidar_annotation_mat
lidar_display_mat[lidar_display_mat <= 0.3] <- NA
lidar_display_mat <- round(lidar_display_mat, 1)
lidar_display_char <- ifelse(is.na(lidar_display_mat), "", sprintf("%.1f", lidar_display_mat))

# Plot LiDAR cluster-annotation heatmap----

p_lidar_heatmap <- pheatmap(
  lidar_annotation_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  color = colorRampPalette(c("white", "#798FC7"))(100),
  display_numbers = lidar_display_char,
  border_color = "grey80",
  silent = TRUE
)

pdf(file.path(figure_dir, "lidar_cluster_annotation_heatmap.pdf"), width = 4, height = 4)
grid::grid.newpage()
grid::grid.draw(p_lidar_heatmap$gtable)
dev.off()

lidar_heatmap_sourcedata <- lidar_annotation_mat %>%
  as.data.frame() %>%
  rownames_to_column("lidar_cluster")

write.csv(
  lidar_heatmap_sourcedata,
  file.path(figure_dir, "lidar_cluster_annotation_heatmap_sourcedata.csv"),
  row.names = FALSE
)

# Prepare ligand-expression heatmap labels----

exp_display_mat <- exp_annotation_mat
exp_display_mat[exp_display_mat <= 0.3] <- NA
exp_display_mat <- round(exp_display_mat, 1)
exp_display_char <- ifelse(is.na(exp_display_mat), "", sprintf("%.1f", exp_display_mat))

# Plot ligand-expression cluster-annotation heatmap----

p_exp_heatmap <- pheatmap(
  exp_annotation_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  color = colorRampPalette(c("white", "#B85C5C"))(100),
  display_numbers = exp_display_char,
  border_color = "grey80",
  silent = TRUE
)

pdf(file.path(figure_dir, "ligand_expression_cluster_annotation_heatmap.pdf"), width = 4, height = 4)
grid::grid.newpage()
grid::grid.draw(p_exp_heatmap$gtable)
dev.off()

exp_heatmap_sourcedata <- exp_annotation_mat %>%
  as.data.frame() %>%
  rownames_to_column("ligand_exp_cluster")

write.csv(
  exp_heatmap_sourcedata,
  file.path(figure_dir, "ligand_expression_cluster_annotation_heatmap_sourcedata.csv"),
  row.names = FALSE
)

# Prepare spatial plotting data----

coords <- Seurat::GetTissueCoordinates(seu_anno)

plot_data <- data.frame(
  cell = rownames(coords),
  x = coords[, 1],
  y = -coords[, 2],
  stringsAsFactors = FALSE
) %>%
  left_join(cluster_annotation_df, by = "cell")

if (anyNA(plot_data$annotation) || anyNA(plot_data$lidar_cluster) || anyNA(plot_data$ligand_exp_cluster)) {
  stop("Failed to match spatial coordinates to cluster or annotation.")
}

# Plot anatomical annotation----

p_annotation <- ggplot(plot_data, aes(x = x, y = y, color = annotation)) +
  ggrastr::geom_point_rast(size = 0.2, raster.dpi = 600) +
  scale_color_manual(values = annotation_colors) +
  coord_fixed() +
  theme_Lidar2(border = FALSE) +
  labs(color = "Annotation") +
  guides(color = guide_legend(override.aes = list(size = 4))) +
  theme(legend.text = element_text(size = 12), legend.title = element_text(size = 14))

ggsave(
  file.path(figure_dir, "spatial_annotation.pdf"),
  p_annotation,
  width = 5,
  height = 5
)

write.csv(
  plot_data %>% select(cell, x, y, annotation),
  file.path(figure_dir, "spatial_annotation_sourcedata.csv"),
  row.names = FALSE
)

# Plot LiDAR clusters----

lidar_cluster_levels <- as.character(sort(as.numeric(unique(plot_data$lidar_cluster))))
missing_colors <- setdiff(lidar_cluster_levels, names(ccc_colors))

if (length(missing_colors) > 0) {
  ccc_colors <- c(ccc_colors, setNames(grDevices::hcl.colors(length(missing_colors), "Dark 3"), missing_colors))
}

plot_data$lidar_cluster <- factor(plot_data$lidar_cluster, levels = lidar_cluster_levels)

p_lidar_cluster <- ggplot(plot_data, aes(x = x, y = y, color = lidar_cluster)) +
  ggrastr::geom_point_rast(size = 0.2, raster.dpi = 600) +
  scale_color_manual(values = ccc_colors) +
  coord_fixed() +
  theme_Lidar2(border = FALSE) +
  labs(color = "LiDAR cluster") +
  guides(color = guide_legend(override.aes = list(size = 4))) +
  theme(legend.text = element_text(size = 12), legend.title = element_text(size = 14))

ggsave(
  file.path(figure_dir, "spatial_lidar_cluster.pdf"),
  p_lidar_cluster,
  width = 4.5,
  height = 5
)

write.csv(
  plot_data %>% select(cell, x, y, lidar_cluster),
  file.path(figure_dir, "spatial_lidar_cluster_sourcedata.csv"),
  row.names = FALSE
)

# Prepare ligand-expression cluster colors----

exp_cluster_levels <- as.character(sort(as.numeric(unique(plot_data$ligand_exp_cluster))))

missing_exp_colors <- setdiff(exp_cluster_levels, names(exp_cluster_colors))

if (length(missing_exp_colors) > 0) {
  exp_cluster_colors <- c(exp_cluster_colors, setNames(grDevices::hcl.colors(length(missing_exp_colors), "Dark 3"), missing_exp_colors))
}

plot_data$ligand_exp_cluster <- factor(
  plot_data$ligand_exp_cluster,
  levels = exp_cluster_levels
)

# Plot ligand-expression clusters----

p_exp_cluster <- ggplot(plot_data, aes(x = x, y = y, color = ligand_exp_cluster)) +
  ggrastr::geom_point_rast(size = 0.2, raster.dpi = 600) +
  scale_color_manual(values = exp_cluster_colors) +
  coord_fixed() +
  theme_Lidar2(border = FALSE) +
  labs(color = "Lig exp clu") +
  guides(color = guide_legend(override.aes = list(size = 4))) +
  theme(legend.text = element_text(size = 12), legend.title = element_text(size = 14))

ggsave(
  file.path(figure_dir, "spatial_ligand_expression_cluster.pdf"),
  p_exp_cluster,
  width = 4.5,
  height = 5
)

write.csv(
  plot_data %>% select(cell, x, y, ligand_exp_cluster),
  file.path(figure_dir, "spatial_ligand_expression_cluster_sourcedata.csv"),
  row.names = FALSE
)

# Calculate weighted cluster purity----

lidar_cluster_size <- rowSums(lidar_annotation_table)
lidar_cluster_purity <- apply(lidar_annotation_prop, 1, max)

lidar_weighted_purity <- sum(
  lidar_cluster_purity * lidar_cluster_size
) / sum(lidar_cluster_size)

exp_cluster_size <- rowSums(exp_annotation_table)
exp_cluster_purity <- apply(exp_annotation_prop, 1, max)

exp_weighted_purity <- sum(
  exp_cluster_purity * exp_cluster_size
) / sum(exp_cluster_size)

# Calculate NMI----

calculate_nmi <- function(cluster, annotation) {
  tab <- table(cluster, annotation)
  pxy <- tab / sum(tab)
  px <- rowSums(pxy)
  py <- colSums(pxy)
  nz <- which(pxy > 0, arr.ind = TRUE)
  
  mi <- sum(
    pxy[nz] * log(
      pxy[nz] / (px[nz[, 1]] * py[nz[, 2]])
    )
  )
  
  hx <- -sum(px[px > 0] * log(px[px > 0]))
  hy <- -sum(py[py > 0] * log(py[py > 0]))
  
  if (!is.finite(hx * hy) || hx <= 0 || hy <= 0) {
    warning("NMI is undefined for zero entropy.")
    return(NA_real_)
  }
  mi / sqrt(hx * hy)
}

lidar_nmi <- calculate_nmi(
  cluster_annotation_df$lidar_cluster,
  cluster_annotation_df$annotation
)

exp_nmi <- calculate_nmi(
  cluster_annotation_df$ligand_exp_cluster,
  cluster_annotation_df$annotation
)

# Prepare clustering comparison----

clustering_comparison <- data.frame(
  method = c("LiDAR", "Ligand expression"),
  n_features = length(sig_ligands),
  n_clusters = c(
    length(unique(cluster_annotation_df$lidar_cluster)),
    length(unique(cluster_annotation_df$ligand_exp_cluster))
  ),
  weighted_purity = c(
    lidar_weighted_purity,
    exp_weighted_purity
  ),
  NMI = c(
    lidar_nmi,
    exp_nmi
  )
)

print(clustering_comparison)

# Plot clustering comparison----

comparison_long <- clustering_comparison %>%
  select(method, weighted_purity, NMI) %>%
  pivot_longer(
    cols = c(weighted_purity, NMI),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = recode(
      metric,
      weighted_purity = "Weighted purity",
      NMI = "NMI"
    )
  )

p_comparison <- ggplot(
  comparison_long,
  aes(x = method, y = value, fill = method)
) +
  geom_col(width = 0.6) +
  facet_wrap(~ metric, nrow = 1) +
  scale_fill_manual(values = c("LiDAR" = "#377EB8", "Ligand expression" = "grey70")) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_Lidar1() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  file.path(figure_dir, "lidar_vs_ligand_expression_clustering.pdf"),
  p_comparison,
  width = 5,
  height = 3.5
)

write.csv(
  comparison_long,
  file.path(figure_dir, "lidar_vs_ligand_expression_clustering_sourcedata.csv"),
  row.names = FALSE
)

# Prepare cluster purity table----

lidar_cluster_summary <- data.frame(
  method = "LiDAR",
  cluster = rownames(lidar_annotation_prop),
  n_spots = rowSums(lidar_annotation_table),
  dominant_annotation = colnames(lidar_annotation_prop)[apply(lidar_annotation_prop, 1, which.max)],
  purity = apply(lidar_annotation_prop, 1, max),
  stringsAsFactors = FALSE
)

exp_cluster_summary <- data.frame(
  method = "Ligand expression",
  cluster = rownames(exp_annotation_prop),
  n_spots = rowSums(exp_annotation_table),
  dominant_annotation = colnames(exp_annotation_prop)[apply(exp_annotation_prop, 1, which.max)],
  purity = apply(exp_annotation_prop, 1, max),
  stringsAsFactors = FALSE
)

cluster_purity_summary <- bind_rows(
  lidar_cluster_summary,
  exp_cluster_summary
)

# Save necessary tables----

write.csv(
  sig_ligand_df,
  file.path(table_dir, "ccc_clustering_ligands.csv"),
  row.names = FALSE
)

write.csv(
  cluster_annotation_df,
  file.path(table_dir, "ccc_cluster_annotation.csv"),
  row.names = FALSE
)

write.csv(
  lidar_heatmap_sourcedata,
  file.path(table_dir, "lidar_cluster_annotation_proportion.csv"),
  row.names = FALSE
)

write.csv(
  exp_heatmap_sourcedata,
  file.path(table_dir, "ligand_expression_cluster_annotation_proportion.csv"),
  row.names = FALSE
)

write.csv(
  clustering_comparison,
  file.path(table_dir, "lidar_vs_ligand_expression_clustering.csv"),
  row.names = FALSE
)

write.csv(
  cluster_purity_summary,
  file.path(table_dir, "cluster_annotation_purity.csv"),
  row.names = FALSE
)

# Export the LiDAR cluster heatmap and spatial labels.
pdf(file.path(figure_dir, "ccc_cluster_annotation_heatmap.pdf"), width = 4, height = 4)
grid::grid.newpage()
grid::grid.draw(p_lidar_heatmap$gtable)
dev.off()
legacy_heatmap <- lidar_heatmap_sourcedata %>% rename(ccc_cluster = lidar_cluster)
write.csv(legacy_heatmap, file.path(figure_dir, "ccc_cluster_annotation_heatmap_sourcedata.csv"), row.names = FALSE)
write.csv(legacy_heatmap, file.path(table_dir, "ccc_cluster_annotation_proportion.csv"), row.names = FALSE)
ggsave(file.path(figure_dir, "spatial_ccc_cluster.pdf"), p_lidar_cluster, width = 4.5, height = 5)
write.csv(plot_data %>% select(cell, x, y, lidar_cluster) %>% rename(ccc_cluster = lidar_cluster),
          file.path(figure_dir, "spatial_ccc_cluster_sourcedata.csv"), row.names = FALSE)

# Save intermediate results----

ccc_clustering_result <- list(
  selected_ligands = sig_ligand_df,
  shared_dims = shared_dims,
  resolution = ccc_resolution,
  cluster_annotation = cluster_annotation_df,
  lidar_annotation_prop = lidar_annotation_mat,
  ligand_exp_annotation_prop = exp_annotation_mat,
  clustering_comparison = clustering_comparison,
  cluster_purity = cluster_purity_summary,
  spatial_plot_data = plot_data,
  expression_resolution = expression_resolution
)

saveRDS(
  ccc_clustering_result,
  file.path(ccc_intermediate_dir, "ccc_clustering_result.rds")
)

# Session information----

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "06_exp_clustering_sessionInfo.txt")
)
