# Visualize existing UMAP embeddings and spatial cell-type annotations in human tonsil.

library(Seurat)
library(dplyr)
library(qs)
library(ggplot2)

preprocess_dir <- "1_Preprocess"
output_dir <- file.path(preprocess_dir, "Plot")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read the annotated Seurat object with precomputed UMAP and spatial coordinates.
obj_anno <- qread(file.path(preprocess_dir, "HumanTonsil_anno.qs"))

# Visualization ----

# Extract plotting data ----
# Extract UMAP embedding ----
umap_df <- Embeddings(obj_anno, "umap") %>%
  as.data.frame()

# Add metadata information ----
stopifnot(!anyDuplicated(rownames(umap_df)), setequal(rownames(umap_df), colnames(obj_anno)))
umap_df$cluster <- obj_anno[[]][rownames(umap_df), "cluster"]
umap_df$cell <- rownames(umap_df)

# Rename columns ----

# Extract spatial coordinates ----
coords <- obj_anno@images$spatial@coordinates
stopifnot(!anyDuplicated(rownames(coords)), setequal(rownames(coords), colnames(obj_anno)))
coords <- coords[colnames(obj_anno), , drop = FALSE]
obj_anno$spatial_x <- coords$x
obj_anno$spatial_y <- coords$y
spatial_df <- obj_anno@meta.data %>%
  mutate(
    cell = rownames(.),
    cluster = obj_anno$cluster
  ) %>%
  dplyr::select(cell, spatial_x, spatial_y, cluster)

# Save plotting data ----
# Save UMAP data ----
write.csv(
  umap_df,
  file.path(output_dir,"UMAP_plot_data.csv"),
  row.names = FALSE
)

# Save spatial data ----
write.csv(
  spatial_df,
  file.path(output_dir, "Spatial_plot_data.csv"),
  row.names = FALSE
)

# Plot UMAP with ggplot2 ----
cluster_color = select_distinct_colors(length(unique(umap_df$cluster))) %>%
  order_colors_by_similarity()

p1 <- ggplot(
  umap_df,
  aes(
    x = UMAP1,
    y = UMAP2,
    color = cluster
  )
) +
  geom_point(
    size = 0.8
  ) +
  scale_color_manual(
    values = cluster_color
  ) +
  labs(
    x = "UMAP1",
    y = "UMAP2",
    color = "Cluster"
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 4)
    )
  ) +
  theme_Lidar2(
    border = TRUE,
    ratio = 1,
    legend_position = "right"
  )


# Plot spatial coordinates ----
# Compute spatial range ----
xmin <- min(spatial_df$spatial_x, na.rm = TRUE)
ymin <- min(spatial_df$spatial_y, na.rm = TRUE)

# Plot spatial ----
p2 <- ggplot(
  spatial_df,
  aes(
    x = spatial_x,
    y = spatial_y,
    color = cluster
  )
) +
  geom_point(size = 0.8) +
  scale_color_manual(
    values = cluster_color
  ) +
  labs(
    x = "Spatial X",
    y = "Spatial Y",
    color = "Cluster"
  ) +

# Add scale bar (500 units) ----
  annotate(
    "segment",
    x = xmin + 50,
    xend = xmin + 550,
    y = ymin + 50,
    yend = ymin + 50,
    linewidth = 1.2,
    colour = "black"
  ) +

  guides(
    color = guide_legend(
      override.aes = list(size = 4)
    )
  ) +
  theme_Lidar2(
    border = TRUE,
    ratio = 1,
    legend_position = "right"
  )


# Save plots as PDF ----
# Save UMAP plot ----
ggsave(
  file.path(output_dir,"UMAP_plot.pdf"),
  plot = p1,
  width = 6,
  height = 6
)

# Save spatial plot ----
ggsave(
  file.path(output_dir, "Spatial_plot.pdf"),
  plot = p2,
  width = 6,
  height = 6
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "01_SpatialOverview_sessionInfo.txt"))
