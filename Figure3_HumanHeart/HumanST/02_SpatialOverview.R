# Visualize precomputed spot annotations and fibroblast proximity to myeloid cells.

library(Seurat)
library(qs)
library(dplyr)
library(ggplot2)

output_dir <- "HumanST/1_Preprocess/Plot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

data <- qread("HumanST/1_Preprocess/anno_ACH0011.qs")
stopifnot(all(c("celltype_noprolif", "avg_crossgroup_dist3") %in% names(data@meta.data)),
          identical(rownames(data@images$slice1@coordinates), colnames(data)))

# Extract coordinates and existing cell-type labels ----
data$spatial_y = data@images$slice1@coordinates$row
data$spatial_x = -data@images$slice1@coordinates$col
spatial_df <- data@meta.data %>%
  mutate(
    cell = rownames(.),
    cluster = data$celltype_noprolif
  ) %>%
  dplyr::select(cell, spatial_x, spatial_y, cluster)

### Save spatial data --
write.csv(
  spatial_df,
  file.path(output_dir, "Spatial_plot.csv"),
  row.names = FALSE
)

# Cell-type colors ----

cluster_color <- c(
  "CM" = "#e2e5e8",
  "Endo" = "#74B8A8",
  "Fib" = "#B75D55",
  "Lymphoid" = "#D17C9A",
  "Mast" = "#8F7DB8",
  "Myeloid" = "#7EA8C5",
  "PC" = "#f4d2e3",
  "vSMCs" = "#C9A66B"
)

# Plot spatial ----
p1 <- ggplot(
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

  guides(
    color = guide_legend(
      override.aes = list(size = 4)
    )
  ) +
  theme_Lidar2(
    border = FALSE,
    ratio = 2,
    legend_position = "right"
  )


## Save plots as PDF ---

### Save spatial plot --
ggsave(
  file.path(output_dir, "Spatial_plot.pdf"),
  plot = p1,
  width = 6,
  height = 6
)

# Plot spatial distance map ----
plotdata <- data.frame(
  spatial_y = data@images$slice1@coordinates$row,
  spatial_x = -data@images$slice1@coordinates$col,
  distance = data$avg_crossgroup_dist3
)
write.csv(
  plotdata,
  file.path(output_dir, "Distance F2M.csv"),
  row.names = FALSE
)

p2 = ggplot(plotdata, aes(spatial_x, spatial_y, color = distance)) +
  geom_point(size = 0.8, alpha = 0.6)+

  scale_color_viridis_c(option = "G", direction = 1, begin = 0.4, end = 1) +
  theme_Lidar2(
    border = FALSE,
    ratio = 2,
    legend_position = "right"
  )
ggsave(
  file.path(output_dir, "Distance F2M.pdf"),
  plot = p2,
  width = 6,
  height = 6
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanST_02_SpatialOverview_sessionInfo.txt"))
