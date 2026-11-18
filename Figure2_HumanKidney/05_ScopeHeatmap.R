# Plot a row-scaled heatmap of effective spatial ranges for ranked injury-associated ligands.

library(ComplexHeatmap)
library(circlize)
library(dplyr)

## Read scope data----
scope_data <- readRDS(
  file.path(
    scope_dir,
    "ligand_scope.rds"
  )
)

scope_wide <- scope_data$wide_table

markers <- readRDS(
  file.path(
    association_dir,
    "scope_markers.rds"
  )
)

## Select ligands----
heatmap_ligands <- markers %>%
  filter(
    group == "Tumor Injury Kidney",
    direction %in% c("up", "down")
  ) %>%
  group_by(direction) %>%
  arrange(
    p_adj,
    desc(mean_diff),
    .by_group = TRUE
  ) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  pull(Ligand) %>%
  unique()

## Build heatmap matrix----
scope_heatmap_df <- scope_wide %>%
  filter(
    Ligand %in% heatmap_ligands
  )

if (nrow(scope_heatmap_df) == 0L) stop("No ranked ligands available for the heatmap.")

scope_heatmap_mat <- scope_heatmap_df %>%
  tibble::column_to_rownames(
    "Ligand"
  ) %>%
  as.matrix()

## Keep sample order----
sample_order <- sample_info$ID

scope_heatmap_mat <- scope_heatmap_mat[
  ,
  sample_order,
  drop = FALSE
]

## Rename samples----
colnames(scope_heatmap_mat) <- sample_info$Label[
  match(
    colnames(scope_heatmap_mat),
    sample_info$ID
  )
]

## Scale each ligand----
scope_heatmap_scaled <- t(
  scale(
    t(scope_heatmap_mat)
  )
)

scope_heatmap_scaled[!is.finite(scope_heatmap_scaled)] <- NA_real_
# Cluster rows using their shared finite values.
row_clustering <- FALSE
if (nrow(scope_heatmap_scaled) > 1L) {
  row_dist <- dist(scope_heatmap_scaled)
  if (all(is.finite(row_dist))) {
    row_clustering <- hclust(row_dist)
  } else {
    warning("Row clustering is unavailable for the incomplete heatmap; retaining ligand order.")
  }
}

## Prepare column annotation----
annotation_df <- sample_info %>%
  filter(
    ID %in% sample_order
  ) %>%
  arrange(
    match(ID, sample_order)
  )

region_colors <- c(
  "cortex" = "#7A9CC6",
  "medulla" = "#D7A86E"
)

ha <- HeatmapAnnotation(
  Disease = annotation_df$Group,
  Region = annotation_df$Region,
  col = list(
    Disease = group_colors,
    Region = region_colors
  ),
  annotation_name_gp = grid::gpar(
    fontsize = 9
  ),
  simple_anno_size = grid::unit(
    3,
    "mm"
  )
)

## Plot heatmap----
col_fun <- colorRamp2(
  c(
    -2,
    0,
    2
  ),
  c(
    "#2166AC",
    "white",
    "#B2182B"
  )
)

p_heatmap <- Heatmap(
  scope_heatmap_scaled,
  name = "Z-score",
  col = col_fun,
  na_col = "grey85",
  top_annotation = ha,
  cluster_rows = row_clustering,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 45,
  row_names_gp = grid::gpar(
    fontsize = 8
  ),
  column_names_gp = grid::gpar(
    fontsize = 8
  ),
  heatmap_legend_param = list(
    title_gp = grid::gpar(
      fontsize = 9
    ),
    labels_gp = grid::gpar(
      fontsize = 8
    )
  )
)

pdf(
  file.path(
    figure_dir,
    "kidney_ligand_scope_heatmap.pdf"
  ),
  width = 7,
  height = 6
)

draw(
  p_heatmap,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()

## Save source data----
heatmap_source <- as.data.frame(
  scope_heatmap_mat
) %>%
  tibble::rownames_to_column(
    "Ligand"
  )

write.csv(
  heatmap_source,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_heatmap_raw.csv"
  ),
  row.names = FALSE
)

heatmap_scaled_source <- as.data.frame(
  scope_heatmap_scaled
) %>%
  tibble::rownames_to_column(
    "Ligand"
  )

write.csv(
  heatmap_scaled_source,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_heatmap_scaled.csv"
  ),
  row.names = FALSE
)

write.csv(
  annotation_df,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_heatmap_annotation.csv"
  ),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "05_ScopeHeatmap_sessionInfo.txt"))
