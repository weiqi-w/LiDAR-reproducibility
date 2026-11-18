# Identify anatomy-associated ligands using precomputed local Moran statistics and LiDAR scores.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)

# Output directory----

figure_dir <- file.path(main_figure_dir, "ccc_annotation")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

benchmark_data <- readRDS(file.path(benchmark_intermediate_dir, "benchmark_data.rds"))

seu_anno <- benchmark_data$seu
lidardata <- benchmark_data$lidardata
moran_lidar <- benchmark_data$moran$LiDAR

local_moran <- read.csv(lidar_local_moran_file, check.names = FALSE)

# Select significant spatial ligands----

sig_ligands <- moran_lidar %>%
  filter(!is.na(Moran_I), !is.na(p_value), Moran_I > moran_i_cutoff, p_value < moran_p_cutoff) %>%
  pull(ligand) %>%
  unique()

message("Significant spatial ligands: ", length(sig_ligands))

if (length(sig_ligands) == 0) {
  stop("No significant spatial ligands found.")
}

# Check local Moran columns----

required_cols <- c("cell", "ligand", "local_I")
missing_cols <- setdiff(required_cols, colnames(local_moran))

if (length(missing_cols) > 0) {
  stop("Local Moran table is missing columns: ", paste(missing_cols, collapse = ", "))
}

# Filter local Moran results----

local_sig <- local_moran %>%
  filter(ligand %in% sig_ligands)

# Match annotation by cell----

annotation_df <- data.frame(
  cell = Cells(seu_anno),
  annotation = seu_anno$annotation,
  stringsAsFactors = FALSE
)

local_sig <- local_sig %>%
  left_join(annotation_df, by = "cell")

if (anyNA(local_sig$annotation)) {
  warning(sum(is.na(local_sig$annotation)), " local Moran rows could not be matched to annotation.")
}

local_sig <- local_sig %>%
  filter(!is.na(annotation))

# Calculate annotation-specific local Moran----

ligand_annotation_summary <- local_sig %>%
  group_by(ligand, annotation) %>%
  summarise(
    mean_localI = mean(local_I, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

# Select top ligands for each annotation----

ligand_annotation_top <- ligand_annotation_summary %>%
  group_by(annotation) %>%
  slice_max(order_by = mean_localI, n = 5, with_ties = FALSE) %>%
  ungroup()

selected_ligands <- unique(ligand_annotation_top$ligand)

message("Selected annotation-associated ligands: ", length(selected_ligands))

# Prepare LiDAR score matrix----

lidar_score <- as.data.frame(lidardata@Lidarscore@aggregated_score)

if (!all(selected_ligands %in% colnames(lidar_score))) {
  missing_ligands <- setdiff(selected_ligands, colnames(lidar_score))
  warning("Ligands missing from LiDAR score: ", paste(missing_ligands, collapse = ", "))
  selected_ligands <- intersect(selected_ligands, colnames(lidar_score))
}

if (length(selected_ligands) == 0) {
  stop("No selected ligands are present in LiDAR aggregated score.")
}

# Match LiDAR scores and annotation----

lidar_score <- lidar_score[, selected_ligands, drop = FALSE] %>%
  rownames_to_column("cell") %>%
  left_join(annotation_df, by = "cell")

if (anyNA(lidar_score$annotation)) {
  warning(sum(is.na(lidar_score$annotation)), " LiDAR spots could not be matched to annotation.")
}

lidar_score <- lidar_score %>%
  filter(!is.na(annotation))

# Calculate annotation-level LiDAR score----

annotation_lidar_score <- lidar_score %>%
  group_by(annotation) %>%
  summarise(across(all_of(selected_ligands), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

heatmap_mat <- annotation_lidar_score %>%
  column_to_rownames("annotation") %>%
  as.matrix()

# Order ligands by annotation association----

ligand_order <- ligand_annotation_top %>%
  arrange(annotation, desc(mean_localI)) %>%
  pull(ligand) %>%
  unique()

ligand_order <- ligand_order[ligand_order %in% colnames(heatmap_mat)]
heatmap_mat <- heatmap_mat[, ligand_order, drop = FALSE]

# Check column scaling without silently removing ligands.
if (any(!is.finite(heatmap_mat))) stop("Non-finite annotation-level scores.")
if (nrow(heatmap_mat) < 2L || any(apply(heatmap_mat, 2, sd) == 0)) stop("Zero-variance ligand scores cannot be column-scaled.")

# Plot annotation LiDAR heatmap----

p_heatmap <- pheatmap(
  heatmap_mat,
  color = heatmap_rb,
  scale = "column",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = "grey80",
  silent = TRUE
)

pdf(file.path(figure_dir, "annotation_lidar_heatmap.pdf"), width = 13, height = 3.5)
grid::grid.newpage()
grid::grid.draw(p_heatmap$gtable)
dev.off()

# Save figure source data----

heatmap_sourcedata <- heatmap_mat %>%
  as.data.frame() %>%
  rownames_to_column("annotation")

write.csv(
  heatmap_sourcedata,
  file.path(figure_dir, "annotation_lidar_heatmap_sourcedata.csv"),
  row.names = FALSE
)

# Save necessary tables----

write.csv(
  ligand_annotation_summary,
  file.path(table_dir, "ligand_annotation_local_moran.csv"),
  row.names = FALSE
)

write.csv(
  ligand_annotation_top,
  file.path(table_dir, "ligand_annotation_top5.csv"),
  row.names = FALSE
)

write.csv(
  annotation_lidar_score,
  file.path(table_dir, "annotation_lidar_score.csv"),
  row.names = FALSE
)

# Save intermediate results----

ccc_annotation_result <- list(
  significant_ligands = sig_ligands,
  ligand_annotation_summary = ligand_annotation_summary,
  ligand_annotation_top = ligand_annotation_top,
  selected_ligands = selected_ligands,
  annotation_lidar_score = annotation_lidar_score,
  heatmap_mat = heatmap_mat
)

saveRDS(
  ccc_annotation_result,
  file.path(ccc_intermediate_dir, "ccc_annotation_result.rds")
)

# Session information----

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "04_ccc_annotation_analysis_sessionInfo.txt")
)
