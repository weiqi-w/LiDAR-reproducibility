source("00_Functions.R")
# Read and align precomputed spatial, LiDAR and benchmark results.

library(Seurat)
library(dplyr)
library(tibble)

# Load spatial data----
seu_anno <- readRDS(seu_file)
lidardata <- readRDS(lidar_file)

# Load benchmark scores----

stlearn_score <- read.csv(stlearn_score_file, row.names = 1, check.names = FALSE)
spatialdm_score <- read.csv(spatialdm_score_file, row.names = 1, check.names = FALSE) %>% t() %>% as.data.frame()
commot_score <- read.csv(commot_score_file, check.names = FALSE)
receptor_score <- read.csv(receptor_score_file, check.names = FALSE)

# Load Moran results----

moran_lidar <- read.csv(lidar_moran_file, check.names = FALSE)
moran_commot <- read.csv(commot_moran_file, check.names = FALSE)
moran_spatialdm <- read.csv(spatialdm_moran_file, check.names = FALSE)
moran_stlearn <- read.csv(stlearn_moran_file, check.names = FALSE)
moran_receptor <- read.csv(receptor_moran_file, check.names = FALSE)

# Standardize ligand names----

moran_spatialdm <- moran_spatialdm %>%
  mutate(ligand = tools::toTitleCase(tolower(sub("_.*", "", as.character(ligand)))))

moran_stlearn <- moran_stlearn %>%
  mutate(ligand = tools::toTitleCase(tolower(sub("_.*", "", as.character(ligand)))))

# Check required Moran columns----

required_moran_cols <- c("ligand", "Moran_I", "p_value")

moran_list <- list(
  LiDAR = moran_lidar,
  COMMOT = moran_commot,
  SpatialDM = moran_spatialdm,
  stLearn = moran_stlearn,
  Receptor = moran_receptor
)

for (method_name in names(moran_list)) {
  missing_cols <- setdiff(required_moran_cols, colnames(moran_list[[method_name]]))
  if (length(missing_cols) > 0) {
    stop(method_name, " Moran table is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  if (anyDuplicated(moran_list[[method_name]]$ligand)) {
    warning(method_name, ": duplicated ligand names in Moran table; retaining all ligand-pair entries.")
  }
}

# Identify common ligands----

common_ligands <- Reduce(intersect, lapply(moran_list, function(x) unique(as.character(x$ligand))))

message("Common ligands across five methods: ", length(common_ligands))
if (length(common_ligands) == 0L) stop("No common ligands across methods.")

# Prepare standardized Moran table----

moran_all_methods <- bind_rows(
  moran_lidar %>%
    filter(ligand %in% common_ligands) %>%
    select(ligand, Moran_I, p_value) %>%
    mutate(method = "LiDAR"),
  
  moran_commot %>%
    filter(ligand %in% common_ligands) %>%
    select(ligand, Moran_I, p_value) %>%
    mutate(method = "COMMOT"),
  
  moran_spatialdm %>%
    filter(ligand %in% common_ligands) %>%
    select(ligand, Moran_I, p_value) %>%
    mutate(method = "SpatialDM"),
  
  moran_stlearn %>%
    filter(ligand %in% common_ligands) %>%
    select(ligand, Moran_I, p_value) %>%
    mutate(method = "stLearn"),
  
  moran_receptor %>%
    filter(ligand %in% common_ligands) %>%
    select(ligand, Moran_I, p_value) %>%
    mutate(method = "Receptor")
) %>%
  filter(!is.na(Moran_I)) %>%
  mutate(method = factor(method, levels = benchmark_methods))

# Prepare spatial coordinates----

coords <- Seurat::GetTissueCoordinates(seu_anno)

coords <- data.frame(
  cell = rownames(coords),
  x = coords[, 1],
  y = coords[, 2],
  stringsAsFactors = FALSE
)

# Check Seurat and LiDAR spots----

lidar_score_mat <- lidardata@Lidarscore@aggregated_score

if (is.null(rownames(lidar_score_mat))) {
  stop("LiDAR aggregated score has no row names.")
}

seurat_cells <- Cells(seu_anno)
lidar_cells <- rownames(lidar_score_mat)
common_cells <- intersect(seurat_cells, lidar_cells)

message("Seurat spots: ", length(seurat_cells))
message("LiDAR spots: ", length(lidar_cells))
message("Matched spots: ", length(common_cells))

if (length(common_cells) == 0) {
  stop("No matched spots between Seurat and LiDAR.")
}

if (length(common_cells) < length(seurat_cells)) {
  warning(length(seurat_cells) - length(common_cells), " Seurat spots are missing from LiDAR.")
}

if (length(common_cells) < length(lidar_cells)) {
  warning(length(lidar_cells) - length(common_cells), " LiDAR spots are missing from Seurat.")
}

# Check benchmark score lengths----

expected_n <- nrow(coords)

score_length_check <- data.frame(
  method = c("stLearn", "SpatialDM", "COMMOT", "Receptor", "LiDAR"),
  n_rows = c(nrow(stlearn_score), nrow(spatialdm_score), nrow(commot_score), nrow(receptor_score), nrow(lidar_score_mat))
) %>%
  mutate(expected_n = expected_n, matched = n_rows == expected_n)

print(score_length_check)

# Align precomputed score tables using spot IDs.
stlearn_score <- align_benchmark_scores(stlearn_score, coords$cell, "stLearn")
spatialdm_score <- align_benchmark_scores(spatialdm_score, coords$cell, "SpatialDM")
commot_score <- align_benchmark_scores(commot_score, coords$cell, "COMMOT")
receptor_score <- align_benchmark_scores(receptor_score, coords$cell, "Receptor")
stopifnot(!anyDuplicated(rownames(lidar_score_mat)), setequal(rownames(lidar_score_mat), coords$cell))
lidar_score_mat <- lidar_score_mat[coords$cell, , drop = FALSE]

# Prepare annotation table----

annotation_df <- data.frame(
  cell = Cells(seu_anno),
  annotation = seu_anno$annotation,
  stringsAsFactors = FALSE
) %>%
  left_join(coords, by = "cell")

if (anyNA(annotation_df$x) || anyNA(annotation_df$y)) {
  stop("Failed to match spatial coordinates to annotation.")
}

# Prepare benchmark object----

benchmark_scores <- list(
  LiDAR = lidar_score_mat,
  COMMOT = commot_score,
  SpatialDM = spatialdm_score,
  stLearn = stlearn_score,
  Receptor = receptor_score
)

benchmark_data <- list(
  seu = seu_anno,
  lidardata = lidardata,
  scores = benchmark_scores,
  moran = moran_list,
  moran_all_methods = moran_all_methods,
  common_ligands = common_ligands,
  coordinates = coords,
  annotation = annotation_df,
  score_length_check = score_length_check
)

# Save intermediate data----

saveRDS(benchmark_data, file.path(benchmark_intermediate_dir, "benchmark_data.rds"))
saveRDS(moran_all_methods, file.path(benchmark_intermediate_dir, "moran_all_methods.rds"))
saveRDS(common_ligands, file.path(benchmark_intermediate_dir, "common_ligands.rds"))

# Save necessary tables----

write.csv(
  score_length_check,
  file.path(table_dir, "benchmark_score_length_check.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(ligand = common_ligands),
  file.path(table_dir, "benchmark_common_ligands.csv"),
  row.names = FALSE
)

# Session information----

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "01_prepare_benchmark_data_sessionInfo.txt")
)
