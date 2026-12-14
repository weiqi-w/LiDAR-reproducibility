source("00_Functions.R")
# Visualize precomputed Bmp10 sender, exposure, receiver and pairwise communication scores.

library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(plotly)
library(ggrastr)

# Output directory----

figure_dir <- file.path(main_figure_dir, "SenderReceiver")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

benchmark_data <- readRDS(file.path(benchmark_intermediate_dir, "benchmark_data.rds"))

seu_anno <- benchmark_data$seu
lidardata <- benchmark_data$lidardata

# Check ligand----

ligand_i <- pairwise_ligand

# Calculate Bmp10 only if not already available in the fitted object.
comm_mat <- lidardata@Lidarscore@pairwise_score[[ligand_i]]
if (is.null(comm_mat)) {
 lidardata <- ComputeScores(lidardata,mode="pairwise",ligand_list=ligand_i,pval=0.001,coupling=0,imp=TRUE)
 comm_mat <- lidardata@Lidarscore@pairwise_score[[ligand_i]]
}
stopifnot(!is.null(comm_mat))
if (!ligand_i %in% rownames(lidardata@Lidarscore@sender_score)) {
  stop(ligand_i, " is missing from sender score.")
}

if (!ligand_i %in% rownames(lidardata@Lidarscore@receiver_score)) {
  stop(ligand_i, " is missing from receiver score.")
}

# Get ligand diffusion----

ligand_diffusion <- GetExposure(
  lidardata,
  ligand_list = ligand_i
)

# Prepare cell positions----

cell_position <- GetCoords(lidardata)

required_position_cols <- c("cell", "x", "y")
missing_cols <- setdiff(required_position_cols, colnames(cell_position))

if (length(missing_cols) > 0) {
  stop("Cell position table is missing columns: ", paste(missing_cols, collapse = ", "))
}

cell_position$y <- -cell_position$y

# Match scores by cell----

sender_score <- lidardata@Lidarscore@sender_score[ligand_i, ]
receiver_score <- lidardata@Lidarscore@receiver_score[ligand_i, ]

if (is.null(names(sender_score))) {
  names(sender_score) <- colnames(lidardata@Lidarscore@sender_score)
}

if (is.null(names(receiver_score))) {
  names(receiver_score) <- colnames(lidardata@Lidarscore@receiver_score)
}

if (is.null(rownames(ligand_diffusion))) stop("Missing cell IDs in ligand diffusion.")
diffusion_score <- ligand_diffusion[, 1]
names(diffusion_score) <- rownames(ligand_diffusion)
for (ids in list(cell_position$cell, names(sender_score), names(receiver_score), names(diffusion_score))) {
  stopifnot(!is.null(ids), !anyNA(ids), !anyDuplicated(ids), setequal(ids, cell_position$cell))
}

cell_position$sender_score <- sender_score[match(cell_position$cell, names(sender_score))]
cell_position$receiver_score <- receiver_score[match(cell_position$cell, names(receiver_score))]
cell_position$diffusion <- diffusion_score[match(cell_position$cell, names(diffusion_score))]

if (anyNA(cell_position$sender_score)) {
  stop("Failed to match sender score to cell positions.")
}

if (anyNA(cell_position$receiver_score)) {
  stop("Failed to match receiver score to cell positions.")
}

if (anyNA(cell_position$diffusion)) {
  stop("Failed to match diffusion score to cell positions.")
}

# Prepare top pairwise edges----

top_edges <- prepare_pairwise_edges(
  comm_mat = comm_mat,
  cell_position = cell_position,
  top_n = pairwise_top_n
)

if (nrow(top_edges) == 0) {
  stop("No pairwise communication edges were identified.")
}

# Save pairwise intermediate data----

pairwise_result <- list(
  ligand = ligand_i,
  pairwise_score = comm_mat,
  cell_position = cell_position,
  top_edges = top_edges
)

saveRDS(
  pairwise_result,
  file.path(pairwise_intermediate_dir, paste0(ligand_i, "_pairwise_result.rds"))
)


source("export_plotdata.R")
export_bmp10(pairwise_result)
