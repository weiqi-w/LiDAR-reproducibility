# Compare LiDAR score and ligand-expression clustering using precomputed inputs.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(pheatmap)
library(ggrastr)

# Output directory----

figure_dir <- file.path(main_figure_dir, "ccc_clustering")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

benchmark_data <- readRDS(file.path(benchmark_intermediate_dir, "benchmark_data.rds"))

seu_anno <- benchmark_data$seu
lidardata <- benchmark_data$lidardata

# Select ligands for clustering----

ligand_diff <- lidardata@Diffusion@ligand_diff

required_cols <- c("Ligand", "r", "p.value")
missing_cols <- setdiff(required_cols, colnames(ligand_diff))

if (length(missing_cols) > 0) {
  stop("Ligand diffusion table is missing columns: ", paste(missing_cols, collapse = ", "))
}

sig_ligand_df <- ligand_diff %>%
  filter(!is.na(r), !is.na(p.value), p.value < lidar_diffusion_p_cutoff, r > lidar_diffusion_r_cutoff) %>%
  slice_max(order_by = r, n = lidar_cluster_top_n, with_ties = FALSE) %>%
  select(Ligand, r, p.value)

sig_ligands <- sig_ligand_df$Ligand

message("Initial ligands selected for clustering: ", length(sig_ligands))

if (length(sig_ligands) == 0) {
  stop("No ligands available for clustering.")
}

# Prepare LiDAR and SCT matrices----

lidar_score <- lidardata@Lidarscore@aggregated_score

if (!"SCT" %in% Assays(seu_anno)) {
  stop("SCT assay is missing from the Seurat object.")
}

sct_data <- GetAssayData(seu_anno, assay = "SCT", layer = "data")

missing_lidar <- setdiff(sig_ligands, colnames(lidar_score))
missing_sct <- setdiff(sig_ligands, rownames(sct_data))

if (length(missing_lidar) > 0) {
  warning("Ligands missing from LiDAR score: ", paste(missing_lidar, collapse = ", "))
}

if (length(missing_sct) > 0) {
  warning("Ligands missing from SCT assay: ", paste(missing_sct, collapse = ", "))
}

sig_ligands <- Reduce(intersect, list(sig_ligands, colnames(lidar_score), rownames(sct_data)))
sig_ligand_df <- sig_ligand_df %>% filter(Ligand %in% sig_ligands)

message("Common ligands used for LiDAR-expression comparison: ", length(sig_ligands))

if (length(sig_ligands) < 3) {
  stop("Too few common ligands for clustering.")
}

# Match cells----

common_cells <- Reduce(intersect, list(Cells(seu_anno), rownames(lidar_score), colnames(sct_data)))

if (length(common_cells) == 0) {
  stop("No matched cells between Seurat and LiDAR score.")
}

if (length(common_cells) != ncol(seu_anno)) {
  warning("Using ", length(common_cells), " matched cells for clustering.")
  seu_anno <- subset(seu_anno, cells = common_cells)
}

# Build matched matrices----

lidar_mat <- t(lidar_score[Cells(seu_anno), sig_ligands, drop = FALSE])
ligand_exp_mat <- sct_data[sig_ligands, Cells(seu_anno), drop = FALSE]

if (!identical(rownames(lidar_mat), rownames(ligand_exp_mat))) {
  stop("LiDAR and SCT ligand orders do not match.")
}

if (!identical(colnames(lidar_mat), colnames(ligand_exp_mat))) {
  stop("LiDAR and SCT cell orders do not match.")
}

# Check zero-variance and non-finite features before PCA.
# Seurat omits zero-variance features during PCA.
check_pca_inputs <- function(mat, method) {
  if (any(!is.finite(mat))) stop(method, ": non-finite matrix entries.")
  if (ncol(mat) < 3L) stop(method, ": too few spots for PCA.")
  variances <- apply(mat, 1, var)
  n_variable <- sum(is.finite(variances) & variances > 0)
  if (n_variable < 3L) stop(method, ": too few variable ligands for PCA.")
  if (n_variable < nrow(mat)) warning(method, ": zero-variance features will be omitted by PCA.")
  min(max(ccc_pca_dims), n_variable - 1L, ncol(mat) - 1L)
}
lidar_npcs <- check_pca_inputs(lidar_mat, "LiDAR")
exp_npcs <- check_pca_inputs(ligand_exp_mat, "Ligand expression")

# Add LiDAR assay----

DefaultAssay(seu_anno) <- "SCT"
lidar_assay <- CreateAssayObject(data = lidar_mat)

if ("Lidar" %in% Assays(seu_anno)) {
  seu_anno[["Lidar"]] <- NULL
}

seu_anno[["Lidar"]] <- lidar_assay

# Add ligand-expression assay----

ligand_exp_assay <- CreateAssayObject(data = ligand_exp_mat)

if ("LigandExp" %in% Assays(seu_anno)) {
  seu_anno[["LigandExp"]] <- NULL
}

seu_anno[["LigandExp"]] <- ligand_exp_assay

# Run LiDAR PCA----

DefaultAssay(seu_anno) <- "Lidar"

seu_anno <- ScaleData(seu_anno, features = sig_ligands, verbose = FALSE)

set.seed(random_seed)

seu_anno <- RunPCA(
  seu_anno,
  features = sig_ligands,
  npcs = lidar_npcs,
  reduction.name = "pca_lidar",
  verbose = FALSE
)

# Run ligand-expression PCA----

DefaultAssay(seu_anno) <- "LigandExp"

seu_anno <- ScaleData(seu_anno, features = sig_ligands, verbose = FALSE)

set.seed(random_seed)

seu_anno <- RunPCA(
  seu_anno,
  features = sig_ligands,
  npcs = exp_npcs,
  reduction.name = "pca_ligand_exp",
  verbose = FALSE
)

# Define shared PCA dimensions----

max_lidar_dim <- ncol(Embeddings(seu_anno, "pca_lidar"))
max_exp_dim <- ncol(Embeddings(seu_anno, "pca_ligand_exp"))

use_dims_lidar <- ccc_pca_dims[ccc_pca_dims <= max_lidar_dim]
use_dims_exp <- ccc_pca_dims[ccc_pca_dims <= max_exp_dim]
shared_dims <- intersect(use_dims_lidar, use_dims_exp)

if (length(shared_dims) == 0) {
  stop("No shared PCA dimensions available for clustering.")
}

message("Shared PCA dimensions: ", paste(shared_dims, collapse = ", "))

# Run LiDAR clustering----

DefaultAssay(seu_anno) <- "Lidar"

set.seed(random_seed)

seu_anno <- RunUMAP(
  seu_anno,
  reduction = "pca_lidar",
  dims = shared_dims,
  reduction.name = "umap_lidar",
  verbose = FALSE
)

set.seed(random_seed)

seu_anno <- FindNeighbors(
  seu_anno,
  reduction = "pca_lidar",
  dims = shared_dims,
  graph.name = c("lidar_nn", "lidar_snn"),
  verbose = FALSE
)

set.seed(random_seed)

seu_anno <- FindClusters(
  seu_anno,
  graph.name = "lidar_snn",
  resolution = ccc_resolution,
  random.seed = random_seed,
  verbose = FALSE
)

seu_anno$ccc_cluster <- as.character(Idents(seu_anno))

message("LiDAR clusters: ", length(unique(seu_anno$ccc_cluster)))
print(table(seu_anno$ccc_cluster))

# Run ligand-expression clustering----

DefaultAssay(seu_anno) <- "LigandExp"

set.seed(random_seed)

seu_anno <- RunUMAP(
  seu_anno,
  reduction = "pca_ligand_exp",
  dims = shared_dims,
  reduction.name = "umap_ligand_exp",
  verbose = FALSE
)

set.seed(random_seed)

seu_anno <- FindNeighbors(
  seu_anno,
  reduction = "pca_ligand_exp",
  dims = shared_dims,
  graph.name = c("ligand_exp_nn", "ligand_exp_snn"),
  verbose = FALSE
)

set.seed(random_seed)

seu_anno <- FindClusters(
  seu_anno,
  graph.name = "ligand_exp_snn",
  resolution = expression_resolution,
  random.seed = random_seed,
  verbose = FALSE
)

seu_anno$ligand_exp_cluster <- as.character(Idents(seu_anno))

message("Ligand-expression clusters: ", length(unique(seu_anno$ligand_exp_cluster)))
print(table(seu_anno$ligand_exp_cluster))

# Reset default assay and identity----

DefaultAssay(seu_anno) <- "Lidar"
Idents(seu_anno) <- factor(seu_anno$ccc_cluster)

# Save clustered Seurat object----

saveRDS(
  seu_anno,
  file.path(ccc_intermediate_dir, "seu_ccc_clustered.rds")
)

# Store the ligand selection and clustering parameters.
saveRDS(list(selected_ligands = sig_ligand_df, shared_dims = shared_dims,
             resolution = ccc_resolution, expression_resolution = expression_resolution,
             random_seed = random_seed),
        file.path(ccc_intermediate_dir, "ccc_clustering_parameters.rds"))
write.csv(data.frame(cell = Cells(seu_anno), lidar_cluster = seu_anno$ccc_cluster,
                     ligand_exp_cluster = seu_anno$ligand_exp_cluster),
          file.path(ccc_intermediate_dir, "ccc_cluster_assignments.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(log_dir, "05_ccc_clustering_sessionInfo.txt"))
