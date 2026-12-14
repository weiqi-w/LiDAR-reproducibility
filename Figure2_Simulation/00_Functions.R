# Load dependencies and define shared simulation helpers.
# Run from Figure2_Simulation/; execute this file before the numbered analysis scripts.

library(LiDAR)
library(Seurat)
library(MASS)
library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)
library(FNN)
library(qs)

# Set the input path or define the LIDAR_BREAST_RDS environment variable.
breast_rds <- Sys.getenv("LIDAR_BREAST_RDS", 
                         "data/Visium_HumanBreastCancer_BlockA_Section2.rds")

# Output directories.
dir.create("Plot", showWarnings = FALSE, recursive = TRUE)
dir.create("Plotdata", showWarnings = FALSE, recursive = TRUE)

# Spatial label smoothing.
smooth_clusters <- function(x, y, cluster, k = 20, threshold = 0.7) {
  pos <- cbind(x, y)

  # Find the k nearest neighbors.
  knn_res <- FNN::get.knn(pos, k = k)

  new_cluster <- cluster

  for (i in 1:length(cluster)) {
    neighbor_idx <- knn_res$nn.index[i, ]
    neighbor_labels <- cluster[neighbor_idx]

    # Count neighboring labels.
    tab <- table(neighbor_labels)
    top_label <- names(tab)[which.max(tab)]
    top_prop <- max(tab) / k

    # Replace the label if the majority reaches the threshold.
    if (top_prop >= threshold) {
      new_cluster[i] <- top_label
    }
  }

  return(new_cluster)
}

# Plot a sender/receiver assignment.
plot_one_setting <- function(cell_pos_label, title = NULL) {
  ggplot(cell_pos_label, aes(x, y, color = Label)) +
    geom_point(size = 0.6, alpha = 1) +
    scale_color_manual(
      values = c(
        "Sender" = "#D0362C",
        "Receiver" = "#397BB0",
        "Non-interacting" = "#F5C17D"
      )
    ) +
    theme_LiDAR(show_border = FALSE, text_size = 14) +
    ggtitle(title)
}

# Simulate log-transformed ligand and receptor expression.
simulate_expr <- function(nvalue,
                          meanlog = -2.0,
                          sdlog = 0.5) {
  latent <- rlnorm(nvalue,
                   meanlog = meanlog,
                   sdlog = sdlog)

  expr <- log1p(latent)
}

# Initialize the simulated LiDAR object.
new_sim_lidardata <- function(expr, cell_pos_label, ligandname, receptorname) {
  # Identify the installed S4 class slots.
  db_slots <- methods::slotNames(methods::getClass("DB"))
  data_slots <- methods::slotNames(methods::getClass("LidarData"))
  ligand_slot <- if ("n_ligand" %in% db_slots) "n_ligand" else "nligand"
  receptor_slot <- if ("n_receptor" %in% db_slots) "n_receptor" else "nreceptor"
  gene_slot <- if ("n_gene" %in% data_slots) "n_gene" else "ngene"
  empty_mat <- matrix(numeric(0), nrow = 0, ncol = 0)
  empty_spmat <- Matrix::sparseMatrix(i = integer(0), j = integer(0), dims = c(0, 0))

  db_args <- list(Class = "DB", ltm = empty_mat, lr_list = data.frame(),
                  ligandname = character(0), receptorname = character(0))
  db_args[[ligand_slot]] <- integer(0)
  db_args[[receptor_slot]] <- integer(0)
  db <- do.call(methods::new, db_args)

  args <- list(Class = "LidarData",

                   Data = new("Data",
                              data = empty_mat,
                              ligand_exp = empty_mat,
                              receptor_exp = empty_mat),

                   ImputationData = new("ImputationData",
                                        data = empty_mat,
                                        ligand_exp = empty_mat,
                                        receptor_exp = empty_mat),

                   Image = new("Image",
                               pos = data.frame(),
                               dist = empty_mat,
                               dist_bin_all = empty_spmat),

                   Coembedding = new("Coembedding",
                                     cell_embedding = empty_mat,
                                     gene_embedding = empty_mat,
                                     nets = list(),
                                     n_list = numeric(0)),

                   Diffusion = new("Diffusion",
                                   ligand_act = empty_mat,
                                   ligand_dist = array(0, dim = c(0,0,0)),
                                   ligand_diff = data.frame(),
                                   ligand_conc = empty_mat,
                                   dist_threshold = numeric(0),
                                   bin = numeric(0),
                                   failed_ligand = character(0)),

                   Lidarscore = new("Lidarscore",
                                    aggregated_score = empty_mat,
                                    pairwise_score = list(),
                                    sender_score = empty_mat,
                                    receiver_score = empty_mat),

                   DB = db,

                   cellname = character(0),
                   genename = character(0),
                   ncell = numeric(0)
  )
  args[[gene_slot]] <- numeric(0)
  lidardata <- do.call(methods::new, args)
  stopifnot(identical(rownames(expr), as.character(cell_pos_label$cell)),
            !anyDuplicated(cell_pos_label$cell))
  lidardata@Data@data <- t(expr)
  lidardata@Data@ligand_exp <- t(expr[, ligandname, drop = FALSE])
  lidardata@Data@receptor_exp <- t(expr[, receptorname, drop = FALSE])
  lidardata@ImputationData@ligand_exp <- lidardata@Data@ligand_exp
  lidardata@ImputationData@receptor_exp <- lidardata@Data@receptor_exp
  lidardata@Image@pos <- as.data.frame(cell_pos_label[, c("x", "y")])
  rownames(lidardata@Image@pos) <- rownames(expr)
  lidardata@cellname <- rownames(expr)
  lidardata@genename <- colnames(expr)
  lidardata@ncell <- nrow(expr)
  methods::slot(lidardata, gene_slot) <- ncol(expr)
  lidardata@DB@lr_list <- data.frame(from = ligandname, to = receptorname)
  lidardata@DB@ligandname <- ligandname
  lidardata@DB@receptorname <- receptorname
  methods::slot(lidardata@DB, ligand_slot) <- as.integer(length(ligandname))
  methods::slot(lidardata@DB, receptor_slot) <- as.integer(length(receptorname))
  return(lidardata)
}

# Simulate spatial positions from cluster-specific marginal kernel densities.
simulate_spatial_positions <- function(breast_rds, ncell = 8000L, seed = 123L) {
  set.seed(seed)
  breast <- readRDS(breast_rds)
  breast <- FindClusters(breast, resolution = 1.5, random.seed = seed)
  coords <- breast@images$slice1@coordinates
  ids <- rownames(coords)
  stopifnot(!is.null(ids), !anyNA(ids), !anyDuplicated(ids),
            all(ids %in% colnames(breast)))
  labels <- breast[[]][ids, "SCT_snn_res.1.5"]
  breast_label <- data.frame(cluster = as.character(labels), x = coords$row, y = coords$col)
  stopifnot(!anyNA(breast_label), all(is.finite(breast_label$x)), all(is.finite(breast_label$y)))
  clusters <- unique(breast_label$cluster)
  stopifnot(setequal(clusters, as.character(0:25)))

  set.seed(seed)
  positions <- lapply(clusters, function(cl) {
    sub <- breast_label[breast_label$cluster == cl, c("x", "y")]
    kde <- MASS::kde2d(sub$x, sub$y, n = 100)
    nk <- round(ncell * 1.01 * nrow(sub) / nrow(breast_label))
    data.frame(x = sample(kde$x, nk, replace = TRUE, prob = rowSums(kde$z)),
               y = sample(kde$y, nk, replace = TRUE, prob = colSums(kde$z)),
               sim_clusters = rep(cl, nk))
  })
  positions <- do.call(rbind, positions)
  stopifnot(nrow(positions) >= ncell)
  positions <- positions[seq_len(ncell), , drop = FALSE]
  rescale <- function(x) {
    stopifnot(diff(range(x)) > 0)
    (x - min(x)) / diff(range(x)) * 100
  }
  positions$x <- rescale(positions$x)
  positions$y <- rescale(positions$y)
  positions$cell <- paste0("cell", seq_len(ncell))
  rownames(positions) <- positions$cell
  positions
}

# Align spatial records by ID and verify their coordinates.
align_sim_positions <- function(reference, other) {
  stopifnot(!anyNA(reference$cell), !anyNA(other$cell),
            !anyDuplicated(reference$cell), !anyDuplicated(other$cell),
            setequal(reference$cell, other$cell))
  other <- other[match(reference$cell, other$cell), , drop = FALSE]
  stopifnot(identical(as.character(reference$cell), as.character(other$cell)),
            isTRUE(all.equal(reference$x, other$x)),
            isTRUE(all.equal(reference$y, other$y)),
            identical(as.character(reference$sim_clusters), as.character(other$sim_clusters)))
  rownames(other) <- other$cell
  other
}

# Retrieve fitted values by ligand ID, retaining failed fits as missing values.
fit_values <- function(diffusion, ids, field) {
  tab <- diffusion@ligand_diff
  if (field=="r" && !"r" %in% names(tab)) field <- "coupling"
  if (!nrow(tab)) return(setNames(rep(NA_real_, length(ids)), ids))
  stopifnot(all(c("Ligand", field) %in% names(tab)), !anyNA(tab$Ligand),
            !anyDuplicated(tab$Ligand), !anyDuplicated(ids))
  values <- as.numeric(tab[[field]][match(ids, tab$Ligand)])
  values[!is.finite(values)] <- NA_real_
  setNames(values, ids)
}

# Check cell order before passing a response matrix to LiDAR.
check_response <- function(mat, ids, ligands) {
  stopifnot(identical(rownames(mat), ids), identical(colnames(mat), ligands))
  mat
}

maxmin <- function(x) (x-min(x))/diff(range(x))

dir.create("data_intermediate",recursive=TRUE,showWarnings=FALSE)
