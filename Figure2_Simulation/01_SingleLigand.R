# Simulate one ligand-receptor pair, true responses, and noise controls.

ncell <- 8000
n_ligand = 1
n_receptor = 1


ligandname = paste0("Ligand_", 1:n_ligand)
receptorname = paste0("Receptor_", 1:n_receptor)

cell_pos_label <- simulate_spatial_positions(breast_rds, ncell, seed = 123L)
saveRDS(cell_pos_label, "Plotdata/simulated_positions.rds")

# Assign spatial sender, receiver and non-interacting regions.
cell_pos_label$label = ifelse((cell_pos_label$sim_clusters %in% c(1,3,12,13,5,8,15)),"Sender", ifelse(cell_pos_label$sim_clusters %in% c(9,7,11,22), "Non-interacting", "Receiver"))
cell_pos_label$label = factor(cell_pos_label$label, levels = c("Sender", "Receiver", "Non-interacting"))

cell_pos_label$Label <- smooth_clusters(
  x = cell_pos_label$x,
  y = cell_pos_label$y,
  cluster = cell_pos_label$label,
  k = 30,
  threshold = 0.6
)

# Final Figure 0 celltype----
p0 = ggplot(cell_pos_label, aes(x, y, color = Label))+
  geom_point(size = 1, alpha = 1)+
  scale_color_manual(
    values = c(
      "Sender" = "#D0362C",
      "Receiver" = "#397BB0",
      "Non-interacting" = "#F5C17D"
    )
  ) +
  theme_LiDAR(show_border = FALSE, show_legend = TRUE,text_size = 14)


pdf("./Plot/Spatial_Label.pdf", width = 5, height = 3)
print(p0)
dev.off()
ggsave("./Plot/Spatial_Label.jpg", plot = p0, width = 5, height = 3)

# Random noise ----
n1_n = 100
n1 = matrix((rnorm(ncell * n1_n, mean = 10, sd = 1)), nrow = ncell, ncol = n1_n)
rownames(n1) <- cell_pos_label$cell

# Spatially autocorrelated noise ----
coords <- cell_pos_label %>% dplyr::select(x, y) %>% as.matrix()
ncell <- nrow(coords)

# Compute the distance matrix once.
dist_mat <- as.matrix(dist(coords))

n2_n <- 100
sigma_mean <- 5
sigma_sd <- 0.5
noise_sd <- 0.1

n2 <- matrix(NA, nrow = ncell, ncol = n2_n)

for (i in seq_len(n2_n)) {

  sigma_i <- abs(rnorm(1, sigma_mean, sigma_sd))

  K <- exp(-(dist_mat^2) / (2 * sigma_i^2))

  latent <- scale(K %*% rnorm(ncell))
  A_neg_N2 <- exp(latent) + rnorm(ncell, 0, noise_sd)

  # Ensure strictly positive values.
  A_neg_N2[A_neg_N2 <= 0] <- min(A_neg_N2[A_neg_N2 > 0])

  n2[, i] <- as.numeric(A_neg_N2)
}

rownames(n2) <- cell_pos_label$cell

# True ligand responses ----

label_df <- cell_pos_label$Label

i = 1

ligandname   <- paste0("Ligand_", i)
receptorname <- paste0("Receptor_", i)

gene_expression <- matrix(
  0,
  nrow = ncell,
  ncol = 2,
  dimnames = list(
    cell_pos_label$cell,
    c(ligandname, receptorname)
  )
)

# Sender cells: ligand
idx_sender <- which(label_df == "Sender")
gene_expression[idx_sender, ligandname] <-
  simulate_expr(length(idx_sender), meanlog = 0, sdlog = 0.6)

# Receiver cells: receptor
idx_receiver <- which(label_df == "Receiver")
gene_expression[idx_receiver, receptorname] <-
  simulate_expr(length(idx_receiver), meanlog = 0, sdlog = 0.6)


# Initialize the simulated LiDAR object.
lidardata <- new_sim_lidardata(gene_expression, cell_pos_label, ligandname, receptorname)

# Calculate cell distances ----
lidardata <- CalcLigandDist(lidardata,
                            dist_threshold = 10,
                            distance_bin = 5,
                            include_self = TRUE, RealDist = FALSE)
qsave(lidardata,"Simulated_single_ligand_multi_act.qs")

# Simulate ligand-specific distance-decay profiles ----
n_par = 300
par1_short <- rnorm(n_par/2, mean = 0.2, sd = 0.03)
par1_long  <- rnorm(n_par/2, mean = 0.5, sd = 0.05)
par1_list <- c(par1_short, par1_long)
# Sample decay steepness uniformly between 2 and 5.
par2_list <- runif(n_par, min = 2, max = 5)

ligand_dist = lidardata@Diffusion@ligand_dist
dist_threshold = lidardata@Diffusion@dist_threshold

dist <- 0:(dist_threshold - 1)

ligand_conc_list = list()
for (i in 1:n_par){
  current_ligand <- ligandname
  par1 = par1_list[[i]]
  par2 = par2_list[[i]]

  one_ligand_diff = 1 / (1 + ((dist / (dist_threshold - 1)) / par1)^par2)

  # Calculate ligand exposure.

  one_ligand_diff_nor <- maxmin(one_ligand_diff)
  one_ligand_dist_full <- ligand_dist[current_ligand, , ]
  if (!is.null(rownames(one_ligand_dist_full))) {
    stopifnot(setequal(rownames(one_ligand_dist_full), cell_pos_label$cell), !anyDuplicated(rownames(one_ligand_dist_full)))
    one_ligand_dist_full <- one_ligand_dist_full[cell_pos_label$cell, , drop = FALSE]
  }
  predict_value_full <- one_ligand_dist_full %*% one_ligand_diff_nor
  ligand_conc <- PredLigandConc(predict_value_full)
  ligand_conc_list[[i]] <- ligand_conc
}

ligand_conc <- do.call(cbind, ligand_conc_list)
rownames(ligand_conc) <- cell_pos_label$cell

ligand_pred_list = list()
for (i in 1:n_par){
  current_ligand <- ligandname
  current_receptor = receptorname

  current_par = paste0("Conc", i)
  rownames(lidardata@ImputationData@receptor_exp) = receptorname
  one_receptor_exp = lidardata@ImputationData@receptor_exp[current_receptor, cell_pos_label$cell]

  one_receptor_ind = ifelse(one_receptor_exp > 0, 1, 0)

  # Apply receptor gating.

  one_ligand_conc <- ligand_conc[,current_par]
  one_ligand_pred = one_ligand_conc * one_receptor_ind

  ligand_pred_list[[i]] <- one_ligand_pred
}

ligand_pred <- do.call(cbind, ligand_pred_list)
rownames(ligand_pred) <- cell_pos_label$cell

#Add noise----
set.seed(123)

noise_sd <- 0.1
perm_frac <- 0.1

ligand_pred_noise <- apply(
  ligand_pred,
  2,
  function(x) {
    noise_factor <- exp(rnorm(length(x), mean = 0, sd = noise_sd))
    x * noise_factor
  }
)

ligand_pred_noise_perm <- apply(
  ligand_pred_noise,
  2,
  function(x) {
    idx_perm <- sample(seq_along(x), size = floor(perm_frac * length(x)))

    x_perm <- x
    x_perm[idx_perm] <- sample(x[idx_perm])

    x_perm
  }
)

dimnames(ligand_pred_noise) <- dimnames(ligand_pred)
dimnames(ligand_pred_noise_perm) <- dimnames(ligand_pred)

# Additional permutation of the noisy, partially shuffled responses ----
n4_n <- 600
n4_n_each = 100

# Use 100 response profiles per permutation fraction.
perm_frac_vec <- c(
  rep(0, 100),
  rep(0.3, 100),
  rep(0.5, 100),
  rep(0.7, 100),
  rep(0.9, 100),
  rep(1, 100)
)

# Sample 100 response profiles.
col_idx <- sample(ncol(ligand_pred_noise_perm), n4_n_each)
ligand_sub = do.call(cbind, rep(list(ligand_pred_noise_perm[, col_idx]), n4_n/n4_n_each))

# Initialize the response matrix.
n4 <- ligand_sub
# Permute each column at its assigned fraction.
for (j in seq_len(n4_n)) {

  frac_j <- perm_frac_vec[j]
  n_perm <- floor(frac_j * ncell)

  if(frac_j == 0){
    next
  }

  idx_perm <- sample(seq_len(ncell), n_perm, replace = FALSE)

  n4[idx_perm, j] <- sample(
    ligand_sub[idx_perm, j],
    size = n_perm,
    replace = FALSE
  )
}

rownames(n4) <- cell_pos_label$cell

# Save the simulated response profiles and their ground truth.
qs::qsave(list(cell_pos_label = cell_pos_label, ligandname = ligandname,
              ligand_conc = ligand_conc, ligand_pred = ligand_pred,
              ligand_pred_noise_perm = ligand_pred_noise_perm,
              n1 = n1, n2 = n2, n4 = n4,
              par1_list = par1_list, par2_list = par2_list,
              rng_state = .Random.seed), "Plotdata/single_simulation.qs")

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "01_SingleLigand_sessionInfo.txt"))
