source("00_Functions.R")
# Fit LiDAR to true and control responses and export single-ligand figures and tables.

# Read the simulated data and response profiles.
simulation <- qs::qread("data_intermediate/single_simulation.qs")
lidardata <- qs::qread("data_intermediate/Simulated_single_ligand_multi_act.qs")
cell_pos_label <- simulation$cell_pos_label
ligandname <- simulation$ligandname
ligand_conc <- simulation$ligand_conc
ligand_pred <- simulation$ligand_pred
ligand_pred_noise_perm <- simulation$ligand_pred_noise_perm
n1 <- simulation$n1
n2 <- simulation$n2
n4 <- simulation$n4
par1_list <- simulation$par1_list
par2_list <- simulation$par2_list
ncell <- nrow(cell_pos_label)
n_ligand <- length(ligandname)
n_par <- length(par1_list)
n1_n <- ncol(n1)
n2_n <- ncol(n2)
n4_n <- ncol(n4)
act_exp <- cbind(cell_pos_label, ligand_pred)
act_noise_exp <- cbind(cell_pos_label, ligand_pred_noise_perm)
pos_n4 <- cbind(cell_pos_label, n4)

# Align the independently simulated ligand responses by cell ID.
n5_n <- 100L
pos_label_n5 <- align_sim_positions(cell_pos_label, qs::qread("data_intermediate/incorrect_ligand_responses.qs"))
n5 <- as.matrix(pos_label_n5[, paste0("Ligand_", seq_len(n5_n)), drop = FALSE])
rownames(n5) <- cell_pos_label$cell
assign(".Random.seed", simulation$rng_state, envir = .GlobalEnv)
rm(simulation)

# Fit LiDAR ----
  n_total = n_par + n1_n + n2_n + n4_n + n5_n
  stopifnot(all(vapply(list(ligand_pred_noise_perm, n1, n2, n4, n5),
                      function(mat) identical(rownames(mat), cell_pos_label$cell), logical(1))))
  n_matrix = cbind(ligand_pred_noise_perm,n1,n2,n4,n5)
  stopifnot(!anyDuplicated(colnames(n_matrix)))

  cor_matrix_r <- matrix(
    NA,
    nrow = n_ligand,
    ncol = n_total,
    dimnames = list(
      true_ligand = ligandname,
      act_ligand  = colnames(n_matrix)
    )
  )

  lidardata_tmp_list <- setNames(vector("list", n_total), colnames(n_matrix))

  for (j in seq_len(n_total)) {

    # Use response profile j as the input ligand response.
    ligand_act_j <- matrix(
      n_matrix[, j],
      nrow = nrow(n_matrix),
      ncol = n_ligand
    )
    dimnames(ligand_act_j) <- list(cell_pos_label$cell, ligandname)

    lidardata@Diffusion@ligand_act <- check_response(ligand_act_j, cell_pos_label$cell, ligandname)

    lidardata_tmp <- FitPropagation(
      lidardata,
      CalcLigandConc = TRUE
    )

    lidardata_tmp_list[[j]] <- lidardata_tmp@Diffusion

    cor_matrix_r[, j] <- fit_values(lidardata_tmp@Diffusion, ligandname, "r")
  }

# Final Figure 0----

n_total = n_par + n1_n + n2_n + n4_n + n5_n

ligand_conc_plot <- ligand_conc

colnames(ligand_conc_plot) <- paste0(
  colnames(ligand_conc_plot), "_full"
)

n_matrix <- cbind(
  ligand_conc_plot,
  ligand_pred_noise_perm,
  n1, n2, n4, n5
)

pos_n <- cbind(cell_pos_label, n_matrix)

stopifnot(!anyDuplicated(colnames(pos_n)))

# Final Figure 1----
par1_plotdata = data.frame(profile_id = colnames(cor_matrix_r), par1 = cor_matrix_r[1,],
                           group = c(rep("Short-range", n_par/2),rep("Long-range", n_par/2),
                                     rep("Noise", n1_n),rep("Smooth", n2_n),
                                     rep("Perm_0", n4_n/6),rep("Perm_30", n4_n/6),rep("Perm_50", n4_n/6),
                                     rep("Perm_70", n4_n/6),rep("Perm_90", n4_n/6),rep("Perm_100", n4_n/6),
                                     rep("OtherLigand", n5_n)
                                     ))
par1_plotdata$fit_failed <- !is.finite(par1_plotdata$par1)
par1_plotdata$group = factor(par1_plotdata$group, levels = c("Short-range","Long-range","OtherLigand",
                                                             "Smooth","Noise",
                                                       "Perm_0", "Perm_30", "Perm_50","Perm_70",
                                                       "Perm_90","Perm_100"))


  lidar_list <- lidardata_tmp_list

  ki_infer <- 1:n_par
  n_infer  <- 1:n_par

  for (j in seq_len(n_par)) {
    profile_id <- paste0("Conc", j)
    ki_infer[j] <- fit_values(lidar_list[[profile_id]], ligandname, "ki")
    n_infer[j]  <- fit_values(lidar_list[[profile_id]], ligandname, "n")
  }

  param_df <- data.frame(
    par = 1:n_par,
    profile_id = paste0("Conc", seq_len(n_par)),
    ki_true = par1_list,
    ki_infer = ki_infer,
    n_true  = par2_list,
    n_infer = n_infer
  )

param_df$range_group <- factor(
  ifelse(param_df$par <= (n_par/2), "Short-range", "Long-range"),
  levels = c("Short-range", "Long-range")
)


#Inferred r50----
# Calculate distances at a given remaining weight----
decay_distance = function(k, n, w, distance_bin = 5, B = 10) {
  distance_bin * B * ((1 - w) / (1 + w / k^n))^(1 / n)
}

param_df = param_df |>
  dplyr::mutate(
    r50_true = decay_distance(ki_true, n_true, w = 0.5),
    r50_infer = decay_distance(ki_infer, n_infer, w = 0.5),
    r1_true = decay_distance(ki_true, n_true, w = 0.01),
    r1_infer = decay_distance(ki_infer, n_infer, w = 0.01)
  )

# Export plotting data ----
# List all data frames to save
df_list <- c(
  "cell_pos_label",
  "ligand_pred",
  "ligand_pred_noise_perm",
  "n4",
  "n_matrix",
  "pos_n",
  "par1_plotdata",
  "param_df",
  "act_exp",
  "act_noise_exp",
  "pos_n4"
)

# Export source data with spatial identifiers.
for (df_name in df_list) {
  value <- get(df_name, inherits = FALSE)
  if (is.matrix(value) && identical(rownames(value), cell_pos_label$cell)) {
    value <- data.frame(cell = rownames(value), value, check.names = FALSE)
  }
  write.csv(value, file.path("Plotdata", paste0(df_name, ".csv")), row.names = FALSE)
}

qs::qsave(
  list(
    cor_matrix_r = cor_matrix_r,
    lidardata_tmp_list = lidardata_tmp_list,
    par1_plotdata = par1_plotdata,
    param_df = param_df
  ),
  "data_intermediate/single_fit_results.qs"
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "03_SingleLigandAnalysis_sessionInfo.txt"))
