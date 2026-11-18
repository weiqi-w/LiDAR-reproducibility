# Simulate 500 ligand-receptor pairs and evaluate response-noise mixtures.

ncell <- 8000
nligand = 500
nreceptor = 500


ligandname = paste0("Ligand_", 1:nligand)
receptorname = paste0("Receptor_", 1:nreceptor)

cell_pos_label <- simulate_spatial_positions(breast_rds, ncell, seed = 123L)
cell_pos_label <- align_sim_positions(readRDS("Plotdata/simulated_positions.rds"), cell_pos_label)

# Random sender and receiver assignments ----
set.seed(123)

clusters <- 0:25
stopifnot(all(cell_pos_label$sim_clusters %in% as.character(clusters)))
n_sets <- nligand

group_list <- lapply(seq_len(n_sets), function(i) {
  perm <- sample(clusters)

  sender <- perm[1:10]
  receiver <- perm[11:20]
  # The six remaining clusters are non-interacting.

  data.frame(
    sim_clusters = clusters,
    label = factor(
      ifelse(clusters %in% sender, "Sender",
             ifelse(clusters %in% receiver, "Receiver",
                    "Non-interacting")),
      levels = c("Sender", "Receiver", "Non-interacting")
    )
  )
})

label_list = list()

for (i in seq_len(n_sets)) {
  label_df <- group_list[[i]]

  label_df$sim_clusters = as.character(label_df$sim_clusters)
  cell_pos_newlabel <- left_join(
    cell_pos_label,
    label_df,
    by = "sim_clusters"
  )

  cell_pos_newlabel <- align_sim_positions(cell_pos_label, cell_pos_newlabel)
  cell_pos_newlabel$Label <- smooth_clusters(
    x = cell_pos_newlabel$x,
    y = cell_pos_newlabel$y,
    cluster = cell_pos_newlabel$label,
    k = 30,
    threshold = 0.6
  )

  label_list[[i]] = cell_pos_newlabel$Label

}

# Simulate Gene expression----

gene_expression_list = list()

for (i in seq_len(n_sets)) {

  label_df <- label_list[[i]]

  current_ligandname   <- paste0("Ligand_", i)
  current_receptorname <- paste0("Receptor_", i)

  gene_expression <- matrix(
    0,
    nrow = ncell,
    ncol = 2,
    dimnames = list(
      cell_pos_label$cell,
      c(current_ligandname, current_receptorname)
    )
  )

  # Sender cells: ligand
  idx_sender <- which(label_df == "Sender")
  gene_expression[idx_sender, current_ligandname] <-
    simulate_expr(length(idx_sender), meanlog = 0, sdlog = 0.6)

  # Receiver cells: receptor
  idx_receiver <- which(label_df == "Receiver")
  gene_expression[idx_receiver, current_receptorname] <-
    simulate_expr(length(idx_receiver), meanlog = 0, sdlog = 0.6)

  gene_expression_list[[i]] <- gene_expression
}

expr_all <- do.call(cbind, gene_expression_list)


# Initialize the simulated LiDAR object.
lidardata <- new_sim_lidardata(expr_all, cell_pos_label, ligandname, receptorname)

# Calculate cell distances ----
lidardata <- CalcLigandDist(lidardata,
                            dist_threshold = 10,
                            distance_bin = 5,
                            include_self = TRUE, RealDist = FALSE)

# Simulate ligand-specific distance-decay profiles ----

par1_short <- rnorm(nligand/2, mean = 0.2, sd = 0.03)
par1_long  <- rnorm(nligand/2, mean = 0.5, sd = 0.05)
par1_list <- c(par1_short, par1_long)
par2_list <- runif(nligand, min = 2, max = 5)

ligand_dist = lidardata@Diffusion@ligand_dist
dist_threshold = lidardata@Diffusion@dist_threshold

dist <- 0:(dist_threshold - 1)

ligand_conc_list = list()
for (i in 1:nligand){
  current_ligand <- ligandname[i]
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
colnames(ligand_conc) = ligandname

ligand_pred_list = list()
for (i in 1:nligand){
  current_ligand <- ligandname[i]
  current_receptor = receptorname[i]
  one_receptor_exp = lidardata@ImputationData@receptor_exp[current_receptor, cell_pos_label$cell]

  one_receptor_ind = ifelse(one_receptor_exp > 0, 1, 0)

  # Apply receptor gating.

  one_ligand_conc <- ligand_conc[,current_ligand]
  one_ligand_pred = one_ligand_conc * one_receptor_ind

  ligand_pred_list[[i]] <- one_ligand_pred
}

ligand_pred <- do.call(cbind, ligand_pred_list)
rownames(ligand_pred) <- cell_pos_label$cell
colnames(ligand_pred) = ligandname

# Save the simulated data used for ligand interaction analyses.
qs::qsave(list(lidardata = lidardata, cell_pos_label = cell_pos_label,
               ligand_pred = ligand_pred, ligandname = ligandname),
          "Plotdata/multi_simulation.qs")

# Mix true responses with shuffled responses ----
set.seed(617)

noise_levels <- seq(0.1, 1, by = 0.1)

mixed_activity_list <- vector("list", length(noise_levels))
names(mixed_activity_list) <- paste0("noise_", noise_levels)

for (k in seq_along(noise_levels)) {

  alpha <- noise_levels[k]

  X_mix <- matrix(NA, nrow = ncell, ncol = nligand)

  for (j in seq_len(nligand)) {

    signal <- ligand_pred[, j]

    noise <- sample(signal, length(signal), replace = FALSE)

    X_mix[, j] <- (1 - alpha) * signal + alpha * noise
  }

  colnames(X_mix) <- colnames(ligand_pred)
  rownames(X_mix) <- rownames(ligand_pred)

  mixed_activity_list[[k]] <- X_mix
}

mixed_diffusion_list <- vector("list", length(noise_levels))
names(mixed_diffusion_list) <- paste0("noise_", noise_levels)

for (k in seq_along(noise_levels)) {

  alpha <- noise_levels[k]

  lidardata@Diffusion@ligand_act <- check_response(mixed_activity_list[[k]], cell_pos_label$cell, ligandname)

  lidardata_tmp <- OptLigandDiff(
    lidardata,
    CalcLigandConc = TRUE
  )

  mixed_diffusion_list[[k]] <- lidardata_tmp@Diffusion
}

vln_df <- bind_rows(
  lapply(names(mixed_diffusion_list), function(nm) {

    diff_obj <- mixed_diffusion_list[[nm]]

    data.frame(
      noise_level = nm,
      Ligand = ligandname,
      r = fit_values(diff_obj, ligandname, "r")
    )
  })
)

p_noise_mixture <- ggplot(vln_df, aes(x = noise_level, y = r)) +
  geom_violin(trim = FALSE, scale = "width") +
  geom_boxplot(width = 0.12, outlier.size = 0.3, alpha = 0.4) +
  xlab("Noise level") +
  ylab("Diffusion correlation (r)") +
  theme_LiDAR(
    show_border = TRUE,
    show_xy = TRUE,
    show_tick_labels = TRUE,
    text_size = 14
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

median_df <- vln_df %>%
  group_by(noise_level) %>%
  summarise(
    median_r = median(r, na.rm = TRUE),
    n_failed = sum(!is.finite(r)), n_simulated = n(), .groups = "drop"
  )

write.csv(data.frame(Ligand = ligandname, Range = rep(c("Short-range", "Long-range"), each = nligand / 2),
                     ki = par1_list, n = par2_list), "Plotdata/multi_ligand_truth.csv", row.names = FALSE)
write.csv(vln_df, "Plotdata/noise_mixture.csv", row.names = FALSE)
write.csv(median_df, "Plotdata/noise_mixture_summary.csv", row.names = FALSE)
ggsave("Plot/Noise_mixture.pdf", p_noise_mixture, width = 6, height = 4)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "04_MultiLigand_sessionInfo.txt"))
