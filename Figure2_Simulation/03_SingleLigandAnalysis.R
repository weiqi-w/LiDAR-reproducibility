# Fit LiDAR to true and control responses and export single-ligand figures and tables.

# Read the simulated data and response profiles.
simulation <- qs::qread("Plotdata/single_simulation.qs")
lidardata <- qs::qread("Simulated_single_ligand_multi_act.qs")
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
pos_label_n5 <- align_sim_positions(cell_pos_label, qs::qread("Plotdata/incorrect_ligand_responses.qs"))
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

    lidardata_tmp <- OptLigandDiff(
      lidardata,
      CalcLigandConc = TRUE
    )

    lidardata_tmp_list[[j]] <- lidardata_tmp@Diffusion

    cor_matrix_r[, j] <- fit_values(lidardata_tmp@Diffusion, ligandname, "r")
  }

# Final Figure 0----

n_total = n_par + n1_n + n2_n + n4_n + n5_n
n_matrix = cbind(ligand_conc, ligand_pred_noise_perm,n1,n2,n4,n5)

pos_n = cbind(cell_pos_label, n_matrix)

p31 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = Conc68))+
  scale_color_gradient(low = "grey99",high = "#6563A4")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)
p32 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = Conc204))+
  scale_color_gradient(low = "grey99",high = "#187BB9")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

p1 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n1_1))+
  scale_color_gradient(low = "grey99",high = "#7A7C7E")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

p2 =  ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n2_98))+
  scale_color_gradient(low = "grey99",high = "#E25C25")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE,show_legend = FALSE, text_size = 14)
p4 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n4_578))+
  scale_color_gradient(low = "grey99",high = "#179454")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

p5 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n5_50))+
  scale_color_gradient(low = "grey99",high = "#E11E2D")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

pdf("./Plot/Spatial_Act.pdf", height = 5, width = 8)
print(p31+p32+p5+p2+p1+p4)
dev.off()
ggsave("./Plot/Spatial_Act.jpg", plot = p31 + p32 + p5 + p2 + p1 + p4, height = 5, width = 8)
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

plotdata1 <- par1_plotdata %>%
  filter(group %in% c("Short-range","Long-range","Noise",
                      "Perm_100","Smooth","OtherLigand"))

group_colors <- c(
  "#6563A4",
  "#187BB9",
  "#7A7C7E",
  "#E25C25",
  "#179454",
  "#E11E2D"
)
names(group_colors) <- unique(plotdata1$group)

fg1 = ggplot(plotdata1, aes(group, par1,  color = group)) +
  geom_boxplot(
    width = 0.7,
    outlier.size = 0.4
  ) +
  ylab("Correlation") +
  xlab("") +
  ylim(c(-0.5,1))+
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  scale_x_discrete(labels = c(
    "Short-range" = "Short \nrange",
    "Long-range"  = "Long \nrange",
    "Noise"       = "Random \nnoise \nactivity",
    "Perm_100"    = "Shuffled \nactivity",
    "Smooth"      = "Spatially \ncorrelated \nactivity",
    "OtherLigand" = "Incorrect \nligand \npairing"
  )) +
  theme_LiDAR(
    show_border = TRUE,
    show_xy_labels = TRUE,
    show_xy = TRUE,
    show_legend = FALSE,
    show_tick_labels = TRUE,
    show_ticks = TRUE,
    text_size = 14,
    xtick_size = 13,
    ytick_size = 15
  )

pdf("./Plot/Correlation.pdf", height = 3.5, width = 5.5)
print(fg1)
dev.off()
ggsave("./Plot/Correlation.jpg", plot = fg1, height = 3.5, width = 6)

# Final Figure 2----
plotdata2 <- par1_plotdata %>%
  filter(group %in% c("Perm_0", "Perm_30", "Perm_50","Perm_70",
                      "Perm_90","Perm_100"))

group_colors <- rev(c(
  "#a5dbc2","#7bbcb0","#559c9e","#3a7c89","#235d72","#123f5a"
))
names(group_colors) <- unique(plotdata2$group)

fg2 = ggplot(plotdata2, aes(group, par1,  color = group)) +
  geom_boxplot(
    width = 0.7,
    outlier.size = 0.4
  ) +
  ylab("Correlation") +
  xlab("") +
  ylim(c(-0.5,1))+
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  scale_x_discrete(labels = c(
    "Perm_0" = "No \nShuffled",
    "Perm_30"  = "Shuffled \n(30%)",
    "Perm_50"       = "Shuffled \n(50%)",
    "Perm_70"    = "Shuffled \n(70%)",
    "Perm_90"      = "Shuffled \n(90%)",
    "Perm_100" = "Shuffled \n(100%)"
  )) +
  theme_LiDAR(
    show_border = TRUE,
    show_xy_labels = TRUE,
    show_xy = TRUE,
    show_legend = FALSE,
    show_ticks = TRUE,
    show_tick_labels = TRUE,
    text_size = 14
  )

pdf("./Plot/Perm.pdf", height = 3, width = 4.5)
print(fg2)
dev.off()
ggsave("./Plot/Perm.jpg", plot = fg2, height = 3, width = 5)
# Final Figure 3----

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

fg31 = ggplot(param_df, aes(x = ki_true, y = ki_infer)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_abline(
    slope = 1, intercept = 0,
    linetype = "dashed", color = "grey40"
  ) +
  theme_classic() +
  labs(
    x = "True ki",
    y = "Inferred ki"
  )+
  theme_LiDAR(
    show_border = TRUE,
    show_xy_labels = TRUE,
    show_xy = TRUE,
    show_legend = FALSE,
    show_tick_labels = TRUE,
    show_ticks = TRUE,
    text_size = 14
  )

fg32 = ggplot(param_df, aes(x = n_true, y = n_infer)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_abline(
    slope = 1, intercept = 0,
    linetype = "dashed", color = "grey40"
  ) +
  theme_classic() +
  labs(
    x = "True n",
    y = "Inferred n"
  )+
  theme_LiDAR(
    show_border = TRUE,
    show_xy_labels = TRUE,
    show_xy = TRUE,
    show_legend = FALSE,
    show_tick_labels = TRUE,
    show_ticks = TRUE,
    text_size = 14
  )

pdf("./Plot/Par.pdf", height = 3, width = 3)
print(fg31)
print(fg32)
dev.off()
ggsave("./Plot/Par1.jpg", plot = fg31, height = 3, width = 3)
ggsave("./Plot/Par2.jpg", plot = fg32, height = 3, width = 3)

# Final Figure 4----
param_df$range_group <- factor(
  ifelse(param_df$par <= (n_par/2), "Short-range", "Long-range"),
  levels = c("Short-range", "Long-range")
)


fg4 = ggplot(param_df, aes(x = range_group, y = ki_infer, fill = range_group)) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.1,
    size = 0.8,
    alpha = 0.5
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(seq(0,1,0.2))
  ) +
  geom_hline(
    yintercept = c(0.2, 0.5),
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.4
  ) +
  theme_LiDAR(show_border = TRUE, show_xy_labels = TRUE, show_ticks = TRUE, show_tick_labels = TRUE,
              show_xy = TRUE, show_legend = FALSE,text_size = 14) +
  scale_fill_manual(
    values = c(
      "Short-range" = "#6563A4",
      "Long-range"  = "#187BB9"
    )
  ) +
  scale_color_manual(
    values = c(
      "Short-range" = "grey50",
      "Long-range"  = "grey50"
    )
  )+
  labs(
    x = "Ligand diffusion range",
    y = "Inferred ki"
  )
ggsave("Plot/Range_ki.pdf", fg4, width = 3.5, height = 3.5)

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

r50_true_mean = param_df |>
  dplyr::group_by(range_group) |>
  dplyr::summarise(
    mean_r50_true = mean(r50_true, na.rm = TRUE),
    .groups = "drop"
  )

fg41 = ggplot(param_df, aes(x = range_group, y = r50_infer, fill = range_group)) +
  geom_violin(trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, size = 0.5, alpha = 0.5) +
  geom_hline(
    data = r50_true_mean,
    aes(yintercept = mean_r50_true, color = range_group),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  theme_LiDAR(
    show_border = TRUE, show_xy_labels = TRUE,
    show_ticks = TRUE, show_tick_labels = TRUE,
    show_xy = TRUE, show_legend = FALSE, text_size = 14
  ) +
  scale_y_continuous(
    limits = c(0, 40),
    breaks = c(seq(0,40,10))
  ) +
  scale_fill_manual(
    values = c("Short-range" = "#6563A4", "Long-range" = "#187BB9")
  ) +
  scale_color_manual(
    values = c("Short-range" = "#6563A4", "Long-range" = "#187BB9")
  ) +
  labs(
    x = "Ligand propagation range",
    y = expression("Inferred " * r[50])
  )


pdf("./Plot/Range_r50.pdf", height = 3.5, width = 3.5)
print(fg41)
dev.off()
ggsave("./Plot/Range_r50.jpg", plot = fg41, height = 3.5, width = 3.5)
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

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "03_SingleLigandAnalysis_sessionInfo.txt"))
