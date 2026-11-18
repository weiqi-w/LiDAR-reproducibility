# Evaluate LiDAR under synergistic and antagonistic ligand response mixtures.

# Load the simulated ligand responses and propagation distances.
simulation <- qs::qread("Plotdata/multi_simulation.qs")
lidardata <- simulation$lidardata
cell_pos_label <- simulation$cell_pos_label
ligand_pred <- simulation$ligand_pred
ligandname <- simulation$ligandname
ncell <- nrow(ligand_pred)
nligand <- ncol(ligand_pred)
rm(simulation)
ligand_pred <- check_response(ligand_pred, cell_pos_label$cell, ligandname)
truth <- read.csv("Plotdata/multi_ligand_truth.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(truth$Ligand), setequal(truth$Ligand, ligandname))
truth <- truth[match(ligandname, truth$Ligand), , drop = FALSE]

# Noise and permutation helper ----
add_noise_and_permute <- function(mat,
                                  noise_sd = 0.1,
                                  perm_frac = 0.1,
                                  seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  out <- apply(mat, 2, function(x) {

    # Apply multiplicative log-normal noise.
    noise_factor <- exp(rnorm(length(x), mean = 0, sd = noise_sd))
    x_noisy <- x * noise_factor

    # Partially permute the response.
    n_perm <- floor(perm_frac * length(x))
    if (n_perm > 1) {
      idx_perm <- sample(seq_along(x), size = n_perm)
      x_noisy[idx_perm] <- sample(x_noisy[idx_perm])
    }

    x_noisy
  })
  dimnames(out) <- dimnames(mat)
  out
}

# Synergistic mixtures ----

set.seed(123)

short_idx <- which(truth$Range == "Short-range")
long_idx <- which(truth$Range == "Long-range")
stopifnot(length(short_idx) == nligand / 2, length(long_idx) == nligand / 2)
short_ligands <- ligandname[short_idx]
long_ligands <- ligandname[long_idx]
syn_weights <- seq(0.1, 0.9, by = 0.2)

mix_within_list <- list()
mix_cross_list  <- list()

for (alpha in syn_weights) {

  mixed_within <- matrix(NA_real_, nrow = ncell, ncol = nligand, dimnames = list(cell_pos_label$cell, ligandname))
  mixed_cross  <- matrix(NA_real_, nrow = ncell, ncol = nligand, dimnames = list(cell_pos_label$cell, ligandname))

  for (i in seq_len(nligand)) {

    # Primary ligand activity
    Ai <- ligand_pred[, i]

    # Select partner ligand indices
    if (i %in% short_idx) {
      j_within <- sample(setdiff(short_idx, i), 1)
      j_cross  <- sample(long_idx, 1)
    } else {
      j_within <- sample(setdiff(long_idx, i), 1)
      j_cross  <- sample(short_idx, 1)
    }

    Aj_within <- ligand_pred[, j_within]
    Aj_cross  <- ligand_pred[, j_cross]

    # Same-scale synergistic mixing
    mixed_within[, i] <- (1 - alpha) *Ai + alpha * Aj_within

    # Cross-scale synergistic mixing
    mixed_cross[, i]  <- (1 - alpha) *Ai + alpha * Aj_cross

  }

  # Add multiplicative noise and partial permutation
  mixed_within_noise_perm <- add_noise_and_permute(
    mat       = mixed_within,
    noise_sd  = 0.1,
    perm_frac = 0.1
  )

  mixed_cross_noise_perm <- add_noise_and_permute(
    mat       = mixed_cross,
    noise_sd  = 0.1,
    perm_frac = 0.1,
    seed      = 123
  )

  mix_within_list[[paste0("mix_", alpha)]] <- mixed_within_noise_perm
  mix_cross_list[[paste0("mix_", alpha)]]  <- mixed_cross_noise_perm
}

## Visualize one ligand under synergistic mixing----
pos_exp <- cbind(cell_pos_label, ligand_pred)
syn_df = data.frame(ligand_1 =ligand_pred[,"Ligand_5"],
                    ligand_2 =ligand_pred[,"Ligand_302"]
                    )
syn_df$syn = 0.8*syn_df$ligand_1 + 0.2 *syn_df$ligand_2
syn_df$ang = pmax( (1 - 0.2) *syn_df$ligand_1 - 0.2 * syn_df$ligand_2, 0)

rownames(syn_df) <- cell_pos_label$cell
syn_df_noise = add_noise_and_permute(
  mat       = syn_df,
  noise_sd  = 0.1,
  perm_frac = 0.1
)

pos_exp <- cbind(cell_pos_label, syn_df_noise)

p1 = ggplot(pos_exp, aes(x, y)) +
  geom_point(aes(color = `ligand_1`), size = 1) +
  scale_color_gradient(low = "grey99", high = "#6563A4") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(x = "x", y = "y", color = "Ligand Conc") +
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
p2 = ggplot(pos_exp, aes(x,y))+
  geom_point(size = 1, aes(color = ligand_2))+
  scale_color_gradient(low = "grey99",high = "#187BB9")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
p3 = ggplot(pos_exp, aes(x,y))+
  geom_point(size = 1, aes(color = syn))+
  scale_color_gradient(low = "grey99",high = "#3F6FAE")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
p4 = ggplot(pos_exp, aes(x,y))+
  geom_point(size = 1, aes(color = ang))+
  scale_color_gradient(low = "grey99",high = "#8B3A5C")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Ligand Conc")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
ggsave("Plot/Ligand_interaction_example.pdf", p1+p2+p3+p4, width = 8, height = 5)
write.csv(pos_exp, "Plotdata/ligand_interaction_example.csv", row.names = FALSE)
## Run LiDAR diffusion optimization----

syn_diffusion_list_ssll <- vector("list", length(syn_weights))
names(syn_diffusion_list_ssll) <- paste0("mix_", syn_weights)

syn_diffusion_list_slls <- vector("list", length(syn_weights))
names(syn_diffusion_list_slls) <- paste0("mix_", syn_weights)

for (alpha in syn_weights) {

  # Same-scale mixing
  lidardata@Diffusion@ligand_act <- check_response(mix_within_list[[paste0("mix_", alpha)]], cell_pos_label$cell, ligandname)
  colnames(lidardata@Diffusion@ligand_act) <- ligandname

  lidardata_tmp <- OptLigandDiff(
    lidardata,
    CalcLigandConc = TRUE
  )

  syn_diffusion_list_ssll[[paste0("mix_", alpha)]] <- lidardata_tmp@Diffusion

  # Cross-scale mixing
  lidardata@Diffusion@ligand_act <- check_response(mix_cross_list[[paste0("mix_", alpha)]], cell_pos_label$cell, ligandname)
  colnames(lidardata@Diffusion@ligand_act) <- ligandname

  lidardata_tmp <- OptLigandDiff(
    lidardata,
    CalcLigandConc = TRUE
  )

  syn_diffusion_list_slls[[paste0("mix_", alpha)]] <- lidardata_tmp@Diffusion
}

## Prepare data for violin plots----

vln_df <- bind_rows(
  lapply(syn_weights, function(alpha) {

    diff_ssll <- syn_diffusion_list_ssll[[paste0("mix_", alpha)]]
    diff_slls <- syn_diffusion_list_slls[[paste0("mix_", alpha)]]

    data.frame(
      noise_level = alpha,
      group = c(
        rep("Short mix Short", nligand/2),
        rep("Long mix Long", nligand/2),
        rep("Short mix Long", nligand/2),
        rep("Long mix Short", nligand/2)
      ),
      Ligand = rep(c(short_ligands, long_ligands), 2),
      r = c(
        fit_values(diff_ssll, short_ligands, "r"),
        fit_values(diff_ssll, long_ligands, "r"),
        fit_values(diff_slls, short_ligands, "r"),
        fit_values(diff_slls, long_ligands, "r")
      )
    )
  })
)

p_synergy_violin <- ggplot(vln_df, aes(x = interaction(group, noise_level), y = r, fill = group)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.6) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, alpha = 0.4) +
  labs(
    x = "Synergy Strength & Mixing Type",
    y = "Diffusion Correlation (r)"
  ) +
  theme_LiDAR(
    show_border = TRUE,
    show_xy = TRUE,
    show_tick_labels = TRUE,
    text_size = 14
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

# Calculate the proportion with r > 0.5 by strength and group.
vln_df_summary <- vln_df %>%
  group_by(noise_level, group) %>%
  summarise(
    ratio_above_05 = mean(is.finite(r) & r > 0.5),
    n_failed = sum(!is.finite(r)),
    n_simulated = n(), .groups = "drop"
  )

group_colors <- c(
  "#187BB9",
  "#179454",
  "#E25C25",
  "#E11E2D"
)
names(group_colors) <- c("Long mix Long","Long mix Short","Short mix Long","Short mix Short")

synergy_summary <- vln_df_summary
write.csv(vln_df, "Plotdata/synergy.csv", row.names = FALSE)
write.csv(synergy_summary, "Plotdata/synergy_summary.csv", row.names = FALSE)

# Plot the proportions.
p_synergy <- ggplot(vln_df_summary, aes(x = noise_level, y = ratio_above_05, color = group, group = group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    x = "Synergy Strength",
    y = "Proportion of r > 0.5"
  ) +
  scale_x_continuous(n.breaks = 10)+
  theme_Lidar1() +
  scale_color_manual(values = group_colors) +
  theme(
    legend.position = "left"
  )

# Antagonistic mixtures ----
set.seed(6182)

near_idx <- short_idx
far_idx <- long_idx
ant_levels <- seq(0.1, 0.9, by = 0.2)

antagonist_within_list <- list()
antagonist_cross_list  <- list()

for (alpha in ant_levels) {

  mat_within <- matrix(NA_real_, nrow = ncell, ncol = nligand, dimnames = list(cell_pos_label$cell, ligandname))
  mat_cross  <- matrix(NA_real_, nrow = ncell, ncol = nligand, dimnames = list(cell_pos_label$cell, ligandname))

  for (i in seq_len(nligand)) {

    # Primary ligand activity
    x1 <- ligand_pred[, i]

    # Select antagonistic partner
    if (i %in% near_idx) {
      idx_within <- sample(setdiff(near_idx, i), 1)
      idx_cross  <- sample(far_idx, 1)
    } else {
      idx_within <- sample(setdiff(far_idx, i), 1)
      idx_cross  <- sample(near_idx, 1)
    }

    x2_within <- ligand_pred[, idx_within]
    x2_cross  <- ligand_pred[, idx_cross]

    # Subtract the secondary response and truncate at zero.
    mat_within[, i] <- pmax(
      (1 - alpha) *x1 - alpha * x2_within, 0
    )

    mat_cross[, i] <- pmax(
      (1 - alpha) *x1 - alpha * x2_cross, 0
    )
  }

  # Add multiplicative noise and partial permutation
  mat_within_np <- add_noise_and_permute(
    mat       = mat_within,
    noise_sd  = 0.1,
    perm_frac = 0.1
  )

  mat_cross_np <- add_noise_and_permute(
    mat       = mat_cross,
    noise_sd  = 0.1,
    perm_frac = 0.1
  )

  antagonist_within_list[[paste0("ant_", alpha)]] <- mat_within_np
  antagonist_cross_list[[paste0("ant_", alpha)]]  <- mat_cross_np
}

## Run diffusion inference (antagonism)----

ant_diffusion_list_ssll <- list()
ant_diffusion_list_slls <- list()

for (alpha in ant_levels) {

  # Same-scale antagonism
  lidardata@Diffusion@ligand_act <- check_response(antagonist_within_list[[paste0("ant_", alpha)]], cell_pos_label$cell, ligandname)
  colnames(lidardata@Diffusion@ligand_act) <- ligandname

  lidardata_tmp <- OptLigandDiff(
    lidardata,
    CalcLigandConc = TRUE
  )

  ant_diffusion_list_ssll[[paste0("ant_", alpha)]] <- lidardata_tmp@Diffusion

  # Cross-scale antagonism
  lidardata@Diffusion@ligand_act <- check_response(antagonist_cross_list[[paste0("ant_", alpha)]], cell_pos_label$cell, ligandname)
  colnames(lidardata@Diffusion@ligand_act) <- ligandname

  lidardata_tmp <- OptLigandDiff(
    lidardata,
    CalcLigandConc = TRUE
  )

  ant_diffusion_list_slls[[paste0("ant_", alpha)]] <- lidardata_tmp@Diffusion
}

## Collect diffusion correlation (r)----

vln_df <- bind_rows(
  lapply(ant_levels, function(alpha) {

    diff_ssll <- ant_diffusion_list_ssll[[paste0("ant_", alpha)]]
    diff_slls <- ant_diffusion_list_slls[[paste0("ant_", alpha)]]

    data.frame(
      alpha = alpha,
      group = c(
        rep("Short mix Short", (nligand/2)),
        rep("Long mix Long", (nligand/2)),
        rep("Short mix Long", (nligand/2)),
        rep("Long mix Short", (nligand/2))
      ),
      Ligand = rep(c(short_ligands, long_ligands), 2),
      r = c(
        fit_values(diff_ssll, short_ligands, "r"),
        fit_values(diff_ssll, long_ligands, "r"),
        fit_values(diff_slls, short_ligands, "r"),
        fit_values(diff_slls, long_ligands, "r")
      )
    )
  })
)

p_antagonism_violin <- ggplot(vln_df, aes(x = interaction(group, alpha), y = r, fill = group)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.6) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, alpha = 0.4) +
  labs(
    x = "Antagonism Strength & Mixing Type",
    y = "Diffusion Correlation (r)"
  ) +
  theme_LiDAR(
    show_border = TRUE,
    show_xy = TRUE,
    show_tick_labels = TRUE,
    text_size = 14
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

vln_df_summary <- vln_df %>%
  group_by(alpha, group) %>%
  summarise(
    ratio_above_05 = mean(is.finite(r) & r > 0.5),
    n_failed = sum(!is.finite(r)),
    n_simulated = n(), .groups = "drop"
  )
group_colors <- c(
  "#187BB9",
  "#179454",
  "#E25C25",
  "#E11E2D"
)
names(group_colors) <- c("Long mix Long","Long mix Short","Short mix Long","Short mix Short")
antagonism_summary <- vln_df_summary
write.csv(vln_df, "Plotdata/antagonism.csv", row.names = FALSE)
write.csv(antagonism_summary, "Plotdata/antagonism_summary.csv", row.names = FALSE)

# Plot the proportions.
p_antagonism <- ggplot(vln_df_summary, aes(x = alpha, y = ratio_above_05, color = group, group = group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    x = "Antagonism Strength (Alpha)",
    y = "Proportion of r > 0.5"
  ) +
  scale_x_continuous(n.breaks = 10)+
  theme_Lidar1() +
  scale_color_manual(values = group_colors) +
  theme(
    legend.position = "left"
  )

ggsave("Plot/Synergy_violin.pdf", p_synergy_violin, width = 8, height = 4)
ggsave("Plot/Synergy.pdf", p_synergy, width = 5, height = 4)
ggsave("Plot/Antagonism_violin.pdf", p_antagonism_violin, width = 8, height = 4)
ggsave("Plot/Antagonism.pdf", p_antagonism, width = 5, height = 4)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "05_LigandInteractions_sessionInfo.txt"))
