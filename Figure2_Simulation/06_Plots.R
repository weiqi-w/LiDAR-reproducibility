# Figure 2: plot simulated results. Run from Figure2_Simulation/.
# Rscript 06_Plots.R [project_root]
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
library(ggplot2)
library(dplyr)
library(patchwork)
library(LiDAR)
# Use the package's original themes; no simulation or fitting functions are called.
stopifnot(exists("theme_LiDAR", mode = "function"),
          exists("theme_Lidar1", mode = "function"))
dir.create("Plot", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
set.seed(123L) # deterministic plotting jitter, not the historical RNG state

read_plot <- function(name, columns, rows) {
  path <- file.path("Plotdata", paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing input: ", path)
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (anyDuplicated(names(x))) stop("Duplicate column names: ", path)
  if (!all(columns %in% names(x))) stop("Missing columns in ", path, ": ", paste(setdiff(columns, names(x)), collapse = ", "))
  if (nrow(x) != rows) stop("Unexpected row count in ", path, ": ", nrow(x))
  x
}
# Read all plotting inputs before writing any figures.
cell_pos_label <- read_plot("cell_pos_label", c("cell", "x", "y", "Label"), 8000)
# Read only the needed columns of the large spatial table into memory.
pos_path <- file.path("Plotdata", "pos_n.csv")
spatial_cols <- c("cell", "x", "y", "Conc68", "Conc204", "n1_1", "n2_98", "n4_578")
header <- names(read.csv(pos_path, nrows = 0, check.names = FALSE))
if (anyDuplicated(header)) stop("Duplicate columns in pos_n.csv")
wrong_col <- if ("Ligand_50" %in% header) "Ligand_50" else "n5_50"
spatial_cols <- c(spatial_cols, wrong_col)
stopifnot(all(spatial_cols %in% header))
pos_n <- read.csv(pos_path, check.names = FALSE, colClasses = ifelse(header %in% spatial_cols, NA_character_, "NULL"))
if (wrong_col == "n5_50") names(pos_n)[names(pos_n) == wrong_col] <- "Ligand_50"
stopifnot(nrow(pos_n) == 8000, !anyDuplicated(cell_pos_label$cell),
          identical(as.character(pos_n$cell), as.character(cell_pos_label$cell)),
          isTRUE(all.equal(pos_n$x, cell_pos_label$x)),
          isTRUE(all.equal(pos_n$y, cell_pos_label$y)))
par1_plotdata <- read_plot("par1_plotdata", c("profile_id", "par1", "group"), 1200)
param_df <- read_plot("param_df", c("par", "ki_true", "ki_infer", "n_true", "n_infer", "range_group", "r50_true", "r50_infer"), 300)
noise_data <- read_plot("noise_mixture", c("noise_level", "Ligand", "r"), 5000)
interaction_data <- read_plot("ligand_interaction_example", c("x", "y", "ligand_1", "ligand_2", "syn", "ang"), 8000)
synergy_data <- read_plot("synergy", c("noise_level", "group", "Ligand", "r"), 5000)
synergy_summary <- read_plot("synergy_summary", c("noise_level", "group", "ratio_above_05"), 20)
antagonism_data <- read_plot("antagonism", c("alpha", "group", "Ligand", "r"), 5000)
antagonism_summary <- read_plot("antagonism_summary", c("alpha", "group", "ratio_above_05"), 20)
cell_pos_label$Label <- factor(cell_pos_label$Label, levels = c("Sender", "Receiver", "Non-interacting"))
stopifnot(!anyNA(cell_pos_label$Label))
param_df$range_group <- factor(param_df$range_group, levels = c("Short-range", "Long-range"))
stopifnot(!anyNA(param_df$range_group))
par1_plotdata$group <- factor(par1_plotdata$group, levels = c("Short-range", "Long-range", "OtherLigand", "Smooth", "Noise", "Perm_0", "Perm_30", "Perm_50", "Perm_70", "Perm_90", "Perm_100"))
stopifnot(!anyNA(par1_plotdata$group))
# Preserve numerical noise order (noise_0.1 ... noise_1).
noise_data$noise_level <- factor(noise_data$noise_level, levels = paste0("noise_", seq(0.1, 1, by = 0.1)))
stopifnot(!anyNA(noise_data$noise_level))

# 01: spatial labels
p0 = ggplot(cell_pos_label, aes(x, y, color = Label))+
  geom_point(size = 1, alpha = 1)+
  scale_color_manual(
    values = c(
      "Sender" = "#D0362C",
      "Receiver" = "#397BB0",
      "Non-interacting" = "#F5C17D"
    )
  ) +
  theme_LiDAR()

pdf("./Plot/Spatial_Label.pdf", width = 5, height = 3)
print(p0)
dev.off()
ggsave("./Plot/Spatial_Label.jpg", plot = p0, width = 5, height = 3)

# 03: spatial activity (noisy response)
p31 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = Conc68))+
  scale_color_gradient(low = "grey99",high = "#6563A4")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)
p32 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = Conc204))+
  scale_color_gradient(low = "grey99",high = "#187BB9")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

p1 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n1_1))+
  scale_color_gradient(low = "grey99",high = "#7A7C7E")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

p2 =  ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n2_98))+
  scale_color_gradient(low = "grey99",high = "#E25C25")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE,show_legend = FALSE, text_size = 14)
p4 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = n4_578))+
  scale_color_gradient(low = "grey99",high = "#179454")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

p5 = ggplot(pos_n, aes(x,y))+
  geom_point(size = 1, aes(color = Ligand_50))+
  scale_color_gradient(low = "grey99",high = "#E11E2D")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE, text_size = 14)

pdf("./Plot/Spatial_Act.pdf", height = 5, width = 8)
print(p31+p32+p5+p2+p1+p4)
dev.off()
ggsave("./Plot/Spatial_Act.jpg", plot = p31 + p32 + p5 + p2 + p1 + p4, height = 5, width = 8)

# 03: correlation and permutation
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

# 03: parameter recovery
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

# 03: inferred range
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

# 04: noise mixtures
vln_df <- noise_data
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
ggsave("Plot/Noise_mixture.pdf", p_noise_mixture, width = 6, height = 4)

# 05: spatial interaction example
pos_exp <- interaction_data
p1 = ggplot(pos_exp, aes(x, y)) +
  geom_point(aes(color = `ligand_1`), size = 1) +
  scale_color_gradient(low = "grey99", high = "#6563A4") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(x = "x", y = "y", color = "Simulated response") +
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
p2 = ggplot(pos_exp, aes(x,y))+
  geom_point(size = 1, aes(color = ligand_2))+
  scale_color_gradient(low = "grey99",high = "#187BB9")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
p3 = ggplot(pos_exp, aes(x,y))+
  geom_point(size = 1, aes(color = syn))+
  scale_color_gradient(low = "grey99",high = "#3F6FAE")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
p4 = ggplot(pos_exp, aes(x,y))+
  geom_point(size = 1, aes(color = ang))+
  scale_color_gradient(low = "grey99",high = "#8B3A5C")+
  theme_bw()+
  theme(panel.grid =element_blank()) +
  labs(x="x",y="y", color = "Simulated response")+
  theme_LiDAR(show_border = FALSE, show_legend = FALSE,text_size = 14)
ggsave("Plot/Ligand_interaction_example.pdf", p1+p2+p3+p4, width = 8, height = 5)

# 05: synergy
vln_df <- synergy_data
vln_df_summary <- synergy_summary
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
group_colors <- c(
  "#187BB9",
  "#179454",
  "#E25C25",
  "#E11E2D"
)
names(group_colors) <- c("Long mix Long","Long mix Short","Short mix Long","Short mix Short")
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


# 05: antagonism
vln_df <- antagonism_data
vln_df_summary <- antagonism_summary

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

writeLines(capture.output(sessionInfo()), file.path("logs", "06_Plot_sessionInfo.txt"))
message("Figure 2 plotting complete.")
