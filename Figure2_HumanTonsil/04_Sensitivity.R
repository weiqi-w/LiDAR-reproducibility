# Compare precomputed LiDAR results across maximum distances and distance bin widths.

library(Seurat)
library(dplyr)
library(qs)
library(ggplot2)

lidar_dir <- "2_LiDAR"
output_dir <- file.path(lidar_dir, "Plot")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

library(ComplexUpset)
library(UpSetR)
library(patchwork)
library(ComplexHeatmap)
library(RColorBrewer)

# Top ligand overlap across maximum distances ----
distance_bins <- c(10)
dist_thresholds <- c(10,30,50,70,90,100)

combos <- expand.grid(bin = distance_bins, thres = dist_thresholds)

lidardata_list = list()
for (i in seq_len(nrow(combos))) {
  bin <- combos$bin[i]
  thres <- combos$thres[i]
  bin_thres = paste0(bin, "_", thres)

  # Read LiDAR results.
  lidardata_list[[bin_thres]] <- qread(file.path(lidar_dir, paste0("lidardata_bin", bin, "_thres", thres, ".qs")))
}

ligand_diff_list = list()
for (i in seq_len(nrow(combos))) {
  bin <- combos$bin[i]
  thres <- combos$thres[i]
  bin_thres = paste0(bin, "_", thres)
  lidardata <- lidardata_list[[bin_thres]]

  # Read LiDAR results.
  ligand_diff_list[[bin_thres]] = lidardata@Diffusion@ligand_diff
}

ligand_sets <- lapply(ligand_diff_list, function(df){df %>%
    filter(p.value < 0.0001) %>%
    arrange(-r) %>%
    head(50) %>%
    pull(Ligand)} )
common_ligands <- Reduce(intersect, ligand_sets)

df <- UpSetR::fromList(ligand_sets)

write.csv(df, file.path(output_dir, "upset_acrossrange.csv"))

names_ligand_sets = factor(c(
  "10_10",  "10_30",  "10_50",  "10_70",  "10_90",  "10_100"),
  levels = c(
  "10_10",  "10_30",  "10_50",  "10_70",  "10_90",  "10_100"))
p_upset = ComplexUpset::upset(
  df,
  intersect = names_ligand_sets
)&
  theme_classic(base_size = 14)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_upset
ggsave(filename = file.path(output_dir, "upset_acrossrange.pdf"),
       plot = p_upset, width = 8.5, height = 6, units = "in")

# CD28 diffusion across maximum distances ----
ligand_name = "CD28"
plotdata_list <- vector("list", nrow(combos))

for (i in seq_len(nrow(combos))) {
  bin <- combos$bin[i]
  thres <- combos$thres[i]

  # Read LiDAR results.
  lidardata <- qread(file.path(lidar_dir, paste0("lidardata_bin", bin, "_thres", thres, ".qs")))

  # Extract the fitted ligand diffusion parameters.
  one_ligand_diff <- get_ligand_diff(lidardata, ligand_list = c(ligand_name))

  # Reconstruct the diffusion curve.
  plotdata_list[[i]] <- plotdata_one_ligand_diff(
    ligand_name = ligand_name,
    ki = one_ligand_diff$ki,
    n = one_ligand_diff$n,
    r = one_ligand_diff$r,
    p = one_ligand_diff$p.value,
    bin = bin, thres = thres + 1
  ) %>%
    mutate(
      bin = bin,
      thres = thres
    )
}

# Combine curves.
plotdata_df <- bind_rows(plotdata_list)

# Create the facet identifier.
plotdata_df <- plotdata_df %>%
  mutate(bin_thres = bin * thres)

# Define vertical reference lines.
vline_df <- expand.grid(
  x = c(100, 300, 500, 700,900, 1000),
  bin_thres = unique(plotdata_df$bin_thres)
)

# Ligand colors: Membrane = #6a3d9a; Secreted = #1f78b4.

write.csv(plotdata_df, file.path(output_dir, paste0("Diffusion_", ligand_name, "_acrossrange.csv")))

p_diff_across = ggplot(plotdata_df, aes(x=Distance, y=Diffusion)) +
  geom_line(size = 1, color = "#6a3d9a") +
  theme_Lidar1() +
  labs(title = ligand_name,
       y = "Diffusion", x = "Distance (µm)")+
  facet_wrap(~ bin_thres, ncol = 1, scales = "free_y")+
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  # Add dashed reference lines to each facet.
  geom_vline(data = vline_df,
             aes(xintercept = x), color = "#6a3d9a",
             linetype = "dashed", size = 0.3, show.legend = FALSE) +
  scale_x_continuous(breaks = c(0, 100,200, 300,400, 500,600, 700,800, 900, 1000)) +
  NoLegend()


ggsave(filename = file.path(output_dir, paste0("Diffusion_", ligand_name, "_acrossrange.pdf")),
       plot = p_diff_across, width = 5, height = 8, units = "in")

# Read precomputed LiDAR fits across bin widths ----
distance_bins <- c(10,20,30,40,50)
dist_thresholds <- c(50,25,16,12,10)

combos <- data.frame(bin = distance_bins, thres = dist_thresholds)

lidardata_list = list()
for (i in seq_len(nrow(combos))) {
  bin <- combos$bin[i]
  thres <- combos$thres[i]
  bin_thres = paste0(bin, "_", thres)

  # Read LiDAR results.
  lidardata_list[[bin_thres]] <- qread(file.path(lidar_dir, paste0("lidardata_bin", bin, "_thres", thres, ".qs")))
}

ligand_diff_list = list()
for (i in seq_len(nrow(combos))) {
  bin <- combos$bin[i]
  thres <- combos$thres[i]
  bin_thres = paste0(bin, "_", thres)
  lidardata <- lidardata_list[[bin_thres]]

  # Read LiDAR results.
  ligand_diff_list[[bin_thres]] = lidardata@Diffusion@ligand_diff
}

# Top ligand overlap across bin widths ----
ligand_sets <- lapply(ligand_diff_list, function(df){df %>%
    filter(p.value < 0.0001) %>%
    arrange(-r) %>%
    head(50) %>%
    pull(Ligand)} )
common_ligands <- Reduce(intersect, ligand_sets)

df <- UpSetR::fromList(ligand_sets)

write.csv(df, file.path(output_dir, "upset_acrossbin.csv"))

p_upset = ComplexUpset::upset(
  df,
  intersect = names(ligand_sets)
)&
  theme_classic(base_size = 14)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_upset
ggsave(filename = file.path(output_dir, "upset_acrossbin.pdf"),
       plot = p_upset, width = 8.5, height = 6, units = "in")

# LTA diffusion across bin widths ----
ligand_name = "LTA"
plotdata_list <- vector("list", nrow(combos))

# Iterate over bin-width settings.
for (i in seq_len(nrow(combos))) {
  bin <- combos$bin[i]
  thres <- combos$thres[i]
  bin_thres = paste0(bin, "_", thres)

  # Read LiDAR results.
  lidardata <- lidardata_list[[bin_thres]]

  # Extract the fitted ligand diffusion parameters.
  one_ligand_diff <- get_ligand_diff(lidardata, ligand_list = c(ligand_name))

  # Reconstruct the diffusion curve.
  plotdata_list[[i]] <- plotdata_one_ligand_diff(
    ligand_name = ligand_name,
    ki = one_ligand_diff$ki,
    n = one_ligand_diff$n,
    r = one_ligand_diff$r,
    p = one_ligand_diff$p.value,
    bin = bin, thres = thres + 1
  ) %>%
    mutate(
      bin = bin,
      thres = thres
    )
}

# Combine curves.
plotdata_df <- bind_rows(plotdata_list)

# Create the facet identifier.
plotdata_df <- plotdata_df %>%
  mutate(bin_thres = paste0(bin,"_",thres))

table(plotdata_df$bin_thres)
# Define vertical reference lines.
bins <- c("10_50","20_25","30_16","40_12","50_10")

vline_df <- do.call(rbind, lapply(bins, function(b){

  sp <- as.numeric(strsplit(b, "_")[[1]])

  data.frame(
    bin_thres = b,
    x = seq(sp[1], sp[1] * sp[2], by = sp[1])
  )
}))

# Ligand colors: Membrane = #6a3d9a; Secreted = #1f78b4.

write.csv(plotdata_df, file.path(output_dir, paste0("Diffusion_", ligand_name, "_acrossbin.csv")))

p_diff_across = ggplot(plotdata_df, aes(x=Distance, y=Diffusion)) +
  geom_line(size = 1, color = "#1f78b4") +
  theme_Lidar1() +
  labs(title = ligand_name,
       y = "Diffusion", x = "Distance (µm)")+
  facet_wrap(~ bin_thres, ncol = 1, scales = "free_y")+
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  # Add dashed reference lines to each facet.
  geom_vline(data = vline_df,
             aes(xintercept = x), color = "#1f78b4",
             linetype = "dashed", size = 0.3, show.legend = FALSE) +
  scale_x_continuous(breaks = c(0, 100,200, 300,400, 500,600, 700,800, 900, 1000)) +
  NoLegend()

ggsave(filename = file.path(output_dir, paste0("Diffusion_", ligand_name, "_acrossbin.pdf")),
       plot = p_diff_across, width = 5, height = 8, units = "in")

# Diffusion curve similarity across bin widths ----
# Map the fitted parameters to a common 0–500 µm grid before correlation.
ligand_diff_dist <- list()
for (ligand in common_ligands) {

  diff_range_list <- lapply(ligand_diff_list, function(df) {

    ki_val <- df %>% filter(Ligand == ligand) %>% pull(ki)
    n_val  <- df %>% filter(Ligand == ligand) %>% pull(n)
    r_val  <- df %>% filter(Ligand == ligand) %>% pull(r)
    p_val  <- df %>% filter(Ligand == ligand) %>% pull(p.value)

    diff_df = plotdata_one_ligand_diff(
      ligand_name = ligand,
      ki = ki_val,
      n  = n_val,
      r  = r_val,
      p  = p_val,
      bin = 10,
      thres = 50 + 1
    )
    return(diff_df[,2])
  })

  ligand_diff_dist[[ligand]] <- do.call(cbind, diff_range_list)
}

ligand_diff_cor = lapply(ligand_diff_dist, cor)

mean_cor <- Reduce("+", ligand_diff_cor) / length(ligand_diff_cor)

col_fun <- circlize::colorRamp2(
  seq(min(mean_cor), max(mean_cor), length.out = 100),
  viridisLite::viridis(
    100,
    option = "G",
    direction = -1,
    begin = 0.7,
    end = 1
  )
)

write.csv(mean_cor, file.path(output_dir, "Heatmap_diffusion_acrossbin.csv"))
ph = Heatmap(
  mean_cor,
  name = "Correlation",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,

  # Row and column label fonts
  row_names_gp = grid::gpar(fontsize = 14),
  column_names_gp = grid::gpar(fontsize = 14),

  # Legend fonts
  heatmap_legend_param = list(
    title_gp = grid::gpar(fontsize = 14),
    labels_gp = grid::gpar(fontsize = 14)
  ),

  rect_gp = grid::gpar(col = "white"),

  # Display correlation values
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid::grid.text(
      sprintf("%.2f", mean_cor[i, j]),
      x, y,
      gp = grid::gpar(fontsize = 14)
    )
  }
)
ph

pdf(file.path(output_dir, "Heatmap_diffusion_acrossbin.pdf"), width = 6, height = 4)
ComplexHeatmap::draw(ph)
dev.off()

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "04_Sensitivity_sessionInfo.txt"))
