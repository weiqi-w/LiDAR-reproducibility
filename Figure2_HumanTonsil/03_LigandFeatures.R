# Visualize CD28 signaling components and CD28/LTA exposure–response coupling.

library(Seurat)
library(dplyr)
library(qs)
library(ggplot2)

lidar_dir <- "2_LiDAR"
output_dir <- file.path(lidar_dir, "Plot")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

library(patchwork)

# Spatial features of CD28 ----
# Read the fitted LiDAR object.
lidardata <- qread(file.path(lidar_dir, "lidardata_bin10_thres50.qs"))
cell_positions <- get_cell_positions(lidardata)

ligand_name <- "CD28"   # Change to visualize another scored ligand.
type_color = "#6a3d9a"

# 1. Ligand concentration
one_ligand_conc <- get_ligand_conc(lidardata, ligand_list = c(ligand_name))
p_conc <- plot_one_ligand_feature(one_ligand_conc, cell_positions, plot_scale = TRUE) +
  scale_color_viridis_c(option = "F", direction = -1, begin = 0.1, end = 1) +
  labs(title = paste0(ligand_name),
       color = "Conc")

ggsave(filename = file.path(output_dir, paste0("ligand_", ligand_name, "_conc.pdf")),
       plot = p_conc, width = 4, height = 4, units = "in")

# 2. Ligand activity
one_ligand_act <- scale(get_ligand_act(lidardata, ligand_list = c(ligand_name)))
p_act <- plot_one_ligand_feature(one_ligand_act, cell_positions, plot_scale = FALSE) +
  scale_color_gradientn(colors = colorRampPalette(c("navy", "white", "firebrick3"))(100)) +
  labs(title = paste0(ligand_name),
       color = "Act")
ggsave(filename = file.path(output_dir, paste0("ligand_", ligand_name, "_activity.pdf")),
       plot = p_act, width = 4, height = 4, units = "in")

# 3. Ligand expression
one_ligand_exp <- get_ligand_exp(lidardata, ligand_list = c(ligand_name))
p_exp <- plot_one_ligand_feature(one_ligand_exp, cell_positions, plot_scale = TRUE) +
  scale_color_viridis_c(option = "G", direction = -1, begin = 0.3, end = 1) +
  labs(title = paste0(ligand_name),
       color = "Exp")
ggsave(filename = file.path(output_dir, paste0("ligand_", ligand_name, "_expression.pdf")),
       plot = p_exp, width = 4, height = 4, units = "in")

# 4. Ligand diffusion
one_ligand_diff <- get_ligand_diff(lidardata, ligand_list = c(ligand_name))
p_diff <- plot_one_ligand_diff(
  ligand_name = ligand_name,
  ki = one_ligand_diff$ki,
  n = one_ligand_diff$n,
  r = one_ligand_diff$r,
  p = one_ligand_diff$p.value,
  bin = 10, thres = 50 + 1
) +
  geom_line(size = 1, color = type_color) +   # Use the color for the selected ligand type.
  NoLegend() +
  labs(title = paste0(ligand_name),
       y = "Diffusion", x = "Distance (μm)")
ggsave(filename = file.path(output_dir, paste0("ligand_", ligand_name, "_diffusion.pdf")),
       plot = p_diff, width = 6, height = 4, units = "in")

# 5. receptor expression
one_receptor_exp <- get_ligand_cores_receptor_exp(lidardata, ligand_list = c(ligand_name))
p_core <- plot_one_ligand_feature(one_receptor_exp, cell_positions, plot_scale = TRUE) +
  scale_color_viridis_c(option = "D", direction = -1, begin = 0, end = 0.95) +
  labs(title = paste0(ligand_name),
       color = "Exp")
ggsave(filename = file.path(output_dir, paste0("ligand_", ligand_name, "_receptor.pdf")),
       plot = p_core, width = 4, height = 4, units = "in")

# 6. lidar score
one_lidarscore <- lidardata@Lidarscore@aggregated_score[,ligand_name]
p_lidarscore <- plot_one_ligand_feature(one_lidarscore, cell_positions, plot_scale = TRUE) +
  scale_color_viridis_c(option = "A", direction = -1, begin = 0, end = 1) +
  labs(title = paste0(ligand_name),
       color = "Lidar")
ggsave(filename = file.path(output_dir, paste0("ligand_", ligand_name, "_lidar.pdf")),
       plot = p_lidarscore, width = 4, height = 4, units = "in")

# Plot exposure–response coupling (activity slot) ----

lidardata <- qread(file.path(lidar_dir, "lidardata_bin10_thres50.qs"))

ligand_list <- c("CD28", "LTA")
ligand_colors = list("CD28" = "#6a3d9a", "LTA" = "#1f78b4")
p_cor_list <- list()
cor_df_list <- list()

for (ligand_name in ligand_list) {

# Extract exposure and activity ----
  ligand_exposure <- get_ligand_conc(
    lidardata,
    ligand_list = ligand_name
  )

  ligand_activity <- get_ligand_act(
    lidardata,
    ligand_list = ligand_name
  )

  receptor_exp <- get_ligand_cores_receptor_exp(
    lidardata,
    ligand_list = ligand_name
  )

  cor_df <- data.frame(
    ligand = ligand_name,
    exposure = as.numeric(ligand_exposure),
    activity = as.numeric(ligand_activity),
    receptor_exp = as.numeric(receptor_exp)
  ) %>%
    filter(
      receptor_exp > 0,
      is.finite(exposure),
      is.finite(activity)
    ) %>%
    mutate(
      exposure_bin = ntile(exposure, 8),
      exposure_bin = factor(
        exposure_bin,
        levels = 1:8
      )
    )

  cor_df_list[[ligand_name]] <- cor_df

# Plot ----
  p_cor_list[[ligand_name]] <- ggplot(
    cor_df,
    aes(x = exposure_bin, y = activity)
  ) +

    geom_boxplot(
      aes(color = as.numeric(exposure_bin)),
      fill = NA,
      outlier.shape = NA,
      width = 0.6,
      linewidth = 0.5
    ) +

    geom_jitter(
      aes(color = as.numeric(exposure_bin)),
      width = 0.15,
      size = 0.6,
      alpha = 0.5
    ) +

    geom_smooth(
      aes(
        x = as.numeric(exposure_bin),
        group = 1
      ),
      method = "loess",
      se = FALSE,
      color = ligand_colors[[ligand_name]],
      linewidth = 1
    ) +

    scale_color_gradient(
      low = "grey80",
      high = ligand_colors[[ligand_name]]
    ) +

    labs(
      title = ligand_name,
      x = "Predicted ligand exposure",
      y = "Ligand activity",
      color = "Exposure"
    ) +

    theme_Lidar1() +
    theme(
      legend.position = "none"
    ) +
    coord_fixed(ratio = 3)
}

p_cor_CD28 <- p_cor_list[["CD28"]]
p_cor_LTA <- p_cor_list[["LTA"]]

p_cor_CD28
p_cor_LTA

p_cor <- p_cor_CD28 + p_cor_LTA

p_cor

ggsave(
  file.path(output_dir, "CD28_LTA_exposure_activity_coupling.pdf"),
  p_cor,
  width = 10,
  height = 6,
  units = "in"
)

cor_df_all <- bind_rows(cor_df_list)

write.csv(
  cor_df_all,
  file.path(output_dir, "CD28_LTA_exposure_activity_coupling.csv"),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "03_LigandFeatures_sessionInfo.txt"))
