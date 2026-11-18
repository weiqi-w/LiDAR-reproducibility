# Compare spatial autocorrelation across methods and visualize Shh and Bmp4 scores.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(plotly)
library(spdep)
library(sfdep)
library(emmeans)
library(ggrastr)

# Output directories----

main_dir <- file.path(main_figure_dir, "moran_benchmark")
supp_dir <- file.path(supp_figure_dir, "moran_benchmark")

dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

# Load benchmark data----

benchmark_data <- readRDS(file.path(benchmark_intermediate_dir, "benchmark_data.rds"))

seu_anno <- benchmark_data$seu
lidardata <- benchmark_data$lidardata
scores <- benchmark_data$scores
moran_list <- benchmark_data$moran
moran_df <- benchmark_data$moran_all_methods
coords <- benchmark_data$coordinates

moran_lidar <- moran_list$LiDAR
moran_commot <- moran_list$COMMOT
moran_spatialdm <- moran_list$SpatialDM
moran_stlearn <- moran_list$stLearn
moran_receptor <- moran_list$Receptor

# Check benchmark dimensions----

if (any(!benchmark_data$score_length_check$matched)) {
  stop("Benchmark score dimensions do not match the spatial dataset.")
}

# Prepare Shh and Bmp4 scores----

## stLearn----
stlearn_shh <- get_score_column(scores$stLearn, "Shh_Ptch1", "stLearn")
stlearn_bmp4 <- get_score_column(scores$stLearn, "Bmp4_Bmpr1a", "stLearn")

## SpatialDM----
spatialdm_shh <- get_score_column(scores$SpatialDM, "SHH_PTCH1", "SpatialDM")
spatialdm_bmp4 <- get_score_column(scores$SpatialDM, "BMP4_BMPR1A_ACVR2A", "SpatialDM")

## COMMOT----
commot_shh <- get_score_column(scores$COMMOT, "r-Shh-Ptch1_Smo", "COMMOT")
commot_bmp4 <- get_score_column(scores$COMMOT, "r-Bmp4-Bmpr1a_Acvr2a", "COMMOT")

## Receptor----
receptor_shh <- get_score_column(scores$Receptor, "Shh", "Receptor")
receptor_bmp4 <- get_score_column(scores$Receptor, "Bmp4", "Receptor")

## LiDAR----
lidar_score <- scores$LiDAR

if (!all(c("Shh", "Bmp4") %in% colnames(lidar_score))) {
  stop("Shh or Bmp4 is missing from LiDAR aggregated score.")
}

if (!all(coords$cell %in% rownames(lidar_score))) {
  stop("Spatial coordinates cannot be fully matched to LiDAR scores.")
}

lidar_shh <- lidar_score[coords$cell, "Shh"]
lidar_bmp4 <- lidar_score[coords$cell, "Bmp4"]

# Build Shh/Bmp4 source data----

shh_bmp4_score <- data.frame(
  cell = coords$cell,
  x = coords$x,
  y = -coords$y,
  COMMOT_Shh = commot_shh,
  COMMOT_Bmp4 = commot_bmp4,
  SpatialDM_Shh = spatialdm_shh,
  SpatialDM_Bmp4 = spatialdm_bmp4,
  stLearn_Shh = stlearn_shh,
  stLearn_Bmp4 = stlearn_bmp4,
  Receptor_Shh = receptor_shh,
  Receptor_Bmp4 = receptor_bmp4,
  LiDAR_Shh = lidar_shh,
  LiDAR_Bmp4 = lidar_bmp4
)

# Plot Shh/Bmp4 3D comparison----

plot_3d_list <- list(
  COMMOT = list(shh = commot_shh, bmp4 = commot_bmp4, scale = 1),
  SpatialDM = list(shh = spatialdm_shh, bmp4 = spatialdm_bmp4, scale = 1),
  stLearn = list(shh = stlearn_shh, bmp4 = stlearn_bmp4, scale = 3),
  Receptor = list(shh = receptor_shh, bmp4 = receptor_bmp4, scale = 1),
  LiDAR = list(shh = lidar_shh, bmp4 = lidar_bmp4, scale = 3)
)

for (method_name in names(plot_3d_list)) {
  
  method_data <- plot_3d_list[[method_name]]
  
  res <- plot_dual_gene_3d(
    seu = seu_anno,
    gene1 = method_data$shh,
    gene2 = method_data$bmp4,
    gene_name1 = "Shh",
    gene_name2 = "Bmp4",
    scale_factor = method_data$scale
  )
  
  rds_file <- file.path(main_dir, paste0("shh_bmp4_3D_", method_name, ".rds"))
  csv_file <- file.path(main_dir, paste0("shh_bmp4_3D_", method_name, "_sourcedata.csv"))

  
  source_df <- data.frame(
    cell = coords$cell,
    x = coords$x,
    y = coords$y,
    Shh = method_data$shh,
    Bmp4 = method_data$bmp4
  )
  saveRDS(res, rds_file)
  write.csv(res$data, file.path(main_dir, paste0("shh_bmp4_3D_", method_name, "_plot_coordinates.csv")), row.names = FALSE)
  write.csv(source_df, csv_file, row.names = FALSE)
}

# Build spatial weights----

coords_mat <- as.matrix(shh_bmp4_score[, c("x", "y")])

knn <- spdep::knearneigh(coords_mat, k = moran_knn_k)
nb <- spdep::knn2nb(knn)
wt <- sfdep::st_weights(nb, style = "W")

# Calculate bivariate Moran's I (variable order, not causal direction) ----

method_score <- list(
  COMMOT = cbind(Shh = commot_shh, Bmp4 = commot_bmp4),
  SpatialDM = cbind(Shh = spatialdm_shh, Bmp4 = spatialdm_bmp4),
  stLearn = cbind(Shh = stlearn_shh, Bmp4 = stlearn_bmp4),
  Receptor = cbind(Shh = receptor_shh, Bmp4 = receptor_bmp4),
  LiDAR = cbind(Shh = lidar_shh, Bmp4 = lidar_bmp4)
)

bivariate_moran <- lapply(names(method_score), function(method_name) {
  
  score_mat <- method_score[[method_name]]
  
  shh_to_bmp4 <- calculate_bivariate_moran(
    x = score_mat[, "Shh"], y = score_mat[, "Bmp4"], nb = nb, wt = wt,
    nsim = moran_nsim, seed = random_seed
  )
  
  bmp4_to_shh <- calculate_bivariate_moran(
    x = score_mat[, "Bmp4"], y = score_mat[, "Shh"], nb = nb, wt = wt,
    nsim = moran_nsim, seed = random_seed
  )
  
  data.frame(
    method = method_name,
    Shh_to_Bmp4_I = shh_to_bmp4$Moran_I,
    Shh_to_Bmp4_p = shh_to_bmp4$p_value,
    Bmp4_to_Shh_I = bmp4_to_shh$Moran_I,
    Bmp4_to_Shh_p = bmp4_to_shh$p_value
  )
}) %>%
  bind_rows() %>%
  mutate(method = factor(method, levels = benchmark_methods))

write.csv(
  bivariate_moran,
  file.path(table_dir, "bivariate_moran_shh_bmp4.csv"),
  row.names = FALSE
)

saveRDS(
  bivariate_moran,
  file.path(moran_intermediate_dir, "bivariate_moran_shh_bmp4.rds")
)

# Compare Moran's I across methods----

anova_res <- aov(Moran_I ~ method, data = moran_df)

anova_table <- as.data.frame(summary(anova_res)[[1]]) %>%
  rownames_to_column("term")

emm <- emmeans(anova_res, ~ method)

tukey_table <- as.data.frame(
  pairs(emm, adjust = "tukey")
)

write.csv(anova_table, file.path(table_dir, "moran_method_ANOVA.csv"), row.names = FALSE)
write.csv(tukey_table, file.path(table_dir, "moran_method_Tukey.csv"), row.names = FALSE)

# Plot Moran's I across methods----

anova_p <- summary(anova_res)[[1]][["Pr(>F)"]][1]

p_moran <- ggplot(moran_df, aes(x = method, y = Moran_I, fill = method)) +
  geom_boxplot(width = 0.3, color = "black", outlier.size = 0.6, alpha = 0.8) +
  scale_fill_manual(values = benchmark_colors) +
  coord_cartesian(ylim = c(NA, 1)) +
  labs(x = NULL, y = "Moran's I", subtitle = paste0("ANOVA p = ", signif(anova_p, 3))) +
  theme_test(base_size = 14) +
  theme_Lidar1() +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

ggsave(
  file.path(main_dir, "moran_method_comparison.pdf"),
  p_moran,
  width = 8,
  height = 4.5
)

write.csv(
  moran_df,
  file.path(main_dir, "moran_method_comparison_sourcedata.csv"),
  row.names = FALSE
)

# Extract Shh and Bmp4 Moran results----

moran_shh_bmp4 <- bind_rows(
  moran_lidar %>% filter(ligand %in% c("Shh", "Bmp4")) %>% select(ligand, Moran_I, p_value) %>% mutate(method = "LiDAR"),
  moran_commot %>% filter(ligand %in% c("Shh", "Bmp4")) %>% select(ligand, Moran_I, p_value) %>% mutate(method = "COMMOT"),
  moran_spatialdm %>% filter(ligand %in% c("Shh", "Bmp4")) %>% select(ligand, Moran_I, p_value) %>% mutate(method = "SpatialDM"),
  moran_stlearn %>% filter(ligand %in% c("Shh", "Bmp4")) %>% select(ligand, Moran_I, p_value) %>% mutate(method = "stLearn"),
  moran_receptor %>% filter(ligand %in% c("Shh", "Bmp4")) %>% select(ligand, Moran_I, p_value) %>% mutate(method = "Receptor")
) %>%
  group_by(ligand, method) %>%
  slice_max(order_by = Moran_I, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    ligand = factor(ligand, levels = c("Shh", "Bmp4")),
    method = factor(method, levels = benchmark_methods)
  ) %>%
  arrange(ligand, method)

write.csv(
  moran_shh_bmp4,
  file.path(table_dir, "moran_shh_bmp4.csv"),
  row.names = FALSE
)

# Select LiDAR top Moran ligands----

top10_moran <- moran_lidar %>%
  filter(!is.na(Moran_I)) %>%
  slice_max(order_by = Moran_I, n = moran_spatial_top_n, with_ties = FALSE)

write.csv(
  top10_moran,
  file.path(table_dir, "lidar_top10_moran_ligands.csv"),
  row.names = FALSE
)

# Save intermediate results----

moran_benchmark_result <- list(
  bivariate_moran = bivariate_moran,
  moran_all_methods = moran_df,
  anova = anova_table,
  tukey = tukey_table,
  moran_shh_bmp4 = moran_shh_bmp4,
  top10_moran = top10_moran
)

saveRDS(
  moran_benchmark_result,
  file.path(moran_intermediate_dir, "moran_benchmark_result.rds")
)

# Session information----

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "02_moran_benchmark_sessionInfo.txt")
)
