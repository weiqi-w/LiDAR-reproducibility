# Summarize IL1B expression by cell type, region, and sample with source data.

library(LiDAR)

# Suppl----
# IL1B exp percent----

library(Seurat)
library(qs)
library(ggplot2)
library(dplyr)

# Output----
output_dir <- "HumanSC/1_Preprocess/Plot"
source_dir <- file.path(output_dir)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

# SC IL1B expression----
il1b <- read.csv("HumanSC/1_Preprocess/IL1B_All-snRNA-Spatial.csv")

il1b$cell_type <- recode(
  il1b$cell_type,
  "fibroblast of cardiac tissue" = "Fibroblast",
  "cardiac muscle myoblast" = "Cardiac myoblast",
  "cardiac endothelial cell" = "Endothelial",
  "immature innate lymphoid cell" = "ILC",
  "neuronal receptor cell" = "Neuronal",
  "pericyte" = "Pericyte",
  "mast cell" = "Mast",
  "lymphoid lineage restricted progenitor cell" = "Lymphoid prog.",
  "unknown" = "Unknown",
  "smooth muscle myoblast" = "SMC myoblast",
  "adipocyte of epicardial fat of left ventricle" = "Epicardial adipocyte"
)

# sp1: IL1B expression by cell type and region----
sp1_df <- il1b %>%
  group_by(cell_type, major_labl) %>%
  summarise(
    n_cells = n(),
    n_expr = sum(IL1B_expression > 0, na.rm = TRUE),
    mean_expr = mean(IL1B_expression, na.rm = TRUE),
    pct_expr = mean(IL1B_expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

sp1_df$major_labl <- factor(
  sp1_df$major_labl,
  levels = c("CTRL", "IZ", "BZ", "RZ", "FZ")
)

write.csv(
  sp1_df,
  file.path(source_dir, "Dotplot_IL1B_SC_source_data.csv"),
  row.names = FALSE
)

sp1 <- ggplot(sp1_df, aes(x = cell_type, y = major_labl)) +
  geom_point(aes(size = pct_expr, color = mean_expr)) +
  scale_size(range = c(1, 8)) +
  scale_color_gradient(low = "lightgrey", high = "#4879A6") +
  theme_Lidar1(x_text_angle = TRUE) +
  theme(
    panel.grid.major = element_line(color = "#EEEEEE"),
    plot.margin = margin(30, 30, 30, 30)
  ) +
  labs(
    x = "Cell type",
    y = "Group",
    color = "Mean IL1B",
    size = "% Expressing"
  )

ggsave(
  file.path(output_dir, "Dotplot_IL1B_SC.pdf"),
  sp1,
  width = 8,
  height = 5
)

saveRDS(
  sp1,
  file.path(source_dir, "Dotplot_IL1B_SC_plot.rds")
)

# sp2: IL1B expression in spatial cell types----
data <- qread(
  "HumanST/1_Preprocess/anno_ACH0011.qs"
)

il1b_exp <- FetchData(data, "IL1B")
data_il1b <- data.frame(
  IL1B_expression = il1b_exp[, 1],
  Celltype = data$celltype_noprolif[match(rownames(il1b_exp), colnames(data))],
  Gene = "IL1B"
)

sp2_df <- data_il1b %>%
  group_by(Celltype, Gene) %>%
  summarise(
    n_spots = n(),
    n_expr = sum(IL1B_expression > 0, na.rm = TRUE),
    mean_expr = mean(IL1B_expression, na.rm = TRUE),
    pct_expr = mean(IL1B_expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(
  sp2_df,
  file.path(source_dir, "Dotplot_IL1B_ST_celltype_source_data.csv"),
  row.names = FALSE
)

sp2 <- ggplot(sp2_df, aes(x = Gene, y = Celltype)) +
  geom_point(aes(size = pct_expr, color = mean_expr)) +
  scale_size(range = c(1, 8)) +
  scale_color_gradient(low = "lightgrey", high = "#4879A6") +
  theme_Lidar1(x_text_angle = TRUE) +
  theme(
    panel.grid.major = element_line(color = "#EEEEEE"),
    plot.margin = margin(30, 30, 30, 30)
  ) +
  labs(
    x = NULL,
    y = "Cell type",
    color = "Mean IL1B",
    size = "% Expressing"
  )

ggsave(
  file.path(output_dir, "Dotplot_IL1B_ST_celltype.pdf"),
  sp2,
  width = 4,
  height = 5
)

saveRDS(
  sp2,
  file.path(source_dir, "Dotplot_IL1B_ST_celltype_plot.rds")
)

# sp3: IL1B expression by sample----
sp3_df <- il1b %>%
  group_by(cell_type, patient_region_id) %>%
  summarise(
    n_cells = n(),
    n_expr = sum(IL1B_expression > 0, na.rm = TRUE),
    mean_expr = mean(IL1B_expression, na.rm = TRUE),
    pct_expr = mean(IL1B_expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(
  sp3_df,
  file.path(source_dir, "Dotplot_IL1B_ST_sample_source_data.csv"),
  row.names = FALSE
)

sp3 <- ggplot(sp3_df, aes(x = cell_type, y = patient_region_id)) +
  geom_point(aes(size = pct_expr, color = mean_expr)) +
  scale_size(range = c(1, 8)) +
  scale_color_gradient(low = "lightgrey", high = "#4879A6") +
  theme_Lidar1(x_text_angle = TRUE) +
  theme(
    panel.grid.major = element_line(color = "#EEEEEE"),
    plot.margin = margin(30, 30, 30, 30)
  ) +
  labs(
    x = "Cell type",
    y = "Sample",
    color = "Mean IL1B",
    size = "% Expressing"
  )

ggsave(
  file.path(output_dir, "Dotplot_IL1B_ST_sample.pdf"),
  sp3,
  width = 8,
  height = 11
)

saveRDS(
  sp3,
  file.path(source_dir, "Dotplot_IL1B_ST_sample_plot.rds")
)

# Combined source data----
source_data <- list(
  sp1_SC_region = sp1_df,
  sp2_ST_celltype = sp2_df,
  sp3_sample_celltype = sp3_df
)

saveRDS(
  source_data,
  file.path(source_dir, "IL1B_dotplot_source_data.rds")
)

# Session information----
writeLines(
  capture.output(sessionInfo()),
  file.path(source_dir, "sessionInfo.txt")
)
