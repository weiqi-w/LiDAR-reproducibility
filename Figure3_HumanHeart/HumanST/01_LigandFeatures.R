# Visualize IL1B diffusion, spatial signaling features, and fibroblast exposure-response coupling.

library(ggplot2)
library(patchwork)

output_dir <- "HumanST/2_LiDAR/Plot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Load required packages ----
library(Seurat)
library(dplyr)
library(qs)
library(data.table)

# Load LiDAR data----
lidardata = qread("HumanST/2_LiDAR/lidardata_thres_10.qs")
seu_anno <- qread("HumanST/1_Preprocess/anno_ACH0011.qs")
stopifnot(identical(as.character(lidardata@cellname), colnames(seu_anno)))

# Plot ligand diffusion for one ligand----
ligand_name = "IL1B"
bin = 100
thres = 10
one_ligand_diff <- get_ligand_diff(lidardata, ligand_list = c(ligand_name))

p_diff = plot_one_ligand_diff(
  ligand_name = ligand_name,
  ki = one_ligand_diff$ki,
  n = one_ligand_diff$n,
  r = one_ligand_diff$r,
  p = one_ligand_diff$p.value,
  bin = bin, thres = thres + 1
)+
  geom_line(size = 1, color = "#1f78b4") +   # Adjust the color for the ligand type.
  NoLegend() +
  labs(title = paste0(ligand_name),
       y = "Diffusion", x = "Distance (µm)")
write.csv(p_diff$data, paste0("HumanST/2_LiDAR/Plot/ligand_", ligand_name, "_diffusion.csv"))

ggsave(filename = paste0("HumanST/2_LiDAR/Plot/ligand_", ligand_name, "_diffusion.pdf"),
       plot = p_diff, width = 5, height = 3.5, units = "in")
# Get cell positions----
cell_positions <- get_cell_positions(lidardata)
stopifnot("cell" %in% colnames(cell_positions))
cell_positions <- align_spot_rows(as.data.frame(cell_positions), colnames(seu_anno), "LiDAR coordinates")
write.csv(cbind(spot_id = colnames(seu_anno), as.data.frame(cell_positions)), "HumanST/2_LiDAR/cell_positions.csv")

#p11_Plot ligand expression----
one_ligand_exp <- get_ligand_exp(lidardata, ligand_list = c(ligand_name))
one_ligand_exp <- align_spatial_feature(one_ligand_exp, colnames(seu_anno))
p_exp <- plot_one_ligand_feature(one_ligand_exp, cell_positions, plot_scale = TRUE, point_size = 0.8) +

  scale_color_gradient2(low = "grey96", mid = "grey96", high = "#4879A6", midpoint = 0) +
  labs( color = "Exp") +
  coord_fixed(ratio = 1.2)
write.csv(p_exp$data, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandexp.csv"))
ggsave(plot = p_exp, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandexp.pdf"), width = 4, height = 4)
ggsave(plot = p_exp+NoLegend(), paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandexp_nolegend.pdf"), width = 4, height = 4)

#p12_Plot ligand concentration----
one_ligand_conc <- get_ligand_conc(lidardata, ligand_list = c(ligand_name))
one_ligand_conc <- align_spatial_feature(one_ligand_conc, colnames(seu_anno))
p_conc <- plot_one_ligand_feature(one_ligand_conc, cell_positions, plot_scale = TRUE, point_size = 0.8) +
  scale_color_gradient2(low = "grey96", mid = "grey96", high = "#6693BC", midpoint = 0) +

  labs(color = "Conc") +
  coord_fixed(ratio = 1.2)

write.csv(p_conc$data, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandconc.csv"))
ggsave(plot = p_conc, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandconc.pdf"), width = 4, height = 4)
ggsave(plot = p_conc+NoLegend(), paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandconc_nolegend.pdf"), width = 4, height = 4)

#p13_Plot ligand activity----
one_ligand_act <- scale(get_ligand_act(lidardata, ligand_list = c(ligand_name)))
one_ligand_act <- align_spatial_feature(one_ligand_act, colnames(seu_anno))
p_act <- plot_one_ligand_feature(one_ligand_act, cell_positions, plot_scale = TRUE, point_size = 0.8) +
  scale_color_gradient2(low = "grey80", mid = "white", high = "#6DB5A4", midpoint = 0) +

  labs(color = "Act") +
  coord_fixed(ratio = 1.2)

write.csv(p_act$data, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandact.csv"))
ggsave(plot = p_act, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandact.pdf"), width = 4, height = 4)
ggsave(plot = p_act+NoLegend(), paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandact_nolegned.pdf"), width = 4, height = 4)

# Scatter plot: concentration vs activity----
cor_df <- data.frame(
  spot_id = colnames(seu_anno),
  concentration = as.vector(one_ligand_conc),
  activity = as.vector(one_ligand_act)
)

#p17_concentration vs activity----
stopifnot(nrow(cor_df) == ncol(seu_anno))
cor_df <- cor_df[seu_anno$celltype_noprolif == "Fib", , drop = FALSE]

cor_df2 <- cor_df %>%
  mutate(
    concentration_bin = ntile(concentration, 8),   # Eight equal-sized groups.
    concentration_bin = factor(concentration_bin,
                               levels = 1:8)
  )

p_cor <- ggplot(cor_df2, aes(x = concentration_bin, y = activity)) +

  geom_boxplot(
    aes(color = as.numeric(concentration_bin)),
    fill = NA,
    outlier.shape = NA,
    width = 0.6
  ) +

  geom_jitter(
    aes(color = as.numeric(concentration_bin)),
    width = 0.15,
    size = 0.6,
    alpha = 0.5

  ) +

  geom_smooth(
    aes(x = as.numeric(concentration_bin)),
    method = "loess",
    se = FALSE,
    color = "#6693BC",
    size = 1
  ) +

  scale_color_gradient(
    low = "grey80",
    high = "#67A0B4"
  ) +

  labs(
    x = "Ligand Conc",
    y = "Ligand Activity",
    color = "Conc"
  ) +

  theme_Lidar1()+
  coord_fixed(ratio = 1.4)

write.csv(p_cor$data, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_cor.csv"))
ggsave(plot = p_cor, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_cor.pdf"), width = 4, height = 4)
ggsave(plot = p_cor+NoLegend(), paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_cor_nolegend.pdf"), width = 4, height = 4)

#p14_Plot ligand receiver score----
one_ligand_receiver <- log10(lidardata@Lidarscore@aggregated_score[,"IL1B"] + 1)
one_ligand_receiver <- align_spatial_feature(one_ligand_receiver, colnames(seu_anno))
p_rec <- plot_one_ligand_feature(one_ligand_receiver, cell_positions, plot_scale = TRUE, point_size = 0.8) +
  scale_color_gradient2(low = "grey99", mid = "#F4CAB4", high = "#922935", midpoint = 1) +
  labs( color = "Rec") +
  coord_fixed(ratio = 1.2)

write.csv(p_rec$data, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandrec.csv"))
ggsave(plot = p_rec, paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandrec.pdf"), width = 4, height = 4)
ggsave(plot = p_rec+NoLegend(), paste0("HumanST/2_LiDAR/Plot/", ligand_name, "_ligandrec_nolegend.pdf"), width = 4, height = 4)

# Combine all ligand feature plots----

#p15_Plot cell type spatial distribution----

coords <- seu_anno@images[["slice1"]]@coordinates
stopifnot(!anyDuplicated(rownames(coords)), setequal(rownames(coords), colnames(seu_anno)))
coords <- coords[colnames(seu_anno), , drop = FALSE]
plotdata_ct <- data.frame(
  spot_id = colnames(seu_anno),
  row = coords$imagerow,
  col = coords$imagecol,
  celltype = seu_anno$celltype_noprolif
)
color_palette <- c("Fib" = "#B75D55", "Myeloid" = "#7EA8C5")
plotdata_ct$color <- ifelse(plotdata_ct$celltype %in% names(color_palette), plotdata_ct$celltype, "Other")
p_ct <- ggplot(plotdata_ct, aes(row, col, color = color)) +
  geom_point(size = 0.8) +
  scale_color_manual(values = c(color_palette, "Other" = "grey90"), name = "CellType") +
  theme_Lidar2() +
  ggtitle("CellType") +
  coord_fixed(1.2)+
  guides(
    color = guide_legend(
      override.aes = list(size = 4)
    ))
write.csv(p_ct$data, paste0("HumanST/2_LiDAR/Plot/", "Celltype.csv"))
ggsave(plot = p_ct, "HumanST/2_LiDAR/Plot/Celltype.pdf", width = 4, height = 4)
ggsave(plot = p_ct+NoLegend(), "HumanST/2_LiDAR/Plot/Celltype_nolegend.pdf", width = 4, height = 4)

#p16_Plot receiver score with cell type----
custom_palette <- colorRampPalette(c("#E4E3E2", "#DDA694", "#922935"))
plotdata_ct_rec <- plotdata_ct %>%
  mutate(color = case_when(
    celltype == "Myeloid" ~ "#7EA8C5",
    celltype == "Other" ~ "grey90",
    celltype == "Fib" ~ custom_palette(100)[as.numeric(cut(one_ligand_receiver, breaks = 100))],
    TRUE ~ "grey90"
  ))
p_ct_rec <- ggplot(plotdata_ct_rec, aes(row, col, color = color)) +
  geom_point(size = 0.8) +
  scale_color_identity() +
  theme_Lidar2() +
  ggtitle("CellType_rec") +
  coord_fixed(1.2)
write.csv(p_ct_rec$data, paste0("HumanST/2_LiDAR/Plot/", "Celltype_receiverscore.csv"))
ggsave(plot = p_ct_rec, "HumanST/2_LiDAR/Plot/Celltype_receiverscore.pdf", width = 4, height = 4)
ggsave(plot = p_ct_rec+NoLegend(), "HumanST/2_LiDAR/Plot/Celltype_receiverscore_nolegend.pdf", width = 4, height = 4)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanST_01_LigandFeatures_sessionInfo.txt"))
