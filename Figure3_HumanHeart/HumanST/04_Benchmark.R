# Compare original and imputed method scores, spatial maps, and distance associations.

library(ggplot2)

output_dir <- "HumanST/3_Benchmark/Plot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Load required packages ----
library(Seurat)
library(dplyr)
library(qs)
library(data.table)

#p5_Plot correlation between methods ----
library(corrplot)
library(RColorBrewer)
seu_anno <- qread("HumanST/1_Preprocess/anno_ACH0011.qs")
all_results <- read_benchmark("HumanST/3_Benchmark/all_result.csv", colnames(seu_anno))
all_results_imp <- read_benchmark("HumanST/3_Benchmark/all_result_imp.csv", colnames(seu_anno))
stopifnot(identical(names(all_results), names(all_results_imp)))

## Function to plot correlation ----
plot_correlation <- function(df, title = "Correlation Plot") {
  # Select numeric columns (exclude "Cell") ----
  num_data <- df[, setdiff(colnames(df), "Cell")]
  num_data <- as.data.frame(sapply(num_data, as.numeric))

  # Compute Spearman correlation ----
  cor_mat <- cor(num_data, use = "pairwise.complete.obs", method = "spearman")

  # Define color palette ----

  col  = colorRampPalette(c("grey","white", "#83A3C3"))(50)
  # Draw correlation plot ----
  corrplot(cor_mat, method = "color", col = col, type = "full",
           tl.col = "black",        # axis label color
           addCoef.col = "black",   # correlation numbers color
           tl.cex = 1,              # axis label font size
           number.cex = 0.8,        # correlation number font size
           mar = c(0.2, 0.2, 0, 0),
           title = title)
}

# Save plots to PDF ----
pdf("HumanST/3_Benchmark/Plot/corplot_imp_noimp.pdf", width = 5, height = 5)

## Plot for all_results_imp ----
plot_correlation(all_results_imp, title = "Correlation - all_results_imp")

## Plot for all_results ----
plot_correlation(all_results, title = "Correlation - all_results")

dev.off()

write.csv(all_results, "HumanST/3_Benchmark/Plot/corplot_noimp.csv")
write.csv(all_results_imp, "HumanST/3_Benchmark/Plot/corplot_imp.csv")

# Load LiDAR data----
cell_positions = read.csv("HumanST/2_LiDAR/cell_positions.csv")
plotdata_ct = read.csv("HumanST/2_LiDAR/Plot/Celltype.csv")
cell_positions <- align_spot_rows(cell_positions, colnames(seu_anno), "cell_positions.csv")
plotdata_ct <- align_spot_rows(plotdata_ct, colnames(seu_anno), "Celltype.csv")
# Drop the exported row index and barcode before passing coordinates to the plot helper.
cell_positions <- cell_positions[, !names(cell_positions) %in% c("X", "spot_id"), drop = FALSE]

dirs <- c("score", "ct_score", "score_dis",
          "score_imp", "ct_score_imp", "score_dis_imp")

lapply(dirs, function(d) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
})

for (i in colnames(all_results)){
  one_ligand_receiver = all_results %>% pull(i)
  p_rec <- plot_one_ligand_feature(one_ligand_receiver, cell_positions, plot_scale = TRUE, point_size = 0.8) +
    scale_color_gradient2(low = "#E4E3E2", mid = "#E4E3E2", high = "#922935") +
    labs( color = "Rec") +
    coord_fixed(ratio = 1.2)
  p_rec
  write.csv(p_rec$data, paste0("HumanST/3_Benchmark/Plot/score/", i, "_score.csv"))
  ggsave(plot = p_rec, paste0("HumanST/3_Benchmark/Plot/score/", i, "_score.pdf"), width = 4, height = 4)
  ggsave(plot = p_rec+NoLegend(), paste0("HumanST/3_Benchmark/Plot/score/", i, "_score_nolegend.pdf"), width = 4, height = 4)

  custom_palette <- colorRampPalette(c("#E4E3E2", "#DDA694", "#922935"))
  plotdata_ct_rec <- plotdata_ct %>%
    mutate(color = case_when(
      celltype == "Myeloid" ~ "#7EA8C5",
      celltype == "Other" ~ "white",
      celltype == "Fib" ~ custom_palette(100)[as.numeric(cut(one_ligand_receiver, breaks = 100))],
      TRUE ~ "white"
    ))
  p_ct_rec <- ggplot(plotdata_ct_rec, aes(row, col, color = color)) +
    geom_point(size = 0.8) +
    scale_color_identity() +
    theme_Lidar2() +
    ggtitle("CellType_rec") +
    coord_fixed(1.2)
  p_ct_rec
  write.csv(p_ct_rec$data, paste0("HumanST/3_Benchmark/Plot/ct_score/", i, "_ct_score.csv"))
  ggsave(plot = p_ct_rec, paste0("HumanST/3_Benchmark/Plot/ct_score/", i, "_ct_score.pdf"), width = 4, height = 4)
  ggsave(plot = p_ct_rec+NoLegend(), paste0("HumanST/3_Benchmark/Plot/ct_score/", i, "_ct_score_nolegend.pdf"), width = 4, height = 4)

  cordata <- data.frame(
    receiver_score = log10(one_ligand_receiver+1),
    distance = seu_anno$avg_crossgroup_dist3
  )
  cordata <- cordata[complete.cases(cordata),]
  cor_test_result <- cor.test(cordata$receiver_score, cordata$distance, method = "sp")
  cor_title <- sprintf("Sp r = %.2f p = %.3f", cor_test_result$estimate, cor_test_result$p.value)

  #p18_Scatter plot: receiver score vs distance----
  p_dis = ggplot(cordata, aes(x = distance, y = receiver_score)) +
    geom_point(size = 0.4, alpha = 0.3) +
    geom_density_2d_filled(
      alpha = 0.9,
      contour_var = "ndensity",
      h = c(MASS::bandwidth.nrd(cordata$distance),
            max(MASS::bandwidth.nrd(cordata$receiver_score), 0.1))
    ) +
    scale_fill_manual(
      values = colorRampPalette(c("grey96", "#65000C"))(10),
      guide = guide_legend(override.aes = list(alpha = 0.7))
    ) +
    theme_Lidar1() +

    NoLegend()+
    labs(x = "Distance to myeloid cells", y = "log10 (Score + 1)", title = cor_title) +
    theme(plot.title = element_text(size = 14, hjust = 0.5, vjust = 3))

  p_dis

  write.csv(p_dis$data, paste0("HumanST/3_Benchmark/Plot/score_dis/", i, "_receiverscore_distance.csv"))
  ggsave(plot = p_dis, paste0("HumanST/3_Benchmark/Plot/score_dis/", i, "_receiverscore_distance.pdf"), width = 4, height = 4)

  one_ligand_receiver = all_results_imp %>% pull(i)
  p_rec <- plot_one_ligand_feature(one_ligand_receiver, cell_positions, plot_scale = TRUE, point_size = 0.8) +
    scale_color_gradient2(low = "#E4E3E2", mid = "#E4E3E2", high = "#922935") +
    labs( color = "Rec") +
    coord_fixed(ratio = 1.2)
  p_rec
  write.csv(p_rec$data, paste0("HumanST/3_Benchmark/Plot/score_imp/", i, "_score.csv"))
  ggsave(plot = p_rec, paste0("HumanST/3_Benchmark/Plot/score_imp/", i, "_score.pdf"), width = 4, height = 4)
  ggsave(plot = p_rec+NoLegend(), paste0("HumanST/3_Benchmark/Plot/score_imp/", i, "_score_nolegend.pdf"), width = 4, height = 4)

  custom_palette <- colorRampPalette(c("#E4E3E2", "#DDA694", "#922935"))
  plotdata_ct_rec <- plotdata_ct %>%
    mutate(color = case_when(
      celltype == "Myeloid" ~ "#7EA8C5",
      celltype == "Other" ~ "white",
      celltype == "Fib" ~ custom_palette(100)[as.numeric(cut(one_ligand_receiver, breaks = 100))],
      TRUE ~ "white"
    ))
  p_ct_rec <- ggplot(plotdata_ct_rec, aes(row, col, color = color)) +
    geom_point(size = 0.8) +
    scale_color_identity() +
    theme_Lidar2() +
    ggtitle("CellType_rec") +
    coord_fixed(1.2)
  p_ct_rec
  write.csv(p_ct_rec$data, paste0("HumanST/3_Benchmark/Plot/ct_score_imp/", i, "_ct_score.csv"))
  ggsave(plot = p_ct_rec, paste0("HumanST/3_Benchmark/Plot/ct_score_imp/", i, "_ct_score.pdf"), width = 4, height = 4)
  ggsave(plot = p_ct_rec+NoLegend(), paste0("HumanST/3_Benchmark/Plot/ct_score_imp/", i, "_ct_score_nolegend.pdf"), width = 4, height = 4)

  cordata <- data.frame(
    receiver_score = log10(one_ligand_receiver+1),
    distance = seu_anno$avg_crossgroup_dist3
  )
  cordata <- cordata[complete.cases(cordata),]
  cor_test_result <- cor.test(cordata$receiver_score, cordata$distance, method = "sp")
  cor_title <- sprintf("Sp r = %.2f p = %.3f", cor_test_result$estimate, cor_test_result$p.value)

  #Scatter plot: receiver score vs distance----
  p_dis = ggplot(cordata, aes(x = distance, y = receiver_score)) +
    geom_point(size = 0.4, alpha = 0.3) +
    geom_density_2d_filled(
      alpha = 0.9,
      contour_var = "ndensity",
      h = c(MASS::bandwidth.nrd(cordata$distance),
            max(MASS::bandwidth.nrd(cordata$receiver_score), 0.1))
    ) +
    scale_fill_manual(
      values = colorRampPalette(c("grey96", "#65000C"))(10),
      guide = guide_legend(override.aes = list(alpha = 0.7))
    ) +
    theme_Lidar1() +

    NoLegend()+
    labs(x = "Distance to myeloid cells", y = "log10 (Score + 1)", title = cor_title) +
    theme(plot.title = element_text(size = 14, hjust = 0.5, vjust = 3))

  p_dis

  write.csv(p_dis$data, paste0("HumanST/3_Benchmark/Plot/score_dis_imp/", i, "_receiverscore_distance.csv"))
  ggsave(plot = p_dis, paste0("HumanST/3_Benchmark/Plot/score_dis_imp/", i, "_receiverscore_distance.pdf"), width = 4, height = 4)
}

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanST_04_Benchmark_sessionInfo.txt"))
