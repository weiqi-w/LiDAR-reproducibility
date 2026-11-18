# Score the spatial fibroblast signature in single-nucleus fibroblasts by region and time.

library(LiDAR)

library(Seurat)
library(qs)
library(ggplot2)
library(dplyr)

output_dir <- "HumanSC/1_Preprocess/Plot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fib2group_deg = read.csv("HumanST/2_LiDAR/fib2group_deg.csv")
fib2_marker = fib2group_deg %>%
  filter(p_val_adj < 0.001 & avg_log2FC > 1) %>%
  arrange(-avg_log2FC) %>%

  top_n(10, wt = -p_val_adj)
fib2_gene = fib2_marker$X


sub_seu = qread("HumanSC/1_Preprocess/All-snRNA-Spatial_fib.qs")
expression_assay <- DefaultAssay(sub_seu)
sub_seu <- AddModuleScore(sub_seu, list(fib2_gene), assay = expression_assay, name = "Fib2_score", seed = 1)

sub_seu$Fib2_score1  = as.numeric(sub_seu$Fib2_score1)
# Prepare region-level data
df_region <- data.frame(
  score = sub_seu@meta.data$Fib2_score1,
  group = factor(
    sub_seu@meta.data$major_labl,
    levels = c("CTRL", "IZ", "BZ", "RZ", "FZ")
  )
)

reds = colorRampPalette(c("#DDA694", "#922935","#65000C", "black"))(50)

morandi_colors <- c(
  "CTRL" = "grey",
  "IZ"   = reds[30],
  "BZ"   = reds[20],
  "RZ"   = reds[10],
  "FZ"   = reds[1]
)

# Region labels
group_labels <- c(
  "CTRL" = "Control",
  "RZ"   = "Remote zone",
  "BZ"   = "Border zone",
  "IZ"   = "Ischaemic zone",
  "FZ"   = "Fibrotic zone"
)
write.csv(df_region, "HumanSC/1_Preprocess/Plot/Signature_across_regions.csv")
# Plot regional signature scores
p_region = ggplot(df_region, aes(x = group, y = score, fill = group)) +
  geom_violin(trim = TRUE, scale = "width", color = NA, alpha = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black", alpha = 0.4) +
  scale_fill_manual(values = morandi_colors, labels = group_labels) +
  scale_x_discrete(labels = group_labels) +
  theme_Lidar1(x_text_angle = TRUE) +
  NoLegend()+
  labs(x = "Region", y = "Signature score")
ggsave(plot = p_region,"HumanSC/1_Preprocess/Plot/Signature_across_regions.pdf", width = 5, height = 4.85)

df_days <- data.frame(
  score = sub_seu@meta.data$Fib2_score1,
  group = factor(sub_seu@meta.data$days.after.infarction),
  major_labl = sub_seu@meta.data$major_labl
)

df_days <- df_days %>%
  filter(major_labl %in% c("IZ"))

# Set chronological order
df_days$group <- factor(df_days$group, levels = c(2, 4, 5, 6, 11, 45))

morandi_reds <- c(
  "2"  = reds[4],
  "4"  = reds[8],
  "5"  = reds[10],
  "6"  = reds[12],
  "11" = reds[22],
  "45" = reds[40]
)

write.csv(df_days, "HumanSC/1_Preprocess/Plot/Signature_across_days.csv")
p_days = ggplot(df_days, aes(x = group, y = score, fill = group)) +
  geom_violin(trim = TRUE, scale = "width", color = NA, alpha = 0.5) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", color = "black", alpha = 0.4, size = 0.3) +
  scale_fill_manual(values = morandi_reds) +
  labs(x = "Days after infarction", y = "Signature score") +
  theme_Lidar1(x_text_angle = TRUE) +
  NoLegend()
ggsave(plot = p_days, "HumanSC/1_Preprocess/Plot/Signature_across_days.pdf", width = 5, height = 4)

qsave(sub_seu, "HumanSC/1_Preprocess/All-snRNA-Spatial_fib_scored.qs")

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanSC_02_FibroblastSignature_sessionInfo.txt"))
