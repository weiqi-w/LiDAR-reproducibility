# Relate IL1B scores to myeloid proximity and characterize fibroblast groups by DEG and GSEA.

library(Seurat)
library(dplyr)
library(qs)
library(ggplot2)

dir.create("HumanST/2_LiDAR/Plot", recursive = TRUE, showWarnings = FALSE)

fibroblast_input <- read_fibroblast_data()
seu_anno <- fibroblast_input$seu
cordata <- fibroblast_input$data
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
  coord_fixed(ratio = 1.4)+
  labs(x = "Distance to myeloid cells", y = "Score", title = cor_title) +
  NoLegend()

write.csv(p_dis$data, "HumanST/2_LiDAR/Plot/receiverscore_distance.csv", row.names = FALSE)
ggsave(plot = p_dis, "HumanST/2_LiDAR/Plot/receiverscore_distance.pdf", width = 4, height = 4)
ggsave(plot = p_dis+NoLegend(), "HumanST/2_LiDAR/Plot/receiverscore_distance_nolegend.pdf", width = 4, height = 4)

# Read the saved fibroblast group assignments.
groups <- read.csv("HumanST/2_LiDAR/fibroblast_groups.csv", stringsAsFactors = FALSE)
stopifnot(!anyNA(groups$spot_id), !anyDuplicated(groups$spot_id),
          setequal(groups$spot_id, cordata$spot_id))
groups <- groups[match(cordata$spot_id, groups$spot_id), , drop = FALSE]
stopifnot(isTRUE(all.equal(cordata$receiver_score, groups$receiver_score)),
          isTRUE(all.equal(cordata$distance, groups$distance)))
cordata$cluster <- factor(groups$cluster, levels = c(1, 2))
stopifnot(!anyNA(cordata$cluster), length(unique(cordata$cluster)) == 2L)
seu_anno$fib2group <- 0L
seu_anno$fib2group[match(cordata$spot_id, colnames(seu_anno))] <- as.integer(as.character(cordata$cluster))

# Scatter plot with cluster----
p_dis_clu <- ggplot(cordata, aes(x = distance, y = receiver_score)) +
  geom_point(size = 0.3, alpha = 1, aes(color = cluster)) +
  geom_density_2d_filled(
    alpha = 0.8,
    contour_var = "ndensity",
    h = c(MASS::bandwidth.nrd(cordata$distance),
          max(MASS::bandwidth.nrd(cordata$receiver_score), 0.1))
  ) +
  scale_fill_manual(
    values = colorRampPalette(c("grey96", "#65000C"))(10),
    guide = guide_legend(override.aes = list(alpha = 0.7))
  ) +
  geom_point(size = 0.1, alpha = 1, aes(color = cluster)) +
  scale_color_manual(values = c("2" = "#65000C", "1" = "grey50")) +
  theme_Lidar1() +
  labs(x = "Distance to myeloid cells", y = "Score", title = cor_title)


write.csv(p_dis_clu$data, paste0("HumanST/2_LiDAR/Plot/", "distance_cluster.csv"))
ggsave(plot = p_dis_clu, "HumanST/2_LiDAR/Plot/distance_cluster.pdf", width = 4, height = 4)
ggsave(plot = p_dis_clu+NoLegend(), "HumanST/2_LiDAR/Plot/distance_cluster_nolegend.pdf", width = 4.2, height = 4)

# Plot fibroblast groups spatial distribution----
coords <- seu_anno@images[["slice1"]]@coordinates
stopifnot(!anyDuplicated(rownames(coords)), setequal(rownames(coords), colnames(seu_anno)))
coords <- coords[colnames(seu_anno), , drop = FALSE]
plotdata_fib <- data.frame(
  spot_id = colnames(seu_anno),
  row = coords$imagerow,
  col = coords$imagecol,
  celltype = seu_anno$celltype_noprolif,
  fib2group = seu_anno$fib2group
)

plotdata_ct_fib <- plotdata_fib %>%
  mutate(color = case_when(
    celltype == "Myeloid" ~ "#7EA8C5",
    celltype == "Other" ~ "grey90",
    celltype == "Fib" & fib2group == "2" ~ "#B75D55",
    celltype == "Fib" & fib2group == "1"  ~ "#DDA694",
    TRUE ~ "grey90"
  ))
p_ct_fib <- ggplot(plotdata_ct_fib, aes(row, col, color = color)) +
  geom_point(size = 0.8) +
  scale_color_identity() +
  theme_Lidar2() +
  ggtitle("CellType_fib") +
  coord_fixed(1.2)
write.csv(p_ct_fib$data, paste0("HumanST/2_LiDAR/Plot/", "cluster_spatial.csv"))
ggsave(plot = p_ct_fib, "HumanST/2_LiDAR/Plot/cluster_spatial.pdf", width = 4, height = 4)
ggsave(plot = p_ct_fib+NoLegend(), "HumanST/2_LiDAR/Plot/cluster_spatial_nolegend.pdf", width = 4, height = 4)

#p3_GSEA_table----
library(fgsea)

# Differential expression between Fib2 groups----
Idents(seu_anno) <- seu_anno$fib2group
expression_assay <- DefaultAssay(seu_anno)
message("Differential expression assay: ", expression_assay)
fib2group_deg <- FindMarkers(seu_anno, assay = expression_assay, ident.1 = "2", ident.2 = "1", logfc.threshold = 0, min.pct = 0)
write.csv(fib2group_deg, "HumanST/2_LiDAR/fib2group_deg.csv")

fib2group_deg = read.csv("HumanST/2_LiDAR/fib2group_deg.csv")
# Remove NA and duplicates----
fib2group_deg <- fib2group_deg %>%
  filter(!is.na(avg_log2FC)) %>%
  distinct()

# Construct named vector for GSEA----
gene_list <- fib2group_deg$avg_log2FC

names(gene_list) <- fib2group_deg$X
gene_list <- sort(gene_list, decreasing = TRUE)

library(msigdbr)
# Get gene sets for human, GO BP----
h_df <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")
h_df$gs_name <- gsub('GOBP_', '', h_df$gs_name)
h_df$gs_name <- tolower(h_df$gs_name)
h_df$gs_name <- gsub('_', ' ', h_df$gs_name)
gene_sets <- h_df %>% split(x = .$gene_symbol, f = .$gs_name)

set.seed(123)
gsea_res <- fgsea(pathways = gene_sets, stats = gene_list)

# Sort GSEA results----
qsave(gsea_res, "HumanST/2_LiDAR/gsea_res.qs")
gsea_res <- gsea_res %>% arrange(desc(NES))
top5 <- gsea_res %>% slice_head(n = 5)
bottom5 <- gsea_res %>% slice_tail(n = 5)
selected_paths <- bind_rows(top5, bottom5)

# Plot GSEA table----
p_gsea = plotGseaTable(
  gene_sets[match(selected_paths$pathway, names(gene_sets))],
  gene_list, gsea_res, gseaParam = 0.5,
  c(5, 2, 0.8, 0, 1.2)
)
plotdata_gsea = list(gene_sets = gene_sets,
                     gene_list = gene_list,
                     gsea_res = gsea_res)

ggsave("HumanST/2_LiDAR/Plot/GSEA_table.pdf", plot = p_gsea, height = 3, width = 8)


qs::qsave(plotdata_gsea, "HumanST/2_LiDAR/Plot/GSEA_table_sourcedata.qs")
writeLines(capture.output(sessionInfo()), "HumanST/2_LiDAR/Plot/fibroblast_figures_sessionInfo.txt")
