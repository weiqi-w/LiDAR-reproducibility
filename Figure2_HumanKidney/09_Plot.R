# Plot only from saved CSV tables. No model, enrichment or PCA fitting.
source("00_Functions.R")
library(ggforce)
library(ComplexHeatmap)
library(circlize)
set.seed(123L)
inputs <- c("kidney_scope_hclust_segments.csv","kidney_scope_hclust_labels.csv","kidney_scope_PCA.csv","tumor_injury_scope_up_GO.csv","tumor_injury_scope_down_GO.csv","kidney_ligand_scope_heatmap_scaled.csv","kidney_ligand_scope_heatmap_annotation.csv","kidney_representative_ligand_profiles.csv","kidney_representative_ligand_group_profiles.csv","kidney_representative_ligand_scope.csv")
stopifnot(all(file.exists(file.path(source_data_dir,inputs))))
required <- list(c("x","y","xend","yend","clust","line"),c("x","y","label","Group"),c("PC1","PC2","Group"),c("Description","GeneRatio","Count","p.adjust"),c("Description","GeneRatio","Count","p.adjust"),c("Ligand",sample_info$Label),c("ID","Label","Group","Region"),c("Ligand","Group","ID","Distance","Diffusion"),c("Ligand","Group","Distance","diffusion_median","diffusion_q1","diffusion_q3"),c("Ligand","Group","scope"))
for(i in seq_along(inputs)) {
  d <- read_source(inputs[i]); missing <- setdiff(required[[i]],names(d))
  if(length(missing)) stop("Missing columns in ",inputs[i],": ",paste(missing,collapse=", "))
  if(!nrow(d)) stop("Empty plot input: ",inputs[i])
}

hcdata <- list(segments=read_source(inputs[1]),labels=read_source(inputs[2]))
pca_df <- read_source(inputs[3]); pca_df$Group <- factor(pca_df$Group,levels=group_levels)
p1 <- plot_ggdendro(
  hcdata,
  direction = "lr",
  expand.y = 1.2,
  branch.size = 0.6,
  label.size = 4.5
) +
  theme_void(base_size = 14)


ggsave(
  file.path(
    figure_dir,
    "kidney_scope_hclust.pdf"
  ),
  p1,
  width = 4,
  height = 4
)

p2 <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = Group
  )
) +
  geom_point(size = 3) +
  geom_mark_ellipse(
    aes(fill = Group),
    expand = 0.02,
    alpha = 0.05,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = group_colors
  ) +
  scale_fill_manual(
    values = group_colors
  ) +
  theme_test(base_size = 14) +
  ggtitle(
    "PCA of Ligand Diffusion Scope"
  )


ggsave(
  file.path(
    figure_dir,
    "kidney_scope_PCA.pdf"
  ),
  p2,
  width = 6,
  height = 4
)

plotdata_up <- read_source(inputs[4]); plotdata_down <- read_source(inputs[5])
for (nm in c("plotdata_up","plotdata_down")) {
  d <- get(nm); d$Description <- factor(d$Description,levels=rev(unique(d$Description))); assign(nm,d)
}
combined_data <- rbind(
  plotdata_up %>%
    dplyr::select(Count, p.adjust),
  plotdata_down %>%
    dplyr::select(Count, p.adjust)
)

neglog_padj <- -log2(combined_data$p.adjust)
finite_padj <- neglog_padj[is.finite(neglog_padj)]
if (!length(finite_padj)) stop("No finite GO enrichment scores to plot.")
neglog_padj_limits <- range(finite_padj)

# Plot GO enrichment----

p3 <- ggplot(
  plotdata_up,
  aes(
    x = Description,
    y = GeneRatio
  )
) +
  coord_flip() +
  geom_col(
    aes(
      fill = -log2(p.adjust)
    ),
    width = 0.6
  ) +
  geom_text(
    aes(
      y = 0,
      label = Description
    ),
    hjust = 0,
    nudge_y = 0.02,
    color = "black",
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      add = c(0.1, 0.2)
    ),
    limits = c(0, 0.8),
    breaks = seq(
      0,
      0.8,
      0.2
    )
  ) +
  scale_fill_gradient(
    low = "#E0E0E0",
    high = "#CA7B84",
    limits = neglog_padj_limits
  ) +
  labs(
    x = NULL,
    y = "GeneRatio",
    fill = "-log2(p.adjust)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line = element_line(
      linewidth = 0.5
    )
  )

p4 <- ggplot(
  plotdata_down,
  aes(
    x = Description,
    y = GeneRatio
  )
) +
  coord_flip() +
  geom_col(
    aes(
      fill = -log2(p.adjust)
    ),
    width = 0.6,
    alpha = 0.8
  ) +
  geom_text(
    aes(
      y = 0,
      label = Description
    ),
    hjust = 1,
    nudge_y = -0.02,
    color = "black",
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      add = c(0, 0.1)
    ),
    limits = c(-0.8, 0),
    breaks = seq(
      -0.8,
      0,
      0.2
    ),
    labels = c(
      0.8,
      0.6,
      0.4,
      0.2,
      0
    )
  ) +
  scale_fill_gradient(
    low = "#E0E0E0",
    high = "#1f78b4",
    limits = neglog_padj_limits
  ) +
  labs(
    x = NULL,
    y = "GeneRatio",
    fill = "-log2(p.adjust)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line = element_line(
      linewidth = 0.5
    )
  )


## Save figures----
ggsave(
  file.path(
    figure_dir,
    "tumor_injury_scope_up_GO.pdf"
  ),
  p3,
  width = 4,
  height = 4
)

ggsave(
  file.path(
    figure_dir,
    "tumor_injury_scope_down_GO.pdf"
  ),
  p4,
  width = 4,
  height = 4
)

hd <- read_source(inputs[6]); stopifnot(!anyDuplicated(hd$Ligand))
annotation_df <- read_source(inputs[7]); sample_order <- annotation_df$ID
stopifnot(identical(sample_order,sample_info$ID),identical(annotation_df$Label,sample_info$Label))
scope_heatmap_scaled <- as.matrix(hd[,annotation_df$Label,drop=FALSE]); rownames(scope_heatmap_scaled) <- hd$Ligand
# Cluster rows using their shared finite values.
row_clustering <- FALSE
if (nrow(scope_heatmap_scaled) > 1L) {
  row_dist <- dist(scope_heatmap_scaled)
  if (all(is.finite(row_dist))) {
    row_clustering <- hclust(row_dist)
  } else {
    warning("Row clustering is unavailable for the incomplete heatmap; retaining ligand order.")
  }
}

region_colors <- c(
  "cortex" = "#7A9CC6",
  "medulla" = "#D7A86E"
)

ha <- HeatmapAnnotation(
  Disease = annotation_df$Group,
  Region = annotation_df$Region,
  col = list(
    Disease = group_colors,
    Region = region_colors
  ),
  annotation_name_gp = grid::gpar(
    fontsize = 9
  ),
  simple_anno_size = grid::unit(
    3,
    "mm"
  )
)

## Plot heatmap----
col_fun <- colorRamp2(
  c(
    -2,
    0,
    2
  ),
  c(
    "#2166AC",
    "white",
    "#B2182B"
  )
)

p_heatmap <- Heatmap(
  scope_heatmap_scaled,
  name = "Z-score",
  col = col_fun,
  na_col = "grey85",
  top_annotation = ha,
  cluster_rows = row_clustering,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_rot = 45,
  row_names_gp = grid::gpar(
    fontsize = 8
  ),
  column_names_gp = grid::gpar(
    fontsize = 8
  ),
  heatmap_legend_param = list(
    title_gp = grid::gpar(
      fontsize = 9
    ),
    labels_gp = grid::gpar(
      fontsize = 8
    )
  )
)

pdf(
  file.path(
    figure_dir,
    "kidney_ligand_scope_heatmap.pdf"
  ),
  width = 7,
  height = 6
)

draw(
  p_heatmap,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()

profile_df <- read_source(inputs[8]); profile_group_df <- read_source(inputs[9]); scope_rep_df <- read_source(inputs[10])
for(nm in c("profile_df","profile_group_df","scope_rep_df")) {
 d <- get(nm); d$Group <- factor(d$Group,levels=group_levels); d$Ligand <- factor(d$Ligand,levels=representative_ligands); assign(nm,d)
}
## Plot representative profiles----
p_profile <- ggplot(
  profile_df,
  aes(
    x = Distance,
    y = Diffusion,
    group = ID,
    color = Group
  )
) +
  geom_line(
    linewidth = 0.8,
    alpha = 0.75
  ) +
  scale_color_manual(
    values = group_colors
  ) +
  facet_wrap(
    ~ Ligand,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = "Distance",
    y = "Diffusion",
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "top"
  )


p_profile_group <- ggplot(
  profile_group_df,
  aes(
    x = Distance,
    y = diffusion_median,
    color = Group,
    fill = Group
  )
) +
  geom_ribbon(
    aes(
      ymin = diffusion_q1,
      ymax = diffusion_q3
    ),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(
    linewidth = 1
  ) +
  scale_color_manual(
    values = profile_group_colors
  ) +
  scale_fill_manual(
    values = profile_group_colors
  ) +
  facet_wrap(
    ~ Ligand,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = "Distance",
    y = "Diffusion",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "top"
  )


p_scope_box <- ggplot(
  scope_rep_df,
  aes(
    x = Group,
    y = scope,
    color = Group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.8,
    alpha = 0.8
  ) +
  scale_color_manual(
    values = profile_group_colors
  ) +
  facet_wrap(
    ~ Ligand,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Signaling scope"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "none"
  )


# Export ligand profile plots and source data.
ggsave(file.path(figure_dir, "kidney_representative_ligand_profiles.pdf"),
       plot = p_profile, width = 8, height = 12)
ggsave(file.path(figure_dir, "kidney_representative_ligand_group_profiles.pdf"),
       plot = p_profile_group, width = 8, height = 12)
ggsave(file.path(figure_dir, "kidney_representative_ligand_scope.pdf"),
       plot = p_scope_box, width = 8, height = 12)

writeLines(capture.output(sessionInfo()),"logs/09_Plot_sessionInfo.txt")
