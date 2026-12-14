# Plot-only entry point. No Seurat object, fit object or LiDAR calculation required.
source("00_Functions.R")
suppressPackageStartupMessages({library(patchwork); library(ComplexUpset); library(ComplexHeatmap)})
set.seed(123L)
output_dir <- "Plot"
umap_df <- read_table("UMAP_plot_data.csv",c("cell","cluster","UMAP1","UMAP2"))
spatial_df <- read_table("Spatial_plot_data.csv",c("cell","cluster","spatial_x","spatial_y"))
stopifnot(!anyDuplicated(umap_df$cell),!anyDuplicated(spatial_df$cell),setequal(umap_df$cell,spatial_df$cell))
palette <- read_table("cluster_colors.csv",c("cluster","color"))
stopifnot(!anyDuplicated(palette$cluster),setequal(as.character(palette$cluster),as.character(umap_df$cluster)))
cluster_color <- setNames(palette$color,as.character(palette$cluster))
umap_df$cluster <- factor(umap_df$cluster,levels=names(cluster_color))
spatial_df$cluster <- factor(spatial_df$cluster,levels=names(cluster_color))
p1 <- ggplot(
  umap_df,
  aes(
    x = UMAP1,
    y = UMAP2,
    color = cluster
  )
) +
  geom_point(
    size = 0.8
  ) +
  scale_color_manual(
    values = cluster_color
  ) +
  labs(
    x = "UMAP1",
    y = "UMAP2",
    color = "Cluster"
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 4)
    )
  ) +
  theme_Lidar2(
    border = TRUE,
    ratio = 1,
    legend_position = "right"
  )


# Plot spatial coordinates ----
# Compute spatial range ----
xmin <- min(spatial_df$spatial_x, na.rm = TRUE)
ymin <- min(spatial_df$spatial_y, na.rm = TRUE)

# Plot spatial ----
p2 <- ggplot(
  spatial_df,
  aes(
    x = spatial_x,
    y = spatial_y,
    color = cluster
  )
) +
  geom_point(size = 0.8) +
  scale_color_manual(
    values = cluster_color
  ) +
  labs(
    x = "Spatial X",
    y = "Spatial Y",
    color = "Cluster"
  ) +

# Add scale bar (500 units) ----
  annotate(
    "segment",
    x = xmin + 50,
    xend = xmin + 550,
    y = ymin + 50,
    yend = ymin + 50,
    linewidth = 1.2,
    colour = "black"
  ) +

  guides(
    color = guide_legend(
      override.aes = list(size = 4)
    )
  ) +
  theme_Lidar2(
    border = TRUE,
    ratio = 1,
    legend_position = "right"
  )


p2 <- p2 + coord_fixed()

# Save plots as PDF ----
# Save UMAP plot ----
ggsave(
  file.path(output_dir,"UMAP_plot.pdf"),
  plot = p1,
  width = 6,
  height = 6
)

# Save spatial plot ----
ggsave(
  file.path(output_dir, "Spatial_plot.pdf"),
  plot = p2,
  width = 6,
  height = 6
)


# Top 50 ligand-type profiles.
curve_df <- read_table("Diffusion curve by Type.csv", c("Ligand","Type","Distance","Diffusion"))
ggsave(file.path(output_dir,"Diffusion by Type_bin10_thres50.pdf"), plot_quantile_box(curve_df,n_bins=20),width=8,height=4.5)
# Reconstruct spatial panels from cell-level features. Keep original colors and sizes.
cd28 <- read_table("CD28_spatial_features.csv",c("cell","x","y","exposure","activity_z","expression","receptor_exp","aggregate_score"))
spatial_panel <- function(field, scale_layer, label, bar=TRUE) {
  p <- ggplot(cd28,aes(x=x,y=y,color=.data[[field]])) + geom_point(size=0.8) +
    scale_layer + labs(title="CD28",color=label,x=NULL,y=NULL) + theme_Lidar1() + coord_fixed()
  if (bar) {
    xmin <- min(cd28$x); ymin <- min(cd28$y)
    p <- p + annotate("segment",x=xmin+50,xend=xmin+550,y=ymin+50,yend=ymin+50,linewidth=1.2,colour="black")
  }
  p
}
panels <- list(
  conc=spatial_panel("exposure",scale_color_viridis_c(option="F",direction=-1,begin=.1,end=1),"Conc"),
  activity=spatial_panel("activity_z",scale_color_gradientn(colors=colorRampPalette(c("navy","white","firebrick3"))(100)),"Act",FALSE),
  expression=spatial_panel("expression",scale_color_viridis_c(option="G",direction=-1,begin=.3,end=1),"Exp"),
  receptor=spatial_panel("receptor_exp",scale_color_viridis_c(option="D",direction=-1,begin=0,end=.95),"Exp"),
  lidar=spatial_panel("aggregate_score",scale_color_viridis_c(option="A",direction=-1,begin=0,end=1),"Lidar"))
for (nm in names(panels)) ggsave(file.path(output_dir,paste0("ligand_CD28_",nm,".pdf")),panels[[nm]],width=4,height=4)
curve <- read_table("CD28_diffusion_curve.csv",c("Distance","Diffusion"))
p <- ggplot(curve,aes(Distance,Diffusion))+geom_line(linewidth=1,color="#6a3d9a")+theme_Lidar1()+labs(title="CD28",y="Diffusion",x="Distance (µm)")
ggsave(file.path(output_dir,"ligand_CD28_diffusion.pdf"),p,width=6,height=4)
# Exposure--response coupling: use the stored receptor-positive bins, not new bins.
cor_df_all <- read_table("CD28_LTA_exposure_activity_coupling.csv",c("ligand","exposure","activity","exposure_bin"))
ligand_colors <- list(CD28="#6a3d9a",LTA="#1f78b4")
p_cor_list <- list()
for (ligand_name in names(ligand_colors)) {
  cor_df <- cor_df_all[cor_df_all$ligand==ligand_name,,drop=FALSE]
  cor_df$exposure_bin <- factor(cor_df$exposure_bin,levels=1:8)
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


p_cor <- p_cor_CD28 + p_cor_LTA

ggsave(
  file.path(output_dir, "CD28_LTA_exposure_activity_coupling.pdf"),
  p_cor,
  width = 10,
  height = 6,
  units = "in"
)


# UpSet plots with explicit original setting order.
plot_upset <- function(name,settings) {
  cols <- paste(settings$bin,settings$n_bins,sep="_")
  df <- read_table(paste0("upset_",name,".csv"),cols)
  df <- df[,cols,drop=FALSE]
  df[] <- lapply(df,function(v) {stopifnot(all(v %in% c(0,1,FALSE,TRUE))); as.logical(v)})
  p <- ComplexUpset::upset(df,intersect=cols) & theme_classic(base_size=14) & theme(axis.text.x=element_text(angle=45,hjust=1))
  ggsave(file.path(output_dir,paste0("upset_",name,".pdf")),p,width=8.5,height=6)
}
plot_upset("acrossrange",range_settings); plot_upset("acrossbin",bin_settings)
plot_sensitivity <- function(ligand,name,settings,color,across_range) {
  df <- read_table(paste0("Diffusion_",ligand,"_",name,".csv"),c("Distance","Diffusion","bin","thres"))
  lev <- if(across_range) as.character(settings$bin*settings$n_bins) else paste(settings$bin,settings$n_bins,sep="_")
  df$bin_thres <- factor(if(across_range) as.character(df$bin*df$thres) else paste(df$bin,df$thres,sep="_"),levels=lev)
  lines <- if(across_range) expand.grid(x=settings$bin*settings$n_bins,bin_thres=lev) else bind_rows(lapply(seq_len(nrow(settings)),function(i) data.frame(bin_thres=lev[i],x=seq(settings$bin[i],settings$bin[i]*settings$n_bins[i],by=settings$bin[i]))))
  lines$bin_thres <- factor(lines$bin_thres,levels=lev)
  p <- ggplot(df,aes(Distance,Diffusion))+geom_line(linewidth=1,color=color)+theme_Lidar1()+labs(title=ligand,y="Diffusion",x="Distance (µm)")+
    facet_wrap(~bin_thres,ncol=1,scales="free_y")+theme(strip.text=element_blank(),strip.background=element_blank(),axis.text.x=element_text(angle=45,hjust=1))+
    geom_vline(data=lines,aes(xintercept=x),color=color,linetype="dashed",linewidth=.3,show.legend=FALSE)+scale_x_continuous(breaks=seq(0,1000,100))+theme(legend.position="none")
  ggsave(file.path(output_dir,paste0("Diffusion_",ligand,"_",name,".pdf")),p,width=5,height=8)
}
# Plot both sensitivity analyses for CD28 and LTA.

sensitivity_colors <- c(
  CD28 = "#6a3d9a",
  LTA = "#1f78b4"
)

for (ligand in names(sensitivity_colors)) {
  
  plot_sensitivity(
    ligand, "acrossrange",
    range_settings,
    sensitivity_colors[[ligand]],
    TRUE
  )
  
  plot_sensitivity(
    ligand, "acrossbin",
    bin_settings,
    sensitivity_colors[[ligand]],
    FALSE
  )
}
cols <- paste(bin_settings$bin,bin_settings$n_bins,sep="_")
h <- read_table("Heatmap_diffusion_acrossbin.csv",c("setting",cols))
stopifnot(!anyDuplicated(h$setting),setequal(h$setting,cols))
mean_cor <- as.matrix(h[match(cols,h$setting),cols,drop=FALSE]); rownames(mean_cor) <- cols
stopifnot(all(is.finite(mean_cor)))
lo <- min(mean_cor); hi <- max(mean_cor); if(lo==hi) lo <- hi-1e-6
col_fun <- circlize::colorRamp2(seq(lo,hi,length.out=100),viridisLite::viridis(100,option="G",direction=-1,begin=.7,end=1))
ph <- ComplexHeatmap::Heatmap(mean_cor,name="Correlation",col=col_fun,cluster_rows=FALSE,cluster_columns=FALSE,
 row_names_gp=grid::gpar(fontsize=14),column_names_gp=grid::gpar(fontsize=14),
 heatmap_legend_param=list(title_gp=grid::gpar(fontsize=14),labels_gp=grid::gpar(fontsize=14)),rect_gp=grid::gpar(col="white"),
 cell_fun=function(j,i,x,y,w,h,fill) grid::grid.text(sprintf("%.2f",mean_cor[i,j]),x,y,gp=grid::gpar(fontsize=14)))
pdf(file.path(output_dir,"Heatmap_diffusion_acrossbin.pdf"),width=6,height=4); ComplexHeatmap::draw(ph); dev.off()
record_session("07_Plot")
