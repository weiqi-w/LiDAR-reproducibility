# All plots use Plotdata only. No Seurat or fitted LiDAR objects are read.
source("00_Functions.R")
library(tidyr); library(tibble); library(ggrepel); library(pheatmap)
library(patchwork); library(plotly); library(ggrastr); library(ggalluvial)
plot_dir <- file.path(project_dir, "Plot")
output <- function(module) {d <- file.path(plot_dir,module); dir.create(d,recursive=TRUE,showWarnings=FALSE); d}
readp <- read_table
# Draw pheatmap explicitly so sourced/non-interactive execution writes each PDF.
save_heatmap <- function(filename, width, height, ...) {
  h <- pheatmap::pheatmap(..., silent=TRUE)
  grDevices::pdf(filename, width=width, height=height)
  on.exit(grDevices::dev.off(), add=TRUE)
  grid::grid.newpage()
  grid::grid.draw(h$gtable)
  invisible(h)
}
# Format display values without rounding the input data.
label_2 <- scales::label_number(accuracy=0.01, big.mark=",")
modules <- c("MoranBenchmark","FunctionalEnrichment","AnnotationAnalysis","CCCClustering","SenderReceiver","CommunicationSankey")
requested <- strsplit(Sys.getenv("ME_MODULES",paste(modules,collapse=",")),",",fixed=TRUE)[[1]]
stopifnot(length(requested)>0,all(requested %in% modules))
if ("MoranBenchmark" %in% requested) {
# Moran comparison and dual ligand 3D panels.
figure_dir <- output("MoranBenchmark")
d <- readp("MoranBenchmark","moran_method_comparison_sourcedata.csv")
d$method <- factor(d$method,levels=benchmark_methods)
a <- readp("MoranBenchmark","moran_method_ANOVA.csv")
p <- ggplot(d,aes(method,Moran_I,fill=method))+geom_boxplot(width=.3,color="black",outlier.size=.6,alpha=.8)+scale_fill_manual(values=benchmark_colors)+coord_cartesian(ylim=c(NA,1))+labs(x=NULL,y="Moran's I",subtitle=paste0("ANOVA p = ",signif(a[["Pr(>F)"]][1],3)))+theme_test(base_size=14)+theme_Lidar1()+theme(legend.position="none",plot.title=element_text(face="bold"))
ggsave(file.path(figure_dir,"moran_method_comparison.pdf"),p,width=8,height=4.5)
for (nm in benchmark_methods) {
 d <- readp("MoranBenchmark",paste0("shh_bmp4_3D_",nm,"_sourcedata.csv"))
 res <- plot_dual_gene_3d(d,d$Shh,d$Bmp4,"Shh","Bmp4",scale_factor=if(nm %in% c("stLearn","LiDAR")) 3 else 1)
 htmlwidgets::saveWidget(res$plot,file.path(figure_dir,paste0("shh_bmp4_3D_",nm,".html")),selfcontained=TRUE)
}
d <- readp("MoranBenchmark","lidar_top10_moran_spatial_sourcedata.csv")
plots <- lapply(unique(d$ligand),function(g) {
 z <- d[d$ligand==g,,drop=FALSE]
 ggplot(z,aes(x,y,color=score))+ggrastr::geom_point_rast(size=.3,raster.dpi=600)+scale_color_gradient(low="grey95",high="#2166AC",na.value="grey90")+coord_fixed()+scale_y_reverse()+labs(title=paste0(g,"\nMoran's I = ",sprintf("%.3f",z$Moran_I[1])),color="LiDAR score")+theme_void()+theme(plot.title=element_text(hjust=.5,size=11,face="bold"),legend.position="right")
})
ggsave(file.path(figure_dir,"lidar_top10_moran_spatial.pdf"),patchwork::wrap_plots(plots,ncol=5),width=20,height=8)

}
if ("FunctionalEnrichment" %in% requested) {
# GO panels.
figure_dir <- output("FunctionalEnrichment")
for (g in c("high","low")) for (labels in c(TRUE,FALSE)) {
 nm <- paste0("moran_",g,"_GO",if(labels) "" else "_notext")
 d <- readp("FunctionalEnrichment",paste0(nm,"_sourcedata.csv"))
 if(nrow(d)==0) {warning("Empty GO result: ",nm); next}
 for (v in c("mean_moranI","GeneRatio","qvalue")) d[[v]] <- as.numeric(d[[v]])
 stopifnot(all(is.finite(d$mean_moranI)),all(is.finite(d$GeneRatio)),all(is.finite(d$qvalue)),all(d$qvalue>0))
 p <- plot_go_moran(d,label_n=4,show_labels=labels)
 # Override helper scales explicitly: fixed decimal text is independent of
 # options(digits), scales defaults and older versions of 00_Functions.R.
 fixed_2 <- function(x) sprintf("%.2f", as.numeric(x))
 p <- p + ggplot2::scale_size_continuous(range=c(1,10),labels=fixed_2) +
   ggplot2::scale_x_continuous(labels=fixed_2)
 ggsave(file.path(figure_dir,paste0(nm,".pdf")),p,width=if(g=="high"&&labels) 8.5 else 7.5,height=if(g=="high"&&labels) 5 else 4)
}

}
if ("AnnotationAnalysis" %in% requested) {
# Anatomical heatmap: the migrated matrix already contains the union of
# the top five local-Moran ligands for each anatomical region.
figure_dir <- output("AnnotationAnalysis")
d <- readp("AnnotationAnalysis","annotation_lidar_heatmap_sourcedata.csv")
m <- as.matrix(tibble::column_to_rownames(d,"annotation"))
stopifnot(is.numeric(m),all(is.finite(m)),all(apply(m,2,sd)>0))
# Preserve the original source-data ligand order (Ihh first).
save_heatmap(file.path(figure_dir,"annotation_lidar_heatmap.pdf"),13,3.5,
 mat=m,color=heatmap_rb,scale="column",cluster_rows=FALSE,cluster_cols=FALSE,
 border_color="grey80",angle_col="90")

}
if ("CCCClustering" %in% requested) {
# Cluster-versus-annotation composition heatmaps.
# Legacy long tables may have a recycled display-rank column. Only the
# (Var1, Var2) keys and Freq encode the scientific matrix.
figure_dir <- output("CCCClustering")
for (nm in c("ccc_cluster","ligand_expression_cluster")) {
 d <- readp("CCCClustering",paste0(nm,"_annotation_heatmap_sourcedata.csv"))
 stopifnot(all(c("Var1","Var2","Freq") %in% names(d)))
 d$Var1 <- as.character(d$Var1); d$Var2 <- as.character(d$Var2)
 d$Freq <- as.numeric(as.character(d$Freq))
 stopifnot(!anyNA(d[,c("Var1","Var2","Freq")]),all(is.finite(d$Freq)),all(d$Freq>=0 & d$Freq<=1))
 r <- unique(d$Var1)
 if(all(grepl("^[0-9]+$",r))) r <- r[order(as.integer(r))] else r <- sort(r)
 cc <- c(intersect(annotation_order,unique(d$Var2)),setdiff(unique(d$Var2),annotation_order))
 stopifnot(!anyDuplicated(d[,c("Var1","Var2")]),nrow(d)==length(r)*length(cc))
 m <- matrix(NA_real_,length(r),length(cc),dimnames=list(r,cc))
 m[cbind(match(d$Var1,r),match(d$Var2,cc))] <- d$Freq
 stopifnot(!anyNA(m),all(abs(rowSums(m)-1)<1e-8))
 # Reproduce the ordering rules in the original clustering analysis.
 ord <- if(nm=="ccc_cluster" && setequal(row_order,rownames(m))) {
   row_order
 } else {
   rownames(m)[order(apply(m,1,which.max),-apply(m,1,max))]
 }
 m <- m[ord,,drop=FALSE]
 message("[Heatmap] ",nm,": ",nrow(m)," x ",ncol(m),"; row order: ",paste(rownames(m),collapse=", "))
 # Apply the threshold to the original proportions before formatting.
 lab <- matrix("", nrow(m), ncol(m), dimnames=dimnames(m))
 show_label <- m > 0.3
 lab[show_label] <- sprintf("%.1f", m[show_label])
 stopifnot(all(lab[m <= 0.3] == ""), all(nzchar(lab[show_label])))
 message("[Heatmap labels] ",nm,": ",sum(show_label),
         " cells with original proportion > 0.3; ",
         sum(m < 0.3 & round(m,1) == 0.3)," rounded-to-0.3 cells suppressed.")
 save_heatmap(file.path(figure_dir,paste0(nm,"_annotation_heatmap.pdf")),4,4,
  mat=m,cluster_rows=FALSE,cluster_cols=FALSE,scale="none",
  color=colorRampPalette(c("white",if(nm=="ccc_cluster") "#798FC7" else "#B85C5C"))(100),
  display_numbers=lab,border_color="grey80",angle_col="90")
}
for (nm in c("annotation","ccc_cluster","ligand_expression_cluster")) {
 d <- readp("CCCClustering",paste0("spatial_",nm,"_sourcedata.csv"))
 col <- if(nm=="ligand_expression_cluster") "ligand_exp_cluster" else nm
 pal <- switch(nm,annotation=annotation_colors,ccc_cluster=ccc_colors,ligand_expression_cluster=exp_cluster_colors)
 lev <- unique(as.character(d[[col]])); if(nm!="annotation") lev <- as.character(sort(as.numeric(lev))) else lev <- sort(lev)
 stopifnot(!anyNA(d[[col]]), all(lev %in% names(pal)))
 d[[col]] <- factor(d[[col]],levels=lev)
 p <- ggplot(d,aes(x,y,color=.data[[col]]))+ggrastr::geom_point_rast(size=.2,raster.dpi=600)+scale_color_manual(values=pal)+coord_fixed()+theme_Lidar2(border=FALSE)+labs(color=switch(nm,annotation="Annotation",ccc_cluster="LiDAR cluster",ligand_expression_cluster="Lig exp clu"))+guides(color=guide_legend(override.aes=list(size=4)))+theme(legend.text=element_text(size=12),legend.title=element_text(size=14))
 ggsave(file.path(figure_dir,paste0("spatial_",nm,".pdf")),p,width=if(nm=="annotation") 5 else 4.5,height=5)
}
d <- readp("CCCClustering","lidar_vs_ligand_expression_clustering_sourcedata.csv")
p <- ggplot(d,aes(method,value,fill=method))+geom_col(width=.6)+facet_wrap(~metric,nrow=1)+scale_fill_manual(values=c("LiDAR"="#377EB8","Ligand expression"="grey70"))+scale_y_continuous(limits=c(0,1),expand=c(0,0))+labs(x=NULL,y=NULL)+theme_Lidar1()+theme(legend.position="none",axis.text.x=element_text(angle=30,hjust=1))
ggsave(file.path(figure_dir,"lidar_vs_ligand_expression_clustering.pdf"),p,width=5,height=3.5)

}
if ("SenderReceiver" %in% requested) {
# Bmp10: reuse the original new-script plotting logic, from compact source CSVs.
figure_dir <- output("SenderReceiver")
ligand_i <- "Bmp10"
cell_position <- readp("SenderReceiver","Bmp10_sender_diffusion_receiver_sourcedata.csv")
# Plot sender, diffusion and receiver----

p_sender <- plot_spatial_score(
  plot_df = cell_position,
  score_col = "sender_score",
  title = paste0(ligand_i, " sender score"),
  palette_colors = sender_colors
)

p_diffusion <- plot_spatial_score(
  plot_df = cell_position,
  score_col = "diffusion",
  title = paste0(ligand_i, " diffusion"),
  palette_colors = diffusion_colors
)

p_receiver <- plot_spatial_score(
  plot_df = cell_position,
  score_col = "receiver_score",
  title = paste0(ligand_i, " receiver score"),
  palette_colors = receiver_colors
)

p_components <- p_sender + p_diffusion + p_receiver + plot_layout(ncol = 2)

ggsave(
  file.path(figure_dir, paste0(ligand_i, "_sender_diffusion_receiver.pdf")),
  p_components,
  width = 9,
  height = 9
)


cell_position <- readp("SenderReceiver","Bmp10_sender_receiver_3D_points_sourcedata.csv")
top_edges <- readp("SenderReceiver","Bmp10_sender_receiver_3D_edges_sourcedata.csv")
# Prepare 3D point colors----

sender_cols <- sender_colors
receiver_cols <- receiver_colors
diffusion_cols <- diffusion_colors

sender_break <- cut(
  cell_position$sender_score,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

receiver_break <- cut(
  cell_position$receiver_score,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

diffusion_break <- cut(
  cell_position$diffusion,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

points3d <- cell_position %>%
  mutate(
    sender_color = sender_cols[sender_break],
    diffusion_color = diffusion_cols[diffusion_break],
    receiver_color = receiver_cols[receiver_break]
  )

# Prepare 3D edge colors----

edge_break <- cut(
  top_edges$value,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

edge_colors <- pairwise_edge_colors[edge_break]

lines3d <- data.frame(
  x = as.vector(rbind(top_edges$x_sender, top_edges$x_receiver, NA)),
  y = as.vector(rbind(top_edges$y_sender, top_edges$y_receiver, NA)),
  z = as.vector(rbind(rep(100, nrow(top_edges)), rep(0, nrow(top_edges)), NA)),
  color = rep(edge_colors, each = 3)
)

# Plot 3D sender-receiver communication----

fig <- plot_ly()

fig <- fig %>%
  add_trace(
    data = points3d,
    x = ~x,
    y = ~y,
    z = rep(100, nrow(points3d)),
    type = "scatter3d",
    mode = "markers",
    marker = list(color = ~sender_color, size = 2, opacity = 0.6),
    name = "Sender"
  ) %>%
  add_trace(
    data = points3d,
    x = ~x,
    y = ~y,
    z = rep(60, nrow(points3d)),
    type = "scatter3d",
    mode = "markers",
    marker = list(color = ~diffusion_color, size = 2, opacity = 0.6),
    name = "Diffusion"
  ) %>%
  add_trace(
    data = points3d,
    x = ~x,
    y = ~y,
    z = rep(0, nrow(points3d)),
    type = "scatter3d",
    mode = "markers",
    marker = list(color = ~receiver_color, size = 2, opacity = 0.6),
    name = "Receiver"
  ) %>%
  add_trace(
    data = lines3d,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "lines",
    line = list(width = 3, color = ~color),
    showlegend = FALSE
  ) %>%
  layout(
    scene = list(
      xaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
      yaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
      zaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
      camera = list(eye = list(x = -1.8, y = 0.5, z = 1.05))
    )
  ) %>%
  config(
    edits = list(
      annotationPosition = TRUE,
      annotationTail = TRUE,
      annotationText = TRUE
    ),
    toImageButtonOptions = list(format = "svg")
  )

# Export pairwise communication color bar----

stopifnot(length(pairwise_edge_colors) >= 100)

edge_range <- range(top_edges$value, na.rm = TRUE)

# Match the 100 equal-width intervals used by cut()
edge_legend_df <- data.frame(
  ymin = head(seq(edge_range[1], edge_range[2], length.out = 101), -1),
  ymax = tail(seq(edge_range[1], edge_range[2], length.out = 101), -1),
  fill = pairwise_edge_colors[seq_len(100)]
)

edge_ticks <- pretty(edge_range, n = 4)
edge_ticks <- edge_ticks[
  edge_ticks >= edge_range[1] &
    edge_ticks <= edge_range[2]
]

p_edge_colorbar <- ggplot(edge_legend_df) +
  geom_rect(
    aes(
      xmin = 0,
      xmax = 1,
      ymin = ymin,
      ymax = ymax,
      fill = fill
    ),
    color = NA
  ) +
  scale_fill_identity() +
  scale_y_continuous(
    position = "right",
    breaks = edge_ticks,
    labels = scales::label_number(),
    expand = expansion(mult = 0)
  ) +
  scale_x_continuous(expand = expansion(mult = 0)) +
  labs(
    title = "Pairwise\ncommunication score",
    x = NULL,
    y = NULL
  ) +
  theme_void(base_size = 10) +
  theme(
    axis.text.y = element_text(
      color = "black",
      margin = margin(l = 8)
    ),
    axis.ticks.y = element_line(color = "black", linewidth = 0.3),
    axis.ticks.length = grid::unit(2, "pt"),
    plot.title = element_text(size = 10, hjust = 0),
    plot.margin = margin(5, 8, 5, 5)
  )

ggsave(
  file.path(figure_dir, paste0(ligand_i, "_pairwise_colorbar.pdf")),
  p_edge_colorbar,
  width = 1,
  height = 3
)
# Export 3D plot----

html_file <- file.path(figure_dir, paste0(ligand_i, "_sender_receiver_3D.html"))

htmlwidgets::saveWidget(fig, html_file, selfcontained = TRUE)



}
if ("CommunicationSankey" %in% requested) {
# Burden panels use the mean count of positive pairs per ligand. Sender
# on top, receiver below. Alluvia inherit sender colors, not intensity.
figure_dir <- output("CommunicationSankey")
burden_modes <- if (identical(Sys.getenv("ME_PLOT_PROPORTION"),"1")) c(TRUE,FALSE) else TRUE
for(nm in c("annotation","ccc_cluster")) for(burden in burden_modes) {
 prefix <- paste0(nm,"_communication_",if(burden) "burden_" else "","sankey")
 d <- readp("CommunicationSankey",paste0(prefix,"_sourcedata.csv"))
 pal <- if(nm=="annotation") annotation_sankey_colors else ccc_sankey_colors
 extra <- setdiff(unique(c(as.character(d$sender_type),as.character(d$receiver_type))),names(pal))
 if(length(extra)) pal <- c(pal,setNames(grDevices::hcl.colors(length(extra),"Dark 3"),extra))
 lev <- names(pal)
 d$sender_type <- factor(as.character(d$sender_type),levels=lev)
 d$receiver_type <- factor(as.character(d$receiver_type),levels=lev)
 metric <- if(burden) "avg_positive_pairs" else "avg_proportion"
 d$weight <- as.numeric(d[[metric]])
 stopifnot(!anyNA(d$sender_type),!anyNA(d$receiver_type),all(is.finite(d$weight)),all(d$weight>=0),sum(d$weight)>0)
 d <- d[d$weight>0,,drop=FALSE]
 # Receiver is axis 1 before coord_flip; sender becomes the upper axis.
 # reverse=FALSE puts palette order from left to right on both axes.
 receiver_totals <- tapply(d$weight,d$receiver_type,sum)
 receiver_totals <- receiver_totals[!is.na(receiver_totals)&receiver_totals>0]
 label_df <- data.frame(group=names(receiver_totals),mid=cumsum(receiver_totals)-receiver_totals/2)
 p <- ggplot(d,aes(axis1=receiver_type,axis2=sender_type,y=weight))+
   ggalluvial::geom_alluvium(aes(fill=sender_type),width=.12,alpha=.42,reverse=FALSE,knot.pos=.4,color=NA)+
   ggalluvial::geom_stratum(aes(fill=after_stat(stratum)),width=.12,reverse=FALSE,color="white",linewidth=.4)+
   geom_text(data=label_df,aes(x=.91,y=mid,label=group),inherit.aes=FALSE,angle=90,hjust=1,size=3.7)+
   scale_fill_manual(values=pal,guide="none")+
   scale_x_discrete(limits=c("Receiver","Sender"),expand=expansion(add=c(.06,.06)))+
   scale_y_continuous(labels=label_2,expand=expansion(mult=0))+
   coord_flip(clip="off")+
   labs(x=NULL,y=NULL,title=if(burden) "Average positive communication pairs" else "Average communication proportion")+
   theme_void(base_size=13)+
   theme(axis.text.y=element_text(color="grey30",margin=margin(r=8)),plot.title=element_text(hjust=.5),plot.margin=margin(10,12,115,12))
 ggsave(file.path(figure_dir,paste0(prefix,".pdf")),p,width=8.5,height=6)
}

}
