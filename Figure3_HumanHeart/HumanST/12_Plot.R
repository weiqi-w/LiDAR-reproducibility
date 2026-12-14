source("00_Functions.R")
# Plot only: read archived/derived CSV files and the compact GSEA source object.
# No full Seurat or LiDAR model objects are read here.
library(LiDAR)
library(ggplot2)
library(dplyr)
library(patchwork)
set.seed(123)
output <- function(...) file.path(plot_dir,"HumanST",...)
rd <- function(section,name) read_csv(st(section,name))
save_plot <- function(p,section,name,width=4,height=4,nolegend=FALSE,nolegend_name=NULL) {
  f <- output(section,paste0(name,".pdf")); mkdir_parent(f)
  ggsave(f,plot=p,width=width,height=height,units="in")
  if(nolegend) {
    nm <- if(is.null(nolegend_name)) paste0(name,"_nolegend") else nolegend_name
    ggsave(output(section,paste0(nm,".pdf")),plot=p+theme(legend.position="none"),width=width,height=height,units="in")
  }
}
# Fail early if a required source file is missing.
required <- c(st("SpatialOverview",spatial_files),st("LigandFeatures",feature_files),st("FibroblastGroups",group_files),st("FunctionalEnrichment","GSEA_table_sourcedata.qs"))
required <- c(required,st("Benchmark",c(benchmark_files,"corplot_imp.csv","corplot_noimp.csv")),st("RankDecay",c("Method_comparison_rank_decay_curve.csv","Method_comparison_spearman.csv")),st("ROC","ROC_AUC.csv"),unlist(lapply(roc_experiments,function(e) st("ROC",paste0("ROC_data_",e,"_",c("","imp"),".csv")))),st("CellPhoneDB",paste0("cpdb_fib",1:2,"_dotplot.csv")))
require_files(required)

# 1. Spatial overview (the original lattice coordinates, not LiDAR physical distance).
ct_pal <- c(CM="#e2e5e8",Endo="#74B8A8",Fib="#B75D55",Lymphoid="#D17C9A",Mast="#8F7DB8",Myeloid="#7EA8C5",PC="#f4d2e3",vSMCs="#C9A66B")
d <- rd("SpatialOverview","Spatial_plot.csv"); require_cols(d,c("spatial_x","spatial_y","cluster"))
p <- ggplot(d,aes(spatial_x,spatial_y,color=cluster))+geom_point(size=.8)+scale_color_manual(values=ct_pal)+labs(x="Spatial X",y="Spatial Y",color="Cluster")+guides(color=guide_legend(override.aes=list(size=4)))+theme_Lidar2(border=FALSE,ratio=2,legend_position="right")
save_plot(p,"SpatialOverview","Spatial_plot",6,6)
d <- rd("SpatialOverview","Distance F2M.csv"); require_cols(d,c("spatial_x","spatial_y","distance"))
p <- ggplot(d,aes(spatial_x,spatial_y,color=distance))+geom_point(size=.8,alpha=.6)+scale_color_viridis_c(option="G",direction=1,begin=.4,end=1)+theme_Lidar2(border=FALSE,ratio=2,legend_position="right")
save_plot(p,"SpatialOverview","Distance F2M",6,6)

# 2. IL1B propagation and spatial features.
d <- rd("LigandFeatures","ligand_IL1B_diffusion.csv"); require_cols(d,c("Distance","Diffusion")); stopifnot(setequal(d$Distance,0:physical_B_um))
p <- ggplot(d,aes(Distance,Diffusion))+geom_line(linewidth=1,color="#1f78b4")+theme_Lidar1()+theme(legend.position="none")+labs(title="IL1B",y="Diffusion",x="Distance (µm)")
save_plot(p,"LigandFeatures","ligand_IL1B_diffusion",5,3.5)
add_annotations <- function(p,section,key,coords) {
  if(section=="Benchmark") section <- "LigandFeatures"
  coord_file <- st(section,"feature_annotations",paste0(key,"_coords.csv"))
  if(!file.exists(coord_file)) return(p)
  if(!same_xy(coords,read_csv(coord_file))) {
    warning(section,"/",key,": archived scale-bar layout does not match current coordinates; omitted")
    return(p)
  }
  val <- function(d,nm,i,default) if(nm%in%names(d)&&!is.na(d[[nm]][i])) d[[nm]][i] else default
  f <- st(section,"feature_annotations",paste0(key,"_segments.csv"))
  if(file.exists(f)) {
    s <- read_csv(f); require_cols(s,c("x","y","xend","yend"))
    for(i in seq_len(nrow(s))) p <- p+annotate("segment",x=s$x[i],y=s$y[i],xend=s$xend[i],yend=s$yend[i],colour=val(s,"colour",i,"black"),linewidth=val(s,"linewidth",i,val(s,"size",i,.5)),linetype=val(s,"linetype",i,1),alpha=val(s,"alpha",i,1))
  }
  f <- st(section,"feature_annotations",paste0(key,"_text.csv"))
  if(file.exists(f)) {
    t <- read_csv(f); require_cols(t,c("x","y","label"))
    for(i in seq_len(nrow(t))) p <- p+annotate("text",x=t$x[i],y=t$y[i],label=t$label[i],size=val(t,"size",i,3),colour=val(t,"colour",i,"black"),hjust=val(t,"hjust",i,.5),vjust=val(t,"vjust",i,.5),angle=val(t,"angle",i,0),alpha=val(t,"alpha",i,1))
  }
  p
}
feature_panel <- function(d,section,key,low,mid,high,midpoint=0,label="Rec") {
  mp <- NULL
  if(!is.null(mp)&&!all(unname(mp)%in%names(d))) mp <- NULL
  d <- canonical_feature(d,paste(section,key),mp)
  p <- ggplot(d,aes(x,y,color=feature))+geom_point(size=.8)+scale_color_gradient2(low=low,mid=mid,high=high,midpoint=midpoint)+labs(color=label)+theme_Lidar2()+coord_fixed(ratio=1.2)
  add_annotations(p,section,key,d)
}
features <- list(ligandexp=c("p_exp","grey96","grey96","#4879A6","0","Exp"),ligandconc=c("p_conc","grey96","grey96","#6693BC","0","Conc"),ligandact=c("p_act","grey80","white","#6DB5A4","0","Act"),ligandrec=c("p_rec","grey99","#F4CAB4","#922935","1","Rec"))
for(nm in names(features)) {
  z <- features[[nm]]; name <- paste0("IL1B_",nm); d <- rd("LigandFeatures",paste0(name,".csv"))
  p <- feature_panel(d,"LigandFeatures",z[1],z[2],z[3],z[4],as.numeric(z[5]),z[6])
  save_plot(p,"LigandFeatures",name,nolegend=TRUE,nolegend_name=if(nm=="ligandact") "IL1B_ligandact_nolegned" else NULL)
}
d <- rd("LigandFeatures","IL1B_cor.csv"); require_cols(d,c("concentration_bin","activity"))
d$concentration_bin <- factor(d$concentration_bin,levels=1:8)
p <- ggplot(d,aes(concentration_bin,activity))+geom_boxplot(aes(color=as.numeric(concentration_bin)),fill=NA,outlier.shape=NA,width=.6)+geom_jitter(aes(color=as.numeric(concentration_bin)),width=.15,size=.6,alpha=.5)+geom_smooth(aes(x=as.numeric(concentration_bin)),method="loess",se=FALSE,color="#6693BC",linewidth=1)+scale_color_gradient(low="grey80",high="#67A0B4")+labs(x="Ligand Conc",y="Ligand Activity",color="Conc")+theme_Lidar1()+coord_fixed(ratio=1.4)
save_plot(p,"LigandFeatures","IL1B_cor",nolegend=TRUE)
ct_panel <- function(d,title,identity=TRUE) {
  require_cols(d,c("row","col","color"))
  p <- ggplot(d,aes(row,col,color=color))+geom_point(size=.8)+theme_Lidar2()+ggtitle(title)+coord_fixed(1.2)
  if(identity) p+scale_color_identity() else p+scale_color_manual(values=c(Fib="#B75D55",Myeloid="#7EA8C5",Other="grey90"),name="CellType")+guides(color=guide_legend(override.aes=list(size=4)))
}
save_plot(ct_panel(rd("LigandFeatures","Celltype.csv"),"CellType",FALSE),"LigandFeatures","Celltype",nolegend=TRUE)
save_plot(ct_panel(rd("LigandFeatures","Celltype_receiverscore.csv"),"CellType_rec"),"LigandFeatures","Celltype_receiverscore",nolegend=TRUE)

# 3. Original fibroblast grouping, score-distance density and spatial map.
distance_panel <- function(d,cluster=FALSE,benchmark=FALSE) {
  require_cols(d,c("distance","receiver_score")); stopifnot(all(is.finite(d$distance)),all(is.finite(d$receiver_score)))
  # Recompute only plotting annotation and density from the saved plot input.
  ct <- suppressWarnings(cor.test(d$receiver_score,d$distance,method="spearman"))
  title <- sprintf("Sp r = %.2f p = %.3f",ct$estimate,ct$p.value)
  bandwidth <- c(MASS::bandwidth.nrd(d$distance),max(MASS::bandwidth.nrd(d$receiver_score),.1))
  if(any(!is.finite(bandwidth))||any(bandwidth<=0)) stop("Invalid density bandwidth")
  p <- ggplot(d,aes(distance,receiver_score))
  if(cluster) {
    require_cols(d,"cluster"); d$cluster <- factor(d$cluster,levels=c(1,2)); stopifnot(!anyNA(d$cluster))
    p <- ggplot(d,aes(distance,receiver_score))+geom_point(aes(color=cluster),size=.3,alpha=1)
  } else p <- p+geom_point(size=.4,alpha=.3)
  p <- p+geom_density_2d_filled(alpha=if(cluster) .8 else .9,contour_var="ndensity",h=bandwidth)+scale_fill_manual(values=colorRampPalette(c("grey96","#65000C"))(10),guide=guide_legend(override.aes=list(alpha=.7)))+theme_Lidar1()+labs(x="Distance to myeloid cells",y=if(benchmark) "log10 (Score + 1)" else "log10 (LiDAR score + 1)",title=title)
  if(cluster) p <- p+geom_point(aes(color=cluster),size=.1,alpha=1)+scale_color_manual(values=c("2"="#65000C","1"="grey50"))
  else if(benchmark) p <- p+theme(legend.position="none",plot.title=element_text(size=14,hjust=.5,vjust=3))
  else p <- p+coord_fixed(ratio=1.4)+theme(legend.position="none")
  p
}
save_plot(distance_panel(rd("FibroblastGroups","receiverscore_distance.csv")),"FibroblastGroups","receiverscore_distance",nolegend=TRUE)
save_plot(distance_panel(rd("FibroblastGroups","distance_cluster.csv"),cluster=TRUE),"FibroblastGroups","distance_cluster",nolegend=FALSE)
ggsave(output("FibroblastGroups","distance_cluster_nolegend.pdf"),plot=distance_panel(rd("FibroblastGroups","distance_cluster.csv"),cluster=TRUE)+theme(legend.position="none"),width=4.2,height=4)
save_plot(ct_panel(rd("FibroblastGroups","cluster_spatial.csv"),"CellType_fib"),"FibroblastGroups","cluster_spatial",nolegend=TRUE)

# 4. GSEA table uses only archived ranks, gene sets and enrichment results.
gsea <- qs::qread(st("FunctionalEnrichment","GSEA_table_sourcedata.qs"))
stopifnot(all(c("gene_sets","gene_list","gsea_res")%in%names(gsea)))
gsea_res <- gsea$gsea_res %>% arrange(desc(NES)); stopifnot(nrow(gsea_res)>=10L)
selected <- bind_rows(slice_head(gsea_res,n=5),slice_tail(gsea_res,n=5))
stopifnot(all(selected$pathway%in%names(gsea$gene_sets)))
p <- fgsea::plotGseaTable(gsea$gene_sets[selected$pathway],gsea$gene_list,gsea_res,gseaParam=.5,colwidths=c(5,2,.8,0,1.2))
save_plot(p,"FunctionalEnrichment","GSEA_table",8,3)

# 5. Benchmark, rank decay, ROC and CellPhoneDB.
  # Correlation CSVs historically contain per-spot scores, not the correlation matrix.
  corr <- function(d) {
    require_cols(d,methods_hh); d <- d[,names(d)%in%methods_hh,drop=FALSE]
    cor(d,use="pairwise.complete.obs",method="spearman")
  }
  draw_corr <- function() {
    path <- output("Benchmark","corplot_imp_noimp.pdf"); mkdir_parent(path)
    grDevices::pdf(path,width=5,height=5); on.exit(grDevices::dev.off(),add=TRUE)
    for(z in c("imp","noimp")) corrplot::corrplot(corr(rd("Benchmark",paste0("corplot_",z,".csv"))),method="color",col=colorRampPalette(c("grey","white","#83A3C3"))(50),type="full",tl.col="black",addCoef.col="black",tl.cex=1,number.cex=.8,mar=c(.2,.2,0,0),title=if(z=="imp") "Correlation - all_results_imp" else "Correlation - all_results")
  }
  draw_corr()
  for(dir in benchmark_dirs) for(method in methods_hh) {
    filename <- paste0(method,benchmark_suffix(dir)); name <- sub("\\.csv$","",filename)
    d <- rd("Benchmark",file.path(dir,filename))
    if(startsWith(dir,"ct_score")) p <- ct_panel(d,"CellType_rec")
    else if(startsWith(dir,"score_dis")) p <- distance_panel(d,benchmark=TRUE)
    else p <- feature_panel(d,"Benchmark","p_rec","#E4E3E2","#E4E3E2","#922935",0,"Rec")
    save_plot(p,file.path("Benchmark",dir),name,nolegend=!startsWith(dir,"score_dis"))
  }
  d <- rd("RankDecay","Method_comparison_rank_decay_curve.csv"); require_cols(d,c("method","distance_median","score_rank_mean"))
  d$method <- factor(d$method,levels=methods_hh)
  p <- ggplot(d,aes(distance_median,score_rank_mean,color=method))+geom_line(linewidth=1)+geom_point(size=2)+scale_color_manual(values=method_colors)+labs(x="Distance to Myeloid cells",y="Mean percentile signaling score",color=NULL)+theme_Lidar1()
  save_plot(p,"RankDecay","Method_comparison_rank_decay_curve",6,4)
  # This optional summary plot exists in the new script but not in the archived PDF listing.
  d <- rd("RankDecay","Method_comparison_spearman.csv"); require_cols(d,c("method","rho")); d$method <- factor(d$method,levels=methods_hh)
  p <- ggplot(d,aes(method,rho))+geom_hline(yintercept=0,linetype=2,color="grey70")+geom_point(size=3)+labs(x=NULL,y="Spearman correlation with Myeloid distance")+theme_Lidar1(x_text_angle=TRUE)
  save_plot(p,"RankDecay","Method_comparison_spearman",4.5,4)
  # ROC curves calculated from the explicit formal prediction-score rules.
  auc <- rd("ROC","ROC_AUC.csv")
  for(e in roc_experiments) for(suffix in c("","imp")) {
    d <- rd("ROC",paste0("ROC_data_",e,"_",suffix,".csv"))
    suffix_key <- if(suffix=="") "noimp" else suffix
    a <- auc[auc$experiment==e & auc$suffix==suffix_key,,drop=FALSE]
    a <- a[order(a$method_order),,drop=FALSE]; stopifnot(nrow(a)==length(methods_hh))
    d$Predictor <- factor(d$Predictor,levels=a$Predictor)
    cols <- setNames(rev(ggsci::pal_npg("nrc",alpha=.6)(nrow(a))),a$Predictor)
    labs_auc <- setNames(paste0(a$Predictor," (AUC = ",round(a$AUC,3),")"),a$Predictor)
    p <- ggplot(d,aes(x=`1-Specificity`,y=Sensitivity,color=Predictor))+geom_line(linewidth=1.5)+geom_abline(intercept=0,slope=1,linetype="dashed",color="gray60")+labs(x="1 - Specificity (False Positive Rate)",y="Sensitivity (True Positive Rate)",color="Methods")+scale_color_manual(values=cols,breaks=a$Predictor,labels=labs_auc)+theme_Lidar1(ratio=1)+theme(legend.position="right",plot.title=element_text(hjust=.5,face="bold"),legend.text=element_text(size=14),legend.title=element_text(size=14))
    save_plot(p,"ROC",paste0("ROC_",e,"_",suffix),7,6)
  }
  cpdb_panel <- function(d) {
    require_cols(d,c("Celltypes","interacting_pair","means","pvals"))
    d$Celltypes <- factor(d$Celltypes,levels=sort(unique(d$Celltypes)))
    d$interacting_pair <- factor(d$interacting_pair,levels=sort(unique(d$interacting_pair)))
    ggplot(d,aes(Celltypes,interacting_pair))+geom_point(aes(color=means,size=-log10(pvals+1e-4)),alpha=.8,stroke=0)+geom_point(data=subset(d,pvals<.05),aes(size=-log10(pvals+1e-4)),shape=21,fill=NA,color="#8C0E51",stroke=1.2)+scale_size_continuous(range=c(5,10),name="-log10(pvals)")+scale_color_gradient2(high="#BC6161",mid="grey95",low="#7C94C9",midpoint=.04,name="Means")+labs(x=NULL,y=NULL)+theme_Lidar1(x_text_angle=TRUE,legend_position="right")+theme(panel.grid.major=element_line(color="grey95"))
  }
  p <- cpdb_panel(rd("CellPhoneDB","cpdb_fib1_dotplot.csv"))/cpdb_panel(rd("CellPhoneDB","cpdb_fib2_dotplot.csv"))
  save_plot(p,"CellPhoneDB","Dotplot_fib1_fib2",12,6)
record_session("HumanST_12_Plot")
