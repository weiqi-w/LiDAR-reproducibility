calculate_nmi <- function(cluster, annotation) {
  tab <- table(cluster, annotation)
  pxy <- tab / sum(tab)
  px <- rowSums(pxy)
  py <- colSums(pxy)
  nz <- which(pxy > 0, arr.ind = TRUE)
  
  mi <- sum(
    pxy[nz] * log(
      pxy[nz] / (px[nz[, 1]] * py[nz[, 2]])
    )
  )
  
  hx <- -sum(px[px > 0] * log(px[px > 0]))
  hy <- -sum(py[py > 0] * log(py[py > 0]))
  
  if (!is.finite(hx * hy) || hx <= 0 || hy <= 0) {
    warning("NMI is undefined for zero entropy.")
    return(NA_real_)
  }
  mi / sqrt(hx * hy)
}


export_moran <- function(b,m) {
  module <- "MoranBenchmark"
  write_table(m$moran_all_methods,module,"moran_method_comparison_sourcedata.csv")
  for (nm in c("anova","tukey","moran_shh_bmp4","bivariate_moran","top10_moran")) {
    out <- c(anova="moran_method_ANOVA.csv",tukey="moran_method_Tukey.csv",moran_shh_bmp4="moran_shh_bmp4.csv",bivariate_moran="bivariate_moran_shh_bmp4.csv",top10_moran="lidar_top10_moran_ligands.csv")
    write_table(m[[nm]],module,out[[nm]])
  }
  cols <- list(COMMOT=c("r-Shh-Ptch1_Smo","r-Bmp4-Bmpr1a_Acvr2a"),SpatialDM=c("SHH_PTCH1","BMP4_BMPR1A_ACVR2A"),stLearn=c("Shh_Ptch1","Bmp4_Bmpr1a"),Receptor=c("Shh","Bmp4"),LiDAR=c("Shh","Bmp4"))
  for (nm in names(cols)) {
    s <- align_benchmark_scores(if(inherits(b$scores[[nm]],"Matrix")) as.matrix(b$scores[[nm]]) else b$scores[[nm]],b$coordinates$cell,nm)
    d <- b$coordinates; d$Shh <- s[[cols[[nm]][1]]]; d$Bmp4 <- s[[cols[[nm]][2]]]
    stopifnot(all(is.finite(d$Shh)),all(is.finite(d$Bmp4)))
    write_table(d,module,paste0("shh_bmp4_3D_",nm,"_sourcedata.csv"))
    scale <- if(nm %in% c("LiDAR","stLearn")) 3 else 1
    z <- data.frame(cell=d$cell,x=-d$x,y=d$y,z1=d$Shh*scale,z2=-d$Bmp4*scale)
    z$alpha1 <- scales::rescale(abs(z$z1),to=c(.1,.7)); z$alpha2 <- scales::rescale(abs(z$z2),to=c(.1,.7))
    write_table(z,module,paste0("shh_bmp4_3D_",nm,"_plot_coordinates.csv"))
  }
  s <- b$scores$LiDAR; d <- b$coordinates
  out <- do.call(rbind,lapply(as.character(m$top10_moran$ligand),function(g) {z <- d; z$ligand <- g; z$score <- as.numeric(s[d$cell,g]); z$Moran_I <- m$top10_moran$Moran_I[match(g,m$top10_moran$ligand)]; z[,c("ligand","cell","x","y","score","Moran_I")]}))
  write_table(out,module,"lidar_top10_moran_spatial_sourcedata.csv")
}
export_go <- function(m) {
 for (g in c("high","low")) {
  d <- m[[paste0("go_",g)]]
  if(is.null(d)) d <- data.frame(ID=character(),Description=character(),mean_moranI=numeric(),GeneRatio=numeric(),qvalue=numeric())
  for (suffix in c("_sourcedata.csv","_notext_sourcedata.csv")) write_table(d,"FunctionalEnrichment",paste0("moran_",g,"_GO",suffix))
  write_table(m[[paste0(g,"_ligands")]],"FunctionalEnrichment",paste0("moran_",g,"_top50_ligands.csv"))
 }
}
export_bmp10 <- function(m) {
 d <- m$cell_position[,c("cell","x","y","sender_score","diffusion","receiver_score")]
 e <- m$top_edges[,c("sender","receiver","value","x_sender","y_sender","x_receiver","y_receiver")]
 for (nm in c("Bmp10_sender_diffusion_receiver_sourcedata.csv","Bmp10_sender_receiver_3D_points_sourcedata.csv")) write_table(d,"SenderReceiver",nm)
 write_table(e,"SenderReceiver","Bmp10_sender_receiver_3D_edges_sourcedata.csv")
}
export_clusters <- function(d,selected) {
 stopifnot(!anyNA(d),!anyDuplicated(d$cell))
 mod <- "CCCClustering"
 for (nm in c("annotation","ccc_cluster","ligand_exp_cluster")) {
  filename <- c(annotation="spatial_annotation_sourcedata.csv",ccc_cluster="spatial_ccc_cluster_sourcedata.csv",ligand_exp_cluster="spatial_ligand_expression_cluster_sourcedata.csv")[[nm]]
  write_table(d[,c("cell","x","y",nm)],mod,filename)
 }
 summary <- lapply(c("ccc_cluster","ligand_exp_cluster"),function(nm) {
  tab <- table(as.character(d[[nm]]),as.character(d$annotation)); mat <- prop.table(tab,1)
  mat <- mat[,c(intersect(annotation_order,colnames(mat)),setdiff(colnames(mat),annotation_order)),drop=FALSE]
  ord <- if(nm=="ccc_cluster" && setequal(row_order,rownames(mat))) row_order else rownames(mat)[order(apply(mat,1,which.max),-apply(mat,1,max))]
  mat <- mat[ord,,drop=FALSE]; z <- as.data.frame(as.table(mat)); names(z) <- c("Var1","Var2","Freq")
  z <- cbind(setNames(data.frame(match(z$Var1,ord)),nm),z)
  filename <- if(nm=="ccc_cluster") "ccc_cluster_annotation_heatmap_sourcedata.csv" else "ligand_expression_cluster_annotation_heatmap_sourcedata.csv"
  write_table(z,mod,filename)
  if(nm=="ccc_cluster") write_table(z,mod,"ccc_cluster_annotation_proportion.csv")
  data.frame(method=if(nm=="ccc_cluster") "LiDAR" else "Ligand expression",n_features=nrow(selected),n_clusters=nrow(tab),weighted_purity=sum(apply(tab,1,max))/sum(tab),NMI=calculate_nmi(d[[nm]],d$annotation))
 })
 z <- bind_rows(summary); write_table(z,mod,"lidar_vs_ligand_expression_clustering.csv")
 z <- tidyr::pivot_longer(z[,c("method","weighted_purity","NMI")],cols=c("weighted_purity","NMI"),names_to="metric",values_to="value"); z$metric[z$metric=="weighted_purity"] <- "Weighted purity"
 write_table(z,mod,"lidar_vs_ligand_expression_clustering_sourcedata.csv")
 write_table(selected,mod,"ccc_clustering_ligands.csv")
 write_table(d[,c("cell","ccc_cluster","annotation")],mod,"ccc_cluster_annotation.csv")
}

# Aggregate all ligand/group pairs, including zero counts in denominators.
export_sankey_from_ligands <- function(d,nm) {
  avg <- d %>% group_by(sender_type,receiver_type) %>% summarise(
    total_positive_pairs=sum(positive_pairs),avg_positive_pairs=mean(positive_pairs),
    avg_proportion=mean(proportion),avg_intensity=mean(norm_intensity,na.rm=TRUE),
    n_ligands=sum(positive_pairs>0),.groups="drop")
  write_table(d,"CommunicationSankey",paste0(nm,"_pairwise_communication_by_ligand.csv"))
  write.csv(d,file.path(table_dir,paste0(nm,"_pairwise_communication_by_ligand.csv")),row.names=FALSE)
  write_table(avg,"CommunicationSankey",paste0(nm,"_pairwise_communication_average.csv"))
  write.csv(avg,file.path(table_dir,paste0(nm,"_pairwise_communication_average.csv")),row.names=FALSE)
  # Include every positive link. Zero-count ligands already contributed to both means.
  d1 <- avg %>% filter(avg_proportion > 0) %>% arrange(desc(avg_proportion)) %>%
    dplyr::select(sender_type,receiver_type,avg_proportion,avg_positive_pairs,avg_intensity,n_ligands)
  d2 <- avg %>% filter(avg_positive_pairs > 0) %>% arrange(desc(avg_positive_pairs))
  write_table(d1,"CommunicationSankey",paste0(nm,"_communication_sankey_sourcedata.csv"))
  write_table(d2,"CommunicationSankey",paste0(nm,"_communication_burden_sankey_sourcedata.csv"))
}
