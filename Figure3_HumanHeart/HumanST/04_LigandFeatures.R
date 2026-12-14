source("00_Functions.R")
# Compute IL1B spatial features and propagation curve.
library(LiDAR); library(Seurat); library(dplyr)

x <- qs::qread(fit_file); seu <- qs::qread(anno_file); ids <- colnames(seu)
c <- align_rows(as.data.frame(GetCoords(x)),ids,"LiDAR coordinates","cell")
d <- fit_row(x); curve <- reconstruct_decay(d$ki,d$n)
curve$Ligand <- "IL1B"; curve$r <- d$r; curve$p.value <- d$p.value
write_table(curve,st("LigandFeatures","ligand_IL1B_diffusion.csv"))
v <- list(ligandexp=feature_vec(GetLigandExpr(x,ligand_list="IL1B",imp=TRUE),ids),ligandconc=feature_vec(GetExposure(x,ligand_list="IL1B"),ids),ligandact=feature_vec(GetResponse(x,ligand_list="IL1B"),ids),ligandrec=log10(aggregate_vec(x,ids)+1))
if(sd(v$ligandact)<=0) stop("Constant IL1B response")
v$ligandact <- as.numeric(scale(v$ligandact))
for(nm in names(v)) write_table(data.frame(cell=ids,x=c$x,y=c$y,feature=as.numeric(v[[nm]])),st("LigandFeatures",paste0("IL1B_",nm,".csv")))
# The physical axis uses 100 um per model bin. Save a horizontal one-bin
# scale bar in the actual model coordinate system for the standalone plotter.
# The bar is generated from the fit, not from an old ggplot object.
b <- as.numeric(x@Diffusion@bin)
stopifnot(length(b)==1L,is.finite(b),b>0)
xy <- data.frame(x=c$x,y=c$y)
bx <- min(xy$x)+0.03*diff(range(xy$x)); by <- min(xy$y)+0.03*diff(range(xy$y))
for(key in c("p_exp","p_conc","p_act","p_rec")) {
  folder <- st("LigandFeatures","feature_annotations")
  write_table(xy,file.path(folder,paste0(key,"_coords.csv")))
  write_table(data.frame(x=bx,y=by,xend=bx+b,yend=by,colour="black",linewidth=.5),file.path(folder,paste0(key,"_segments.csv")))
  write_table(data.frame(x=bx+b/2,y=by+.03*diff(range(xy$y)),label="100 µm",colour="black",size=3),file.path(folder,paste0(key,"_text.csv")))
}
f <- seu$celltype_noprolif=="Fib"
co <- data.frame(spot_id=ids,concentration=as.numeric(v$ligandconc),activity=as.numeric(v$ligandact))
co$concentration_bin <- ntile(co$concentration,8)
write_table(co,st("LigandFeatures","IL1B_cor.csv"))
p <- get_image_coords(seu)
ct <- data.frame(spot_id=ids,row=p$imagerow,col=p$imagecol,celltype=seu$celltype_noprolif)
ct$color <- ifelse(ct$celltype %in% c("Fib","Myeloid"),ct$celltype,"Other")
write_table(ct,st("LigandFeatures","Celltype.csv"))
pal <- colorRampPalette(c("#E4E3E2","#DDA694","#922935"))(100)
ct$color <- ifelse(ct$celltype=="Myeloid","#7EA8C5",ifelse(f,pal[as.numeric(cut(v$ligandrec,breaks=100))],"grey90"))
write_table(ct,st("LigandFeatures","Celltype_receiverscore.csv"))
record_session("HumanST_04_LigandFeatures")
