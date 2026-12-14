source("00_Functions.R")
library(Seurat)
library(LiDAR)
seu <- qs::qread(anno_file)
x <- qs::qread(fit_file)
ids <- colnames(seu)
xy <- align_rows(GetCoords(x),ids,"LiDAR coordinates","cell")
img <- get_image_coords(seu)
ct <- seu$celltype_noprolif
fib <- ct=="Fib"
distance <- seu$avg_crossgroup_dist3
score <- as.numeric(aggregate_vec(x,ids))
other <- setdiff(methods_hh,"LiDAR")
pal <- colorRampPalette(c("#E4E3E2","#DDA694","#922935"))(100)
for (suffix in c("","_imp")) {
  file <- paste0("all_result",suffix,".csv")
  external <- read_csv(external_st("Benchmark",file))
  external$LiDAR <- NULL
  require_cols(external,other,file)
  d <- align_rows(external,ids,file)[,other,drop=FALSE]
  stopifnot(all(vapply(d,is.numeric,logical(1))),!any(is.infinite(as.matrix(d))))
  d$LiDAR <- score
  write_table(data.frame(cell=ids,d,check.names=FALSE),st("Benchmark",file))
  write_table(d,st("Benchmark",if(suffix=="") "corplot_noimp.csv" else "corplot_imp.csv"))
  for (method in methods_hh) {
    raw <- d[[method]]
    if(any(raw<0,na.rm=TRUE)) stop("Expected nonnegative untransformed scores in ",file," for ",method)
    z <- log10(raw+1)
    ok <- fib & is.finite(distance) & is.finite(z)
    bins <- cut(z,breaks=100)
    colors <- ifelse(ct=="Myeloid","#7EA8C5",ifelse(fib,pal[as.integer(bins)],"grey90"))
    panels <- list(score=data.frame(cell=ids,x=xy$x,y=xy$y,feature=z),
      ct_score=data.frame(cell=ids,row=img$imagerow,col=img$imagecol,color=colors),
      score_dis=data.frame(cell=ids[ok],distance=distance[ok],receiver_score=z[ok]))
    for (key in names(panels)) {
      folder <- paste0(key,suffix)
      write_table(panels[[key]],st("Benchmark",folder,paste0(method,benchmark_suffix(folder))))
    }
  }
}
record_session("HumanST_08_Benchmark")
