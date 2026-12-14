# Run from the HumanHeart directory; HH_DATA_ROOT and HH_PRIOR_DIR can point elsewhere.
data_root <- Sys.getenv("HH_DATA_ROOT", ".")
data_dir <- file.path(data_root,"data")
plotdata_dir <- file.path(data_root,"Plotdata")
plot_dir <- file.path(data_root,"Plot")
log_dir <- file.path(data_root,"logs")
prior_dir <- Sys.getenv("HH_PRIOR_DIR",file.path(data_root,"..","NicheNet_prior"))
for (d in c(data_dir, plotdata_dir, plot_dir, log_dir)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
st <- function(...) file.path(plotdata_dir, "HumanST", ...)
sc <- function(...) file.path(plotdata_dir, "HumanSC", ...)
external_st <- function(...) file.path(data_dir, "HumanST", ...)
external_sc <- function(...) file.path(data_dir, "HumanSC", ...)
methods_hh <- c("COMMOT", "SpaTalk", "SpatialDM", "stLearn", "Receptor", "LiDAR")
method_colors <- setNames(c("#8491B499", "#F39B7F99", "#3C548899", "#00A08799", "#4DBBD599", "#E64B3599"), methods_hh)
physical_bin_um <- 100L
n_bins_hh <- 10L
physical_B_um <- physical_bin_um*n_bins_hh
work_st <- function(...) file.path(data_root,"data_intermediate","HumanST",...)
work_sc <- function(...) file.path(data_root,"data_intermediate","HumanSC",...)
anno_file <- work_st("anno_ACH0011.qs")
fit_file <- work_st("lidardata_thres_10.qs")
group_file <- work_st("anno_ACH0011_fibgroups.qs")
sc_file <- work_sc("All-snRNA-Spatial.qs")
sc_fib_file <- work_sc("All-snRNA-Spatial_fib.qs")
read_csv <- function(p, ...) {
  require_files(p)
  d <- read.csv(p,check.names=FALSE,stringsAsFactors=FALSE,...)
  # Historical write.csv(row.names=TRUE) uses an empty first header. Preserve the
  # historical X gene/row-index column without changing names such as 1-Specificity.
  nm <- names(d)
  for(i in which(!nzchar(nm))) {
    candidate <- if(i==1L && !"X"%in%nm) "X" else paste0(".row_index_",i)
    while(candidate%in%nm) candidate <- paste0(candidate,"_")
    nm[i] <- candidate
  }
  if(anyDuplicated(nm)) stop(p,": duplicate CSV column names")
  names(d) <- nm; d
}
require_files <- function(p) { missing <- p[!file.exists(p)]; if(length(missing)) stop("Missing input: ", paste(missing, collapse="; ")); invisible(p) }
require_cols <- function(d, cols, context="table") { if(!all(cols %in% names(d))) stop(context, ": missing columns: ", paste(setdiff(cols,names(d)), collapse=", ")); invisible(d) }
mkdir_parent <- function(p) { dir.create(dirname(p), recursive=TRUE, showWarnings=FALSE); invisible(p) }
write_table <- function(d,p) { mkdir_parent(p); write.csv(d,p,row.names=FALSE); invisible(p) }
write_qs <- function(x,p) { mkdir_parent(p); qs::qsave(x,p); invisible(p) }
write_rds <- function(x,p) { mkdir_parent(p); saveRDS(x,p); invisible(p) }
record_session <- function(tag) writeLines(capture.output(sessionInfo()),file.path(log_dir,paste0(tag,"_sessionInfo.txt")))
check_ids <- function(ids, context="IDs") { ids <- as.character(ids); if(!length(ids)||anyNA(ids)||any(!nzchar(ids))||anyDuplicated(ids)) stop("Invalid or duplicate ",context); invisible(ids) }
align_rows <- function(d, ids, context="table", id_col=NULL) {
  ids <- as.character(ids); check_ids(ids)
  if (is.null(id_col)) {
    candidates <- names(d)[vapply(d, function(x) length(x)==length(ids) && !anyNA(x) && !anyDuplicated(x) && setequal(as.character(x),ids), logical(1))]
    if(length(candidates)) id_col <- candidates[1L]
  }
  if(!is.null(id_col)) { require_cols(d,id_col,context); keys <- as.character(d[[id_col]]) }
  else keys <- rownames(d)
  check_ids(keys,paste(context,"IDs")); if(!setequal(keys,ids)) stop(context,": unmatched barcode sets; never assume row order")
  out <- d[match(ids,keys),,drop=FALSE]; rownames(out) <- ids; out
}
read_benchmark <- function(path,ids) {
  d <- read_csv(path); require_cols(d,methods_hh,path); d <- align_rows(d,ids,path)
  d <- d[,names(d) %in% methods_hh,drop=FALSE]
  if(!all(vapply(d,is.numeric,logical(1)))||any(is.infinite(as.matrix(d)))) stop(path,": infinite/non-numeric score")
  d
}
get_meta <- function(x) { ids <- colnames(x); align_rows(x@meta.data,ids,"Seurat metadata") }
get_image_coords <- function(x) align_rows(x@images[["slice1"]]@coordinates,colnames(x),"slice1 coordinates")
get_layer <- function(x,assay,layer="data") {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") SeuratObject::GetAssayData(x,assay=assay,layer=layer)
  else SeuratObject::GetAssayData(x,assay=assay,slot=layer)
}
# Normalized Hill curve reconstruction, independent of plotting objects.
reconstruct_decay <- function(ki,n,B=physical_B_um) {
  stopifnot(length(ki)==1L,length(n)==1L,length(B)==1L,all(is.finite(c(ki,n,B))),ki>0,n>0,B>0,B==as.integer(B))
  d <- seq.int(0,B); w <- 1/(1+((d/B)/ki)^n)
  if(!all(is.finite(w))||diff(range(w))<=0) stop("Degenerate decay")
  data.frame(Distance=d,Diffusion=(w-min(w))/diff(range(w)))
}
fit_row <- function(x,ligand="IL1B") {
  d <- as.data.frame(x@Diffusion@ligand_diff)
  if(!"r" %in% names(d) && "coupling" %in% names(d)) d$r <- d$coupling
  require_cols(d,c("Ligand","ki","n","r","p.value"),"fit table")
  d <- d[d$Ligand==ligand,,drop=FALSE]; stopifnot(nrow(d)==1L,all(is.finite(c(d$ki,d$n,d$r,d$p.value))))
  d
}
feature_vec <- function(mat,ids,ligand="IL1B") {
  stopifnot(ligand %in% colnames(mat),setequal(rownames(mat),ids),!anyDuplicated(rownames(mat)))
  v <- as.numeric(mat[ids,ligand]); stopifnot(all(is.finite(v))); setNames(v,ids)
}
aggregate_vec <- function(x,ids) feature_vec(x@Lidarscore@aggregated_score,ids)
spatial_files <- c("Spatial_plot.csv","Distance F2M.csv")
feature_files <- c("ligand_IL1B_diffusion.csv","IL1B_ligandexp.csv","IL1B_ligandconc.csv","IL1B_ligandact.csv","IL1B_ligandrec.csv","IL1B_cor.csv","Celltype.csv","Celltype_receiverscore.csv")
group_files <- c("receiverscore_distance.csv","distance_cluster.csv","cluster_spatial.csv")
benchmark_dirs <- c("ct_score","ct_score_imp","score","score_imp","score_dis","score_dis_imp")
benchmark_suffix <- function(d) if(startsWith(d,"ct_score")) "_ct_score.csv" else if(startsWith(d,"score_dis")) "_receiverscore_distance.csv" else "_score.csv"
benchmark_files <- unlist(lapply(benchmark_dirs,function(d) file.path(d,paste0(methods_hh,benchmark_suffix(d)))),use.names=FALSE)
rank_files <- c("Method_comparison_fibroblast_raw.csv","Method_comparison_rank_decay_curve.csv","Method_comparison_score_summary.csv","Method_comparison_spearman.csv","Method_comparison_rank_source_data.csv","Method_comparison_source_data.rds")
il1b_sc_files <- c("Dotplot_IL1B_SC_source_data.csv","Dotplot_IL1B_ST_celltype_source_data.csv","Dotplot_IL1B_ST_sample_source_data.csv","IL1B_dotplot_source_data.rds")
signature_files <- c("Signature_across_regions.csv","Signature_across_days.csv")
roc_experiments <- c("NHDF","FAP","IL1BmAb")
# Canonical keys for legacy feature CSV files. Never guess if several numeric candidates remain.
canonical_feature <- function(d,context="spatial feature",mapping=NULL) {
  if(!is.null(mapping)) {
    require_cols(d,unname(mapping),context)
    out <- data.frame(x=d[[mapping[["x"]]]],y=d[[mapping[["y"]]]],feature=d[[mapping[["feature"]]]])
    stopifnot(all(vapply(out,is.numeric,logical(1))),all(is.finite(out$x)),all(is.finite(out$y)),!any(is.infinite(out$feature)))
    return(out)
  }
  pairs <- list(c("x","y"),c("X","Y"),c("spatial_x","spatial_y"),c("row","col"),c("imagerow","imagecol"))
  hit <- Filter(function(p) all(p %in% names(d)),pairs)
  if(!length(hit)) stop(context,": cannot identify plotted coordinates; supply feature mapping")
  xy <- hit[[1L]]
  candidates <- intersect(c("feature","Feature","value","Value","exp","expression","score","receiver_score","ligand_feature","ligand_exp","IL1B","color","zscore","one_ligand_feature"),names(d))
  candidates <- candidates[vapply(d[candidates],is.numeric,logical(1))]
  if(length(candidates)!=1L) {
    excluded <- c(xy,"x","y","X","Y","row","col","imagerow","imagecol","spatial_x","spatial_y","cell","spot_id","cell_id","barcode","Cell","id","...1","row.names","")
    candidates <- setdiff(names(d)[vapply(d,is.numeric,logical(1))],c(excluded,grep("^\\.row_index_",names(d),value=TRUE)))
  }
  if(length(candidates)!=1L) stop(context,": ambiguous plotted feature: ",paste(candidates,collapse=", "))
  out <- data.frame(x=d[[xy[1]]],y=d[[xy[2]]],feature=d[[candidates]])
  stopifnot(all(vapply(out,is.numeric,logical(1))),all(is.finite(out$x)),all(is.finite(out$y)),!any(is.infinite(out$feature)))
  out
}
# Recover the patient-region time mapping from the archived fibroblast metadata.
make_time_mapping <- function(meta) {
  require_cols(meta,c("patient_region_id","days.after.infarction"))
  d <- unique(data.frame(patient_region_id=as.character(meta$patient_region_id),days.after.infarction=as.character(meta$days.after.infarction)))
  d <- d[!is.na(d$patient_region_id)&nzchar(d$patient_region_id),,drop=FALSE]
  ids <- unique(d$patient_region_id)
  value <- vapply(ids,function(id) {
    v <- unique(d$days.after.infarction[d$patient_region_id==id]); v <- v[!is.na(v)&nzchar(v)&v!="NA"]
    if(length(v)>1L) stop("Conflicting days for ",id)
    if(length(v)) v else NA_character_
  },character(1))
  data.frame(patient_region_id=ids,days.after.infarction=unname(value))
}
# Centralized verified transfer metadata schema and source paths.
roc_transfer_fields <- list(NHDF="predicted.NHDF_IL1B",FAP=c("predicted.condition_4group","predicted.condition_4group.score"),IL1BmAb="predicted.condition_sham_iso.score")
# Extract exact thresholded labels from transferred metadata, not from an assumed class label.
validate_prediction_score <- function(x) {
  stopifnot(is.numeric(x),length(x)>0L,all(is.finite(x)),all(x>=-1e-8 & x<=1+1e-8))
}
threshold_labels <- function(nhdf,fap,mab,ids) {
  a <- align_rows(nhdf,ids,"NHDF transfer","cell")
  b <- align_rows(fap,ids,"FAP transfer","cell")
  z <- align_rows(mab,ids,"IL1BmAb transfer","cell")
  require_cols(a,roc_transfer_fields$NHDF); require_cols(b,roc_transfer_fields$FAP); require_cols(z,roc_transfer_fields$IL1BmAb)
  stopifnot(!anyNA(a$predicted.NHDF_IL1B),!anyNA(b$predicted.condition_4group))
  validate_prediction_score(b$predicted.condition_4group.score); validate_prediction_score(z$predicted.condition_sham_iso.score)
  data.frame(cell=ids,NHDF=ifelse(a$predicted.NHDF_IL1B=="IL1B","IL1B","Control"),FAP=ifelse(b$predicted.condition_4group=="Isotype_Pos" & b$predicted.condition_4group.score>0.5,"IL1B","Control"),IL1BmAb=ifelse(z$predicted.condition_sham_iso.score>0.9,"IL1B","Control"))
}

# Compare unordered spatial coordinate grids, allowing CSV floating-point roundoff.
same_xy <- function(a,b) {
  if(nrow(a)!=nrow(b)) return(FALSE)
  a <- a[order(a$x,a$y),c("x","y"),drop=FALSE]
  b <- b[order(b$x,b$y),c("x","y"),drop=FALSE]
  isTRUE(all.equal(unname(as.matrix(a)),unname(as.matrix(b)),tolerance=1e-8,check.attributes=FALSE))
}
# The historical bin is 100 micrometers on the reported physical axis, not necessarily
# 100 in the coordinate units stored in the fit. Recompute using a verified geometry.
coordinate_xy <- function(d,ids,context="coordinates") {
  d <- align_rows(as.data.frame(d),ids,context)
  pairs <- list(c("X","Y"),c("x","y"),c("col","row"),c("imagecol","imagerow"),c("imagecl","imagerow"),c("pxl_col_in_fullres","pxl_row_in_fullres"),c("spatial_x","spatial_y"))
  found <- Filter(function(z) all(z%in%names(d)),pairs)
  if(!length(found)) stop(context,": no recognized coordinate pair")
  a <- d[,found[[1L]],drop=FALSE]; names(a) <- c("x","y")
  stopifnot(all(vapply(a,is.numeric,logical(1))),all(is.finite(as.matrix(a)))); a
}
coordinate_source <- function(seu,kind="tissue") {
  ids <- colnames(seu)
  if(kind=="tissue") return(coordinate_xy(Seurat::GetTissueCoordinates(seu),ids,"tissue coordinates"))
  d <- get_image_coords(seu)
  cols <- switch(kind,array=c("col","row"),image=c("imagecol","imagerow"),stop("Unknown coordinate source: ",kind))
  require_cols(d,cols,kind); out <- d[,cols,drop=FALSE]; names(out) <- c("x","y")
  stopifnot(all(is.finite(as.matrix(out)))); out
}
# Fit a 2D similarity transform using all spots. This checks geometry, not absolute units.
geometry_comparison <- function(candidate,reference) {
  a <- as.matrix(candidate[,c("x","y")]); b <- as.matrix(reference[,c("x","y")])
  aa <- sweep(a,2,colMeans(a)); bb <- sweep(b,2,colMeans(b))
  if(qr(aa)$rank!=2L||qr(bb)$rank!=2L) stop("Degenerate coordinate geometry")
  T <- qr.solve(aa,bb); fit <- aa%*%T
  scale_ratio <- sqrt(sum(T^2)/2)
  residual <- max(abs(fit-bb))/max(abs(bb))
  orthogonal_error <- max(abs(crossprod(T)/(scale_ratio^2)-diag(2)))
  data.frame(scale_ratio=scale_ratio,relative_residual=residual,orthogonal_error=orthogonal_error,geometry_match=is.finite(residual)&&is.finite(orthogonal_error)&&residual<1e-7&&orthogonal_error<1e-7)
}


