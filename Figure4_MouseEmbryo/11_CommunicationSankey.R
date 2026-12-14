# Summarize directed spot-to-spot pairwise scores by anatomical and CCC groups.
source("00_Functions.R")
source("export_plotdata.R")
library(Matrix)
library(Seurat)
x <- readRDS(lidar_file)
# Use the final matched ligand set and assignments from the clustering step.
params <- readRDS(file.path(ccc_intermediate_dir, "ccc_clustering_parameters.rds"))
ligands <- as.character(params$selected_ligands$Ligand)
stopifnot(length(ligands) > 0L, !anyNA(ligands), !anyDuplicated(ligands))
seu <- readRDS(file.path(ccc_intermediate_dir, "seu_ccc_clustered.rds"))
ids <- x@cellname
meta <- seu[[]]
stopifnot(setequal(ids, rownames(meta)), all(c("annotation","ccc_cluster") %in% names(meta)))
groups <- lapply(c("annotation","ccc_cluster"), function(field) {
  setNames(as.character(meta[ids,field]),ids)
})
names(groups) <- c("annotation","ccc_cluster")
stopifnot(!anyNA(unlist(groups)))
rm(seu, meta)
# Within-group pairs include the diagonal. Each ligand contributes once per group pair.
by_group <- lapply(groups,function(g) list())
for (lig in ligands) {
  message("Pairwise summary: ",lig)
  # Keep at most one newly computed pairwise matrix in memory.
  tmp <- ComputeScores(x, mode="pairwise", ligand_list=lig,
                       pval=lidar_diffusion_p_cutoff, coupling=lidar_diffusion_r_cutoff,
                       imp=TRUE, Log=FALSE)
  mat <- tmp@Lidarscore@pairwise_score[[lig]]
  rm(tmp)
  if (is.null(mat)) stop("Missing pairwise matrix: ",lig)
  stopifnot(setequal(rownames(mat),ids),setequal(colnames(mat),ids))
  mat <- mat[ids,ids,drop=FALSE]
  for (nm in names(groups)) {
    g <- groups[[nm]]; lev <- unique(g); ix <- split(seq_along(g),factor(g,levels=lev))
    d <- bind_rows(lapply(lev,function(s) bind_rows(lapply(lev,function(r) {
      a <- mat[ix[[s]],ix[[r]],drop=FALSE]; a <- Matrix::drop0(a)
      vals <- a@x[a@x>0]; total <- length(ix[[s]])*length(ix[[r]])
      data.frame(sender_type=s,receiver_type=r,total_pairs=total,positive_pairs=length(vals),proportion=length(vals)/total,mean_positive_score=if(length(vals)) mean(vals) else NA_real_,ligand=lig)
    }))))
    vals <- d$mean_positive_score; good <- is.finite(vals)
    d$norm_intensity <- NA_real_
    if(any(good)) { rg <- range(vals[good]); d$norm_intensity[good] <- if(diff(rg)>0) (vals[good]-rg[1])/diff(rg) else 0 }
    by_group[[nm]][[lig]] <- d
  }
  rm(mat); gc()
}
result <- lapply(by_group,bind_rows)
for(nm in names(result)) export_sankey_from_ligands(result[[nm]],nm)
saveRDS(result,file.path(pairwise_intermediate_dir,"communication_sankey_result.rds"))
