# Fit the main analysis and nine additional sensitivity settings with LiDAR.
source("00_Functions.R")
suppressPackageStartupMessages(library(Seurat))
set.seed(123L)
# Load shared human NicheNet priors.
priors <- load_nichenet_prior(species = "human")
seu_anno <- qs::qread(preprocessed_path)
DefaultAssay(seu_anno) <- "SCT"
# Detection fraction in normalized SCT data, matching the historical calculation.
mat <- if (utils::packageVersion("SeuratObject") >= "5.0.0") GetAssayData(seu_anno, assay = "SCT", layer = "data") else GetAssayData(seu_anno, assay = "SCT", slot = "data")
write_table(data.frame(gene = rownames(mat), pct = Matrix::rowMeans(mat > 0)), "gene_pct.csv")
rm(mat)
# Use the package workflow specified for this project.
stopifnot(all(c("bin", "n_bins") %in% names(formals(BinLigandExpr))))
coords <- seu_anno@images$spatial@coordinates
stopifnot(!anyDuplicated(rownames(coords)), all(colnames(seu_anno) %in% rownames(coords)))
coords <- coords[colnames(seu_anno), c("x", "y"), drop = FALSE]
x <- CreateLiDAR(seu_anno, assay = "SCT", ligand_target_matrix = priors$ligand_target_matrix,
                 lr_network = priors$lr_network, coord = coords, coord_cols = c("x", "y"))
x <- ImputeExpr(x, nn = 30)
x <- BuildNetworks(x, n = c(500, 700))
x <- InferResponse(x, normalize = TRUE)
qs::qsave(x, "data_intermediate/lidardata_response.qs")
# Each distance fit starts from the same response checkpoint, not the previous fit.
# Main: 10 coordinate units/bin, 50 bins. The shared 10_50 setting is computed once.
settings <- all_settings
settings$max_distance <- settings$bin * settings$n_bins
settings$fit_file <- mapply(fit_path, settings$bin, settings$n_bins)
write_table(settings, "lidar_settings.csv")
for (i in seq_len(nrow(settings))) {
  b <- settings$bin[i]; k <- settings$n_bins[i]
  message("Fitting bin=", b, ", n_bins=", k)
  # The package adds the terminal zero-weight bin and includes self.
  z <- BinLigandExpr(x, bin = b, n_bins = k, imp = TRUE)
  z <- FitPropagation(z, CalcLigandConc = TRUE, imp = TRUE, permutation_p = FALSE)
  tab <- fit_table(z)
  if (b == 10L && k == 50L) {
    z <- ComputeScores(z, mode = "aggregate")
    if (!all(c("CD28", "LTA") %in% colnames(z@Lidarscore@aggregated_score)))
      warning("CD28 or LTA did not pass the current score eligibility filters.")
  }
  qs::qsave(z, fit_path(b,k))
  write.csv(tab, fit_csv_path(b,k), row.names = FALSE)
  rm(z, tab); gc()
}
record_session("02_RunLiDAR")
