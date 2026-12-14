# Export CD28 spatial features and CD28/LTA receptor-positive coupling data.
source("00_Functions.R")
lidardata <- read_fit(10,50)
ids <- as.character(lidardata@cellname)
stopifnot(!anyNA(ids), !anyDuplicated(ids))
pos <- as.data.frame(GetCoords(lidardata))
stopifnot(all(c("x","y") %in% names(pos)))
if ("cell" %in% names(pos)) rownames(pos) <- as.character(pos$cell)
stopifnot(!anyDuplicated(rownames(pos)), setequal(rownames(pos), ids))
pos <- pos[ids, , drop = FALSE]
stopifnot(all(is.finite(pos$x)), all(is.finite(pos$y)))
feature <- function(getter, ligand) get_feature(lidardata, getter, ligand, ids)
ligand <- "CD28"
act <- feature("GetResponse", ligand)
score <- lidardata@Lidarscore@aggregated_score[, ligand, drop = FALSE]
cd28 <- data.frame(cell = ids, x = pos$x, y = pos$y,
  exposure = feature("GetExposure", ligand),
  activity = act, activity_z = as.numeric(scale(act)),
  expression = feature("GetLigandExpr", ligand),
  receptor_exp = feature("GetAvailability", ligand),
  aggregate_score = cell_vector(score, ids, "CD28 aggregate score"))
write_table(cd28, "CD28_spatial_features.csv")
tab <- fit_table(lidardata); d <- tab[tab$Ligand == ligand, , drop = FALSE]
stopifnot(nrow(d) == 1L, is.finite(d$ki), is.finite(d$n), d$ki > 0, d$n > 0)
curve <- plotdata_one_ligand_diff(ligand, d$ki, d$n, d$r, d$p.value, bin = 10, thres = 51)
curve$Ligand <- ligand; curve$r <- d$r; curve$p.value <- d$p.value
write_table(curve, "CD28_diffusion_curve.csv")
cor_df_all <- bind_rows(lapply(c("CD28","LTA"), function(ligand) {
  data.frame(cell = ids, ligand = ligand, exposure = feature("GetExposure", ligand),
    activity = feature("GetResponse", ligand), receptor_exp = feature("GetAvailability", ligand)) %>%
    filter(receptor_exp > 0, is.finite(exposure), is.finite(activity)) %>%
    mutate(exposure_bin = ntile(exposure, 8))
}))
stopifnot(setequal(unique(cor_df_all$ligand), c("CD28","LTA")))
write_table(cor_df_all, "CD28_LTA_exposure_activity_coupling.csv")
record_session("05_LigandFeatures")
