# Compare propagation profiles among the combined top 50 classified ligands.
source("00_Functions.R")
require_files(c("data/LigandType.csv", "Plotdata/gene_pct.csv", fit_path(10,50)))
lidardata <- read_fit(10,50)
ligand_type <- read.csv("data/LigandType.csv", stringsAsFactors = FALSE)
stopifnot(all(c("Ligand","Type") %in% names(ligand_type)))
gene_pct <- read_table("gene_pct.csv", c("gene","pct"))
# Receptor detection uses non-imputed expression.
core <- GetAvailability(lidardata, imp = FALSE)
core_exp <- t(core)
stopifnot(!is.null(rownames(core_exp)), !anyDuplicated(rownames(core_exp)), setequal(colnames(core_exp), lidardata@cellname))
core_pct <- data.frame(gene = rownames(core_exp), re_pct = calc_pct(core_exp))
write_table(core_pct, "core_pct.csv")
ligand_diff <- filter_ligand_diff(lidardata, gene_pct, core_pct,
  ligand_type$Ligand[ligand_type$Type == "Secreted"],
  ligand_type$Ligand[ligand_type$Type == "Membrane"],
  pct_threshold = 0, r_n = 50, p_threshold = 0.0001)
write_table(ligand_diff, "Diffusion by Type.csv")
curve_df <- analyze_ligand_diff(ligand_diff, bin = 10, thres = 50)
write_table(curve_df, "Diffusion curve by Type.csv")
record_session("04_LigandTypes")
