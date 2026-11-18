# Compare diffusion profiles of secreted and membrane ligands among the top 50 ranked ligands.

library(Seurat)
library(dplyr)
library(qs)
library(ggplot2)

lidar_dir <- "2_LiDAR"
output_dir <- file.path(lidar_dir, "Plot")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Compare the top 50 secreted and membrane ligands combined.
ligand_type = read.csv(file.path(lidar_dir, "LigandType.csv"))
secreted_ligand = ligand_type %>% filter(Type == "Secreted") %>% pull(Ligand)
membrane_ligand = ligand_type %>% filter(Type == "Membrane") %>% pull(Ligand)

lidardata = qread(file.path(lidar_dir, "lidardata_bin10_thres50.qs"))
# Read ligand detection fractions.
gene_pct = read.csv(file.path(lidar_dir, "gene_pct.csv"))

core_exp = t(get_ligand_cores_receptor_exp(lidardata, imp = FALSE))
core_pct = data.frame(gene = rownames(core_exp),
                      re_pct = calc_pct(core_exp))

ligand_diff <- filter_ligand_diff(lidardata,gene_pct,core_pct,secreted_ligand,membrane_ligand,
                                  pct_threshold = 0.00,
                                  r_n = 50,
                                  p_threshold = 0.0001)

write.csv(ligand_diff, file.path(output_dir, "Diffusion by Type.csv"))

ligand_diff %>% arrange(-r)
curve_df <- analyze_ligand_diff(ligand_diff, bin = 10, thres = 50)

curve_df |>
  dplyr::group_by(Type) |>
  dplyr::summarise(
    n_ligands = dplyr::n_distinct(Ligand),
    .groups = "drop"
  )

write.csv(curve_df, file.path(output_dir, "Diffusion curve by Type.csv"))
p1 = plot_quantile_box(curve_df, n_bins = 20)

pdf(file.path(output_dir, "Diffusion by Type_bin10_thres50.pdf"),
    width = 8, height = 4.5)
print(p1)
dev.off()

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "02_LigandTypes_sessionInfo.txt"))
