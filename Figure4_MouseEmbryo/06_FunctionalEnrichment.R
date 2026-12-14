source("00_Functions.R")
# Analyze GO enrichment of high- and low-Moran LiDAR ligands.

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Mm.eg.db)

# Output directory----

figure_dir <- file.path(supp_figure_dir, "FunctionalEnrichment")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Load Moran results----

benchmark_data <- readRDS(file.path(benchmark_intermediate_dir, "benchmark_data.rds"))
moran_lidar <- benchmark_data$moran$LiDAR

# Select high and low Moran ligands----

moran_lidar_sig <- moran_lidar %>%
  filter(!is.na(Moran_I), !is.na(p_value), p_value < moran_p_cutoff)

moran_lidar_high <- moran_lidar_sig %>%
  slice_max(order_by = Moran_I, n = moran_top_n, with_ties = FALSE)

moran_lidar_low <- moran_lidar_sig %>%
  slice_min(order_by = Moran_I, n = moran_top_n, with_ties = FALSE)

high_ligands <- moran_lidar_high$ligand
low_ligands <- moran_lidar_low$ligand

message("High Moran ligands: ", length(high_ligands))
message("Low Moran ligands: ", length(low_ligands))

# Run GO enrichment----

go_high <- run_go_enrichment(
  gene_symbol_vector = high_ligands,
  moran_df = moran_lidar
)

go_low <- run_go_enrichment(
  gene_symbol_vector = low_ligands,
  moran_df = moran_lidar
)

if (is.null(go_high)) {
  warning("No GO enrichment found for high Moran ligands.")
}

if (is.null(go_low)) {
  warning("No GO enrichment found for low Moran ligands.")
}

# Save ligand tables----

write.csv(
  moran_lidar_high,
  file.path(table_dir, "moran_high_top50_ligands.csv"),
  row.names = FALSE
)

write.csv(
  moran_lidar_low,
  file.path(table_dir, "moran_low_top50_ligands.csv"),
  row.names = FALSE
)

# Save GO tables----

if (!is.null(go_high)) {
  write.csv(go_high, file.path(table_dir, "moran_high_GO.csv"), row.names = FALSE)
}

if (!is.null(go_low)) {
  write.csv(go_low, file.path(table_dir, "moran_low_GO.csv"), row.names = FALSE)
}

# Save intermediate results----

moran_function_result <- list(
  high_ligands = moran_lidar_high,
  low_ligands = moran_lidar_low,
  go_high = go_high,
  go_low = go_low
)

saveRDS(
  moran_function_result,
  file.path(moran_intermediate_dir, "moran_function_result.rds")
)

# Session information----

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "03_moran_functional_analysis_sessionInfo.txt")
)

source("export_plotdata.R")
export_go(moran_function_result)
if(!is.null(go_high)) write_table(go_high,"FunctionalEnrichment","moran_high_GO.csv")
if(!is.null(go_low)) write_table(go_low,"FunctionalEnrichment","moran_low_GO.csv")
