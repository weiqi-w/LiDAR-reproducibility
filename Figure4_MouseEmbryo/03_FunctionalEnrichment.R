# Analyze GO enrichment of high- and low-Moran LiDAR ligands.

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Mm.eg.db)

# Output directory----

figure_dir <- file.path(supp_figure_dir, "moran_function")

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

# Plot high Moran GO----

if (!is.null(go_high)) {
  
  p_high <- plot_go_moran(go_high, label_n = 4, show_labels = TRUE)
  
  ggsave(
    file.path(figure_dir, "moran_high_GO.pdf"),
    p_high,
    width = 8.5,
    height = 5
  )
  
  write.csv(
    go_high,
    file.path(figure_dir, "moran_high_GO_sourcedata.csv"),
    row.names = FALSE
  )
}

# Plot high Moran GO without labels----

if (!is.null(go_high)) {
  
  p_high_notext <- plot_go_moran(go_high, show_labels = FALSE)
  
  ggsave(
    file.path(figure_dir, "moran_high_GO_notext.pdf"),
    p_high_notext,
    width = 7.5,
    height = 4
  )
  
  write.csv(
    go_high,
    file.path(figure_dir, "moran_high_GO_notext_sourcedata.csv"),
    row.names = FALSE
  )
}

# Plot low Moran GO----

if (!is.null(go_low)) {
  
  p_low <- plot_go_moran(go_low, label_n = 4, show_labels = TRUE)
  
  ggsave(
    file.path(figure_dir, "moran_low_GO.pdf"),
    p_low,
    width = 7.5,
    height = 4
  )
  
  write.csv(
    go_low,
    file.path(figure_dir, "moran_low_GO_sourcedata.csv"),
    row.names = FALSE
  )
}

# Plot low Moran GO without labels----

if (!is.null(go_low)) {
  
  p_low_notext <- plot_go_moran(go_low, show_labels = FALSE)
  
  ggsave(
    file.path(figure_dir, "moran_low_GO_notext.pdf"),
    p_low_notext,
    width = 7.5,
    height = 4
  )
  
  write.csv(
    go_low,
    file.path(figure_dir, "moran_low_GO_notext_sourcedata.csv"),
    row.names = FALSE
  )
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
