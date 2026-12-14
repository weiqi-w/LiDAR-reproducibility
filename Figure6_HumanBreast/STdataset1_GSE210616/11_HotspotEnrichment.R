source("00_CelltypeFunctions.R", local=TRUE)
options(digits=7)
# Analyze EFNB2 hotspot cell composition----

library(Matrix)
library(dplyr)
library(tidyr)

## Load data----

receiver_score_list <- readRDS(
  receiver_score_file
)

c2l_major_list <- readRDS(
  c2l_major_file
)

c2l_minor_list <- readRDS(
  c2l_minor_file
)

r_patient_max <- readRDS(
  patient_file
)

## Prepare patient data----

clinical_EFNB2 <- r_patient_max %>%
  filter(
    Ligand == target_ligand
  ) %>%
  filter(
    !is.na(Patient.ID)
  ) %>%
  distinct(
    Patient.ID,
    .keep_all = TRUE
  ) %>%
  dplyr::select(
    GSE.ID,
    Patient.ID,
    r,
    death,
    death_5y,
    everything()
  )

selected_samples <- clinical_EFNB2 %>%
  filter(
    !is.na(GSE.ID)
  ) %>%
  pull(
    GSE.ID
  )

## Score availability----

message(
  "Receiver score samples: ",
  length(receiver_score_list)
)

message(
  "Selected clinical samples: ",
  length(selected_samples)
)

message(
  "Major c2l samples: ",
  length(c2l_major_list)
)

message(
  "Minor c2l samples: ",
  length(c2l_minor_list)
)

## Spot-level cell-type correlation----

EFNB2_major_cor_df <- calculate_celltype_cor(
  score_list = receiver_score_list,
  c2l_list = c2l_major_list,
  samples = selected_samples,
  ligand = target_ligand
)

EFNB2_minor_cor_df <- calculate_celltype_cor(
  score_list = receiver_score_list,
  c2l_list = c2l_minor_list,
  samples = selected_samples,
  ligand = target_ligand
)

major_cor_consistency <- summarise_cor_consistency(
  EFNB2_major_cor_df
)

minor_cor_consistency <- summarise_cor_consistency(
  EFNB2_minor_cor_df
)

major_cor_r <- test_celltype_cor_vs_r(
  EFNB2_major_cor_df,
  clinical_EFNB2
)

minor_cor_r <- test_celltype_cor_vs_r(
  EFNB2_minor_cor_df,
  clinical_EFNB2
)

## Calculate hotspot enrichment----

EFNB2_major_highlow_df <- calculate_high_low_composition(
  score_list = receiver_score_list,
  c2l_list = c2l_major_list,
  samples = selected_samples,
  ligand = target_ligand,
  high_quantile = hotspot_high_quantile,
  low_quantile = hotspot_low_quantile,
  level = "major",
  min_high_spots = hotspot_min_high_spots,
  min_low_spots = hotspot_min_low_spots,
  pseudocount = hotspot_pseudocount
)

EFNB2_minor_highlow_df <- calculate_high_low_composition(
  score_list = receiver_score_list,
  c2l_list = c2l_minor_list,
  samples = selected_samples,
  ligand = target_ligand,
  high_quantile = hotspot_high_quantile,
  low_quantile = hotspot_low_quantile,
  level = "minor",
  min_high_spots = hotspot_min_high_spots,
  min_low_spots = hotspot_min_low_spots,
  pseudocount = hotspot_pseudocount
)

if (nrow(EFNB2_major_highlow_df) == 0L || nrow(EFNB2_minor_highlow_df) == 0L) {
  stop("No qualifying hotspot comparisons for one or both cell-type levels.")
}

## Test hotspot enrichment----

EFNB2_major_enrichment_summary <- test_high_low_enrichment(
  EFNB2_major_highlow_df
)

EFNB2_minor_enrichment_summary <- test_high_low_enrichment(
  EFNB2_minor_highlow_df
)

## Summarize hotspot composition----

EFNB2_major_high_composition <- summarise_high_composition(
  EFNB2_major_highlow_df
)

EFNB2_minor_high_composition <- summarise_high_composition(
  EFNB2_minor_highlow_df
)

## Test enrichment versus patient coupling----

major_r_res <- test_enrichment_vs_r(
  EFNB2_major_highlow_df,
  clinical_EFNB2
)

minor_r_res <- test_enrichment_vs_r(
  EFNB2_minor_highlow_df,
  clinical_EFNB2
)

major_enrichment_r_df <- major_r_res$data
minor_enrichment_r_df <- minor_r_res$data

EFNB2_major_enrichment_vs_r <- major_r_res$stats
EFNB2_minor_enrichment_vs_r <- minor_r_res$stats

## Save intermediate results----

hotspot_results <- list(
  clinical = clinical_EFNB2,
  major_cor = EFNB2_major_cor_df,
  minor_cor = EFNB2_minor_cor_df,
  major_cor_consistency = major_cor_consistency,
  minor_cor_consistency = minor_cor_consistency,
  major_cor_r = major_cor_r,
  minor_cor_r = minor_cor_r,
  major_highlow = EFNB2_major_highlow_df,
  minor_highlow = EFNB2_minor_highlow_df,
  major_summary = EFNB2_major_enrichment_summary,
  minor_summary = EFNB2_minor_enrichment_summary,
  major_high_composition = EFNB2_major_high_composition,
  minor_high_composition = EFNB2_minor_high_composition,
  major_enrichment_r = major_enrichment_r_df,
  minor_enrichment_r = minor_enrichment_r_df,
  major_enrichment_vs_r = EFNB2_major_enrichment_vs_r,
  minor_enrichment_vs_r = EFNB2_minor_enrichment_vs_r
)

saveRDS(
  hotspot_results,
  file.path(
    intermediate_dir,
    "EFNB2_hotspot_celltype_results.rds"
  )
)

## Save tables----

source("00_CelltypeExport.R",local=TRUE)
export_celltype("hotspot", hotspot_results, table_dir)

## Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "02_EFNB2_hotspot_celltype_analysis_sessionInfo.txt"
  )
)
