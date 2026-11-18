# Analyze EFNB2 cell-type pair communication----

library(Matrix)
library(dplyr)
library(tidyr)

## Load data----

pairwise_score_list <- readRDS(
  pairwise_score_file
)

c2l_major_list <- readRDS(
  c2l_major_file
)

r_patient_max <- readRDS(
  patient_file
)

## Prepare clinical data----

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
  select(
    GSE.ID,
    Patient.ID,
    r,
    death,
    death_5y
  )

sample_survival <- clinical_EFNB2 %>%
  filter(
    !is.na(GSE.ID)
  ) %>%
  pull(
    GSE.ID
  )

analysis_samples <- Reduce(
  intersect,
  list(
    sample_survival,
    names(pairwise_score_list),
    names(c2l_major_list)
  )
)

message(
  "Pairwise score samples: ",
  length(pairwise_score_list)
)

message(
  "Samples used for pairwise analysis: ",
  length(analysis_samples)
)

## Calculate pair strength----

all_pairwise <- list()

for(i in seq_along(analysis_samples)){

  sample_name <- analysis_samples[i]

  message(
    "[",
    i,
    "/",
    length(analysis_samples),
    "] ",
    sample_name
  )

  res <- tryCatch(
    calculate_pair_strength(
      pairwise_score =
        pairwise_score_list[[sample_name]],
      c2l_mat =
        c2l_major_list[[sample_name]],
      sample_name =
        sample_name,
      ligand =
        target_ligand
    ),
    error = function(e){
      message(
        "Skip ",
        sample_name,
        ": ",
        e$message
      )
      NULL
    }
  )

  if(!is.null(res)){
    all_pairwise[[sample_name]] <- res
  }
}

pairwise_df <- bind_rows(
  all_pairwise
)

if (nrow(pairwise_df) == 0L) stop("No matched precomputed pairwise scores.")

## Rank pairs within samples----

pairwise_rank <- rank_pairwise_strength(
  pairwise_df = pairwise_df,
  exclude_self = pairwise_exclude_self
)

## Define clinical groups----

sample_alive_5y <- clinical_EFNB2 %>%
  filter(
    death_5y == 0
  ) %>%
  pull(
    GSE.ID
  ) %>%
  intersect(
    analysis_samples
  )

sample_death_5y <- clinical_EFNB2 %>%
  filter(
    death_5y == 1
  ) %>%
  pull(
    GSE.ID
  ) %>%
  intersect(
    analysis_samples
  )

## Summarize pair ranks----

overall_rank_all <- summarise_pair_rank(
  pairwise_rank = pairwise_rank,
  samples = analysis_samples,
  top_percentile = pairwise_top_percentile
)

overall_rank_alive <- summarise_pair_rank(
  pairwise_rank = pairwise_rank,
  samples = sample_alive_5y,
  top_percentile = pairwise_top_percentile
)

overall_rank_death <- summarise_pair_rank(
  pairwise_rank = pairwise_rank,
  samples = sample_death_5y,
  top_percentile = pairwise_top_percentile
)

## Compare death and alive----

pair_rank_delta <- compare_pair_rank_groups(
  death_rank = overall_rank_death,
  alive_rank = overall_rank_alive
)

## Save results----

pairwise_results <- list(
  strength = pairwise_df,
  rank = pairwise_rank,
  overall = overall_rank_all,
  alive_5y = overall_rank_alive,
  death_5y = overall_rank_death,
  death_vs_alive = pair_rank_delta
)

saveRDS(
  pairwise_results,
  file.path(
    intermediate_dir,
    "EFNB2_pairwise_celltype_results.rds"
  )
)

write.csv(
  pairwise_df,
  file.path(
    table_dir,
    "EFNB2_pairwise_celltype_strength.csv"
  ),
  row.names = FALSE
)

write.csv(
  pairwise_rank,
  file.path(
    table_dir,
    "EFNB2_pairwise_celltype_rank.csv"
  ),
  row.names = FALSE
)

write.csv(
  overall_rank_all,
  file.path(
    table_dir,
    "EFNB2_pairwise_rank_all.csv"
  ),
  row.names = FALSE
)

write.csv(
  overall_rank_alive,
  file.path(
    table_dir,
    "EFNB2_pairwise_rank_alive_5y.csv"
  ),
  row.names = FALSE
)

write.csv(
  overall_rank_death,
  file.path(
    table_dir,
    "EFNB2_pairwise_rank_death_5y.csv"
  ),
  row.names = FALSE
)

write.csv(
  pair_rank_delta,
  file.path(
    table_dir,
    "EFNB2_pairwise_rank_death_vs_alive_5y.csv"
  ),
  row.names = FALSE
)

## Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
      "`04_EFNB2_pairwise_analysis`_sessionInfo.txt"
  )
)
