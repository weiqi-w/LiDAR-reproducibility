# Analyze EFNB2 sender and receiver cell types----

library(Matrix)
library(dplyr)
library(tidyr)

## Load data----

sender_score_list <- readRDS(
  sender_score_file
)

receiver_score_list <- readRDS(
  receiver_score_file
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

selected_samples <- clinical_EFNB2 %>%
  filter(
    !is.na(GSE.ID)
  ) %>%
  pull(
    GSE.ID
  )

## Define available samples----

analysis_samples <- Reduce(
  intersect,
  list(
    selected_samples,
    names(c2l_major_list),
    union(
      names(sender_score_list),
      names(receiver_score_list)
    )
  )
)

message(
  "Samples for sender/receiver analysis: ",
  length(analysis_samples)
)

## Run all samples----

all_driver_results <- list()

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
    calculate_sample_celltype_driver(
      sample_name = sample_name,
      sender_score_list = sender_score_list,
      receiver_score_list = receiver_score_list,
      c2l_list = c2l_major_list,
      ligand = target_ligand,
      n_perm = driver_n_perm,
      top_quantile = driver_top_quantile,
      seed = 1234
    ),
    error = function(e){
      message(
        "Error ",
        sample_name,
        ": ",
        e$message
      )
      NULL
    }
  )

  all_driver_results[[sample_name]] <- res
}

## Combine results----

driver_df <- bind_rows(
  all_driver_results
)

if (nrow(driver_df) == 0L) stop("No valid sender/receiver results.")

## Define driver status----

driver_df <- driver_df %>%
  mutate(
    driver_score =
      contribution_prop *
      enrichment,

    valid_driver =
      enrichment >
      driver_min_enrichment &
      perm_FDR < 0.05 &
      effective_spots >=
      driver_min_effective_spots &
      contribution_prop >=
      driver_min_contribution,

    robust_driver =
      enrichment >
      driver_robust_enrichment &
      perm_FDR < 0.05 &
      effective_spots >=
      driver_min_effective_spots &
      contribution_prop >=
      driver_min_contribution
  )

## Add clinical information----

driver_df <- driver_df %>%
  left_join(
    clinical_EFNB2,
    by = c(
      "sample" = "GSE.ID"
    )
  )

## Overall death recurrence----

sender_death <- summarize_driver_recurrence(
  driver_df = driver_df,
  direction_use = "sender",
  outcome_col = "death",
  driver_col = "robust_driver",
  min_common_prop = driver_min_common_prop,
  delta_cutoff = driver_delta_cutoff
)

receiver_death <- summarize_driver_recurrence(
  driver_df = driver_df,
  direction_use = "receiver",
  outcome_col = "death",
  driver_col = "robust_driver",
  min_common_prop = driver_min_common_prop,
  delta_cutoff = driver_delta_cutoff
)

## Five-year death recurrence----

sender_death_5y <- summarize_driver_recurrence(
  driver_df = driver_df,
  direction_use = "sender",
  outcome_col = "death_5y",
  driver_col = "robust_driver",
  min_common_prop = driver_min_common_prop,
  delta_cutoff = driver_delta_cutoff
)

receiver_death_5y <- summarize_driver_recurrence(
  driver_df = driver_df,
  direction_use = "receiver",
  outcome_col = "death_5y",
  driver_col = "robust_driver",
  min_common_prop = driver_min_common_prop,
  delta_cutoff = driver_delta_cutoff
)

## Save results----

driver_results <- list(
  driver = driver_df,
  sender_death = sender_death,
  receiver_death = receiver_death,
  sender_death_5y = sender_death_5y,
  receiver_death_5y = receiver_death_5y
)

saveRDS(
  driver_results,
  file.path(
    intermediate_dir,
    "EFNB2_sender_receiver_results.rds"
  )
)

write.csv(
  driver_df,
  file.path(
    table_dir,
    "EFNB2_sender_receiver_driver.csv"
  ),
  row.names = FALSE
)

write.csv(
  sender_death$all,
  file.path(
    table_dir,
    "EFNB2_sender_driver_death.csv"
  ),
  row.names = FALSE
)

write.csv(
  receiver_death$all,
  file.path(
    table_dir,
    "EFNB2_receiver_driver_death.csv"
  ),
  row.names = FALSE
)

write.csv(
  sender_death_5y$all,
  file.path(
    table_dir,
    "EFNB2_sender_driver_death_5y.csv"
  ),
  row.names = FALSE
)

write.csv(
  receiver_death_5y$all,
  file.path(
    table_dir,
    "EFNB2_receiver_driver_death_5y.csv"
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
    "03_EFNB2_sender_receiver_analysis_sessionInfo.txt"
  )
)
