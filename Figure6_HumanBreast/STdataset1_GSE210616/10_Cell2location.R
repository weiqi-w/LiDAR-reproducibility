source("00_CelltypeFunctions.R", local=TRUE)
options(digits=7)
# Prepare Cell2location sample lists----

library(data.table)
library(Matrix)
library(dplyr)

## Load Cell2location data----

c2l_major <- fread(
  c2l_major_raw_file
)

c2l_minor <- fread(
  c2l_minor_raw_file
)

c2l_major <- c2l_major[sample %in% selected_samples_qc]
c2l_minor <- c2l_minor[sample %in% selected_samples_qc]
## Load reference LiDAR scores----

receiver_score_list <- readRDS(
  receiver_score_file
)

message(
  "Receiver score samples: ",
  length(receiver_score_list)
)

message(
  "Major Cell2location rows: ",
  nrow(c2l_major)
)

message(
  "Minor Cell2location rows: ",
  nrow(c2l_minor)
)

## Build major Cell2location list----

c2l_major_list <- build_c2l_list(
  c2l_df = c2l_major,
  reference_score_list = receiver_score_list,
  level = "major"
)

## Build minor Cell2location list----

c2l_minor_list <- build_c2l_list(
  c2l_df = c2l_minor,
  reference_score_list = receiver_score_list,
  level = "minor"
)

## Check results----

message(
  "Major list samples: ",
  length(c2l_major_list)
)

message(
  "Minor list samples: ",
  length(c2l_minor_list)
)

message(
  "Samples shared by major and minor: ",
  length(
    intersect(
      names(c2l_major_list),
      names(c2l_minor_list)
    )
  )
)

## Save lists----

saveRDS(
  c2l_major_list,
  c2l_major_file
)

saveRDS(
  c2l_minor_list,
  c2l_minor_file
)

## Save sample availability----

all_samples <- sort(
  unique(
    c(
      names(receiver_score_list),
      names(c2l_major_list),
      names(c2l_minor_list)
    )
  )
)

availability_df <- data.frame(
  sample = all_samples,
  receiver_score =
    all_samples %in%
    names(receiver_score_list),
  c2l_major =
    all_samples %in%
    names(c2l_major_list),
  c2l_minor =
    all_samples %in%
    names(c2l_minor_list)
)

write.csv(
  availability_df,
  file.path(
    table_dir,
    "cell2location_sample_availability.csv"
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
    "01_prepare_cell2location_lists_sessionInfo.txt"
  )
)

# Export spot matching counts for each deconvolution level.
matching <- bind_rows(lapply(c("major", "minor"), function(level) {
  c2l <- if (level == "major") c2l_major_list else c2l_minor_list
  bind_rows(lapply(names(receiver_score_list), function(sample) {
    score <- to_named_vector(receiver_score_list[[sample]], ligand = target_ligand)
    n_ref <- length(score)
    n_match <- if (sample %in% names(c2l)) nrow(c2l[[sample]]) else 0L
    data.frame(sample = sample, level = level, n_reference = n_ref, n_matched = n_match,
               matched_fraction = if (n_ref > 0L) n_match / n_ref else NA_real_)
  }))
}))
write.csv(matching, file.path(table_dir, "cell2location_spot_matching.csv"), row.names = FALSE)
