source("00_Functions.R", local=TRUE)
options(digits=7)
# Construct sample-level coupling and join precomputed clinical endpoints.

library(dplyr)
library(tidyr)

# Create output directories----

dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

diffusion_df <- readRDS(
  file.path(diffusion_dir, "ligand_diffusion_long.rds")
)

meta_clinical <- readRDS(
  clinical_file
)

stopifnot(setequal(unique(diffusion_df$Sample),selected_samples_qc))
# Clinical times must already have been corrected by input preparation.
stopifnot(all(c("rfi_years","os_years") %in% names(meta_clinical)), !any(meta_clinical$rfi_years > meta_clinical$os_years,na.rm=TRUE))
# Check required columns----

required_diffusion_cols <- c(
  "Sample",
  "Ligand",
  "r",
  "p.value"
)

required_clinical_cols <- c(
  "SEQ.ID",
  "composite_event",
  "composite_time"
)

missing_diffusion_cols <- setdiff(
  required_diffusion_cols,
  colnames(diffusion_df)
)

missing_clinical_cols <- setdiff(
  required_clinical_cols,
  colnames(meta_clinical)
)

if (length(missing_diffusion_cols) > 0) {
  stop(
    "Missing columns in diffusion data: ",
    paste(missing_diffusion_cols, collapse = ", ")
  )
}

if (length(missing_clinical_cols) > 0) {
  stop(
    "Missing columns in clinical data: ",
    paste(missing_clinical_cols, collapse = ", ")
  )
}

# Check precomputed clinical endpoints and sample IDs.

check_unique_ids(meta_clinical$SEQ.ID, "Clinical SEQ.ID")
meta_clinical$SEQ.ID <- as.character(meta_clinical$SEQ.ID)
if (!is.numeric(meta_clinical$composite_event) ||
    any(!is.na(meta_clinical$composite_event) & !meta_clinical$composite_event %in% c(0, 1))) {
  stop("Precomputed composite_event must be numeric 0/1 or NA.")
}
if (!is.numeric(meta_clinical$composite_time)) stop("Precomputed composite_time must be numeric (days).")
if (any(!is.na(meta_clinical$composite_time) & (!is.finite(meta_clinical$composite_time) | meta_clinical$composite_time <= 0))) {
  stop("Non-missing composite_time must be finite and positive.")
}

# Retain available clinical fields.
clinical_columns <- c("SEQ.ID", "composite_event", "composite_time",
                      "Relapse", "OS_status", "rfi_years", "os_years")
write.csv(meta_clinical, file.path(table_dir, "clinical_meta_clean.csv"), row.names = FALSE)

# Check sample IDs----

lidar_samples <- diffusion_df %>%
  filter(!is.na(Sample)) %>%
  distinct(Sample) %>%
  pull(Sample)

clinical_samples <- meta_clinical %>%
  filter(!is.na(SEQ.ID)) %>%
  distinct(SEQ.ID) %>%
  pull(SEQ.ID)

missing_clinical <- setdiff(
  lidar_samples,
  clinical_samples
)

missing_lidar <- setdiff(
  clinical_samples,
  lidar_samples
)

if (length(missing_clinical) > 0) {
  warning(
    "LiDAR samples without clinical data: ",
    paste(missing_clinical, collapse = ", ")
  )
}

if (length(missing_lidar) > 0) {
  message(
    "Clinical samples without LiDAR data: ",
    paste(missing_lidar, collapse = ", ")
  )
}

# Check ligand-sample uniqueness----

if (anyNA(diffusion_df$Sample) || anyNA(diffusion_df$Ligand) ||
    any(!nzchar(as.character(diffusion_df$Sample))) ||
    any(!nzchar(as.character(diffusion_df$Ligand)))) {
  stop("Diffusion data contain missing sample or ligand identifiers.")
}

coupling_duplicates <- diffusion_df %>%
  dplyr::count(
    Sample,
    Ligand
  ) %>%
  dplyr::filter(
    n > 1
  )

if (nrow(coupling_duplicates) > 0) {


  stop(
    "Duplicated Sample-Ligand pairs found in coupling data."
  )
}

# Define valid sample-level coupling----

ligand_sample_coupling <- diffusion_df %>%
  mutate(
    r_raw = r,
    pass = is.finite(r_raw) &
      is.finite(p.value) &
      r_raw > diffusion_r_cutoff &
      p.value < diffusion_p_cutoff
  ) %>%
  group_by(Sample) %>%
  mutate(
    n_pass_ligands = sum(pass),
    sample_pass = n_pass_ligands >= min_pass_ligands
  ) %>%
  ungroup()

# Export sample QC before retaining eligible samples.
sample_qc <- ligand_sample_coupling %>%
  distinct(Sample, n_pass_ligands, sample_pass)
sample_qc <- full_join(data.frame(Sample = clinical_samples), sample_qc, by = "Sample") %>%
  mutate(has_lidar = Sample %in% lidar_samples,
         has_clinical = Sample %in% clinical_samples,
         sample_pass = coalesce(sample_pass, FALSE))
write.csv(sample_qc, file.path(table_dir, "sample_coupling_QC.csv"), row.names = FALSE)

endpoint_check <- meta_clinical %>%
  transmute(SEQ.ID, missing_event = is.na(composite_event),
            missing_time = is.na(composite_time),
            sample_pass = SEQ.ID %in% sample_qc$Sample[sample_qc$sample_pass])
write.csv(endpoint_check, file.path(table_dir, "clinical_endpoint_check.csv"), row.names = FALSE)

ligand_sample_coupling <- ligand_sample_coupling %>%
  filter(sample_pass) %>%
  mutate(
    r = if_else(pass, r_raw, 0)
  )

# Save observed sample-level coupling----

saveRDS(
  ligand_sample_coupling,
  file.path(
    intermediate_dir,
    "ligand_sample_coupling.rds"
  )
)

write.csv(
  ligand_sample_coupling,
  file.path(
    table_dir,
    "ligand_sample_coupling.csv"
  ),
  row.names = FALSE
)

# Add clinical information----

ligand_clinical_observed <- ligand_sample_coupling %>%
  rename(
    SEQ.ID = Sample
  ) %>%
  left_join(
    meta_clinical %>%
      dplyr::select(any_of(clinical_columns)),
    by = "SEQ.ID"
  )

# Check clinical matching----

unmatched_samples <- ligand_clinical_observed %>%
  filter(
    is.na(composite_event) &
      is.na(composite_time)
  ) %>%
  distinct(
    SEQ.ID
  ) %>%
  pull(
    SEQ.ID
  )

if (length(unmatched_samples) > 0) {
  warning(
    "Samples without matched survival data: ",
    paste(unmatched_samples, collapse = ", ")
  )
}

# Build complete ligand-sample matrix----

all_ligands <- diffusion_df %>%
  filter(
    !is.na(Ligand)
  ) %>%
  distinct(
    Ligand
  ) %>%
  pull(
    Ligand
  )

valid_samples <- ligand_sample_coupling %>%
  filter(
    !is.na(Sample)
  ) %>%
  distinct(
    Sample
  ) %>%
  pull(
    Sample
  )

ligand_clinical_coupling <- tidyr::crossing(
  Ligand = all_ligands,
  SEQ.ID = valid_samples
) %>%
  left_join(
    ligand_clinical_observed %>%
      dplyr::select(
        Ligand,
        SEQ.ID,
        r
      ),
    by = c(
      "Ligand",
      "SEQ.ID"
    )
  ) %>%
  mutate(
    r = replace_na(
      r,
      0
    )
  ) %>%
  left_join(
    meta_clinical %>%
      dplyr::select(any_of(clinical_columns)),
    by = "SEQ.ID"
  ) %>%
  mutate(
    Patient.ID = SEQ.ID,
    GSE.ID = SEQ.ID
  )

# Check final matrix----

if (length(valid_samples) == 0) stop("No samples passed coupling QC.")

expected_rows <- length(all_ligands) * length(valid_samples)

if (nrow(ligand_clinical_coupling) != expected_rows) {
  stop(
    "Unexpected number of rows in the complete ligand-sample matrix."
  )
}

if (anyDuplicated(
  ligand_clinical_coupling[
    c(
      "Ligand",
      "SEQ.ID"
    )
  ]
)) {
  stop(
    "Duplicated Ligand-SEQ.ID pairs found in the final matrix."
  )
}

check_final_people(cohort, ligand_clinical_coupling, "SEQ.ID")
# Save complete coupling data----

saveRDS(
  ligand_clinical_coupling,
  file.path(
    intermediate_dir,
    "ligand_clinical_coupling.rds"
  )
)

write.csv(
  ligand_clinical_coupling,
  file.path(
    table_dir,
    "ligand_clinical_coupling.csv"
  ),
  row.names = FALSE
)

# Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "04_build_sample_coupling_sessionInfo.txt"
  )
)
