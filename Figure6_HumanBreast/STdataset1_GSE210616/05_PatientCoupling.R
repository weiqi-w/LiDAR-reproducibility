source("00_Functions.R", local=TRUE)
options(digits=7)
# Build patient coupling----

library(dplyr)
library(tidyr)
library(stringr)

## Load data----

diffusion_df <- readRDS(
  file.path(diffusion_dir, "ligand_diffusion_long.rds")
)

meta_sample_clinical <- read.csv(
  clinical_file,
  stringsAsFactors = FALSE
)

stopifnot(setequal(unique(diffusion_df$Sample),selected_samples_qc))
## Build sample map----

sample_map <- diffusion_df %>%
  distinct(Sample) %>%
  transmute(
    GSE.ID = Sample,
    Sample.ID = str_extract(Sample, "(?<=_).*")
  )

if (anyNA(sample_map$Sample.ID) || anyDuplicated(sample_map$Sample.ID)) {
  stop("Missing or duplicated Sample.ID in LiDAR sample map.")
}
if (anyDuplicated(meta_sample_clinical$Sample.ID[!is.na(meta_sample_clinical$Sample.ID)])) {
  stop("Duplicated Sample.ID in clinical metadata; resolve before joining.")
}
if (anyDuplicated(diffusion_df[, c("Sample", "Ligand")])) stop("Duplicated sample-ligand records.")

## Prepare clinical data----

meta_clinical_clean <- meta_sample_clinical %>%
  filter(Sample.ID %in% sample_map$Sample.ID) %>%
  dplyr::select(-any_of("GSE.ID")) %>%
  left_join(
    sample_map,
    by = "Sample.ID"
  ) %>%
  mutate(
    death_5y = if_else(
      death == 1 & OS_time < five_year_days,
      1,
      0
    ),
    OS_time_5y = pmin(
      OS_time,
      five_year_days,
      na.rm = FALSE
    )
  )

write.csv(
  meta_clinical_clean,
  file.path(patient_dir, "clinical_clean.csv"),
  row.names = FALSE
)

## Define valid sample-level coupling----

ligand_sample_coupling <- diffusion_df %>%
  mutate(
    r_raw = r,
    pass = !is.na(r_raw) &
      !is.na(p.value) &
      r_raw > diffusion_r_cutoff &
      p.value < diffusion_p_cutoff
  ) %>%
  group_by(Sample) %>%
  mutate(
    n_pass_ligands = sum(pass),
    sample_pass = n_pass_ligands >= min_pass_ligands
  ) %>%
  ungroup() %>%
  filter(sample_pass) %>%
  mutate(
    r = if_else(pass, r_raw, 0)
  )

saveRDS(
  ligand_sample_coupling,
  file.path(patient_dir, "ligand_sample_coupling.rds")
)

write.csv(
  ligand_sample_coupling,
  file.path(patient_dir, "ligand_sample_coupling.csv"),
  row.names = FALSE
)

## Add patient information----
## Build sample-level coupling with clinical data----

coupling_clinical <- ligand_sample_coupling %>%
  rename(
    GSE.ID = Sample
  ) %>%
  left_join(
    meta_clinical_clean,
    by = "GSE.ID"
  )

## Build observed patient-level coupling----

r_patient_observed <- coupling_clinical %>%
  filter(
    !is.na(Patient.ID),
    !is.na(Ligand),
    !is.na(r)
  ) %>%
  group_by(
    Ligand,
    Patient.ID
  ) %>%
  slice_max(
    order_by = r,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

# Exclude patients without any passing selected sample; do not restore them as zeros.
meta_clinical_clean <- meta_clinical_clean %>% filter(Patient.ID %in% coupling_clinical$Patient.ID[!is.na(coupling_clinical$GSE.ID)])
check_final_people(cohort, meta_clinical_clean, "Patient.ID")
write.csv(meta_clinical_clean,file.path(patient_dir,"clinical_clean.csv"),row.names=FALSE)
## Build complete ligand-patient matrix----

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

all_patients <- meta_clinical_clean %>%
  filter(
    !is.na(Patient.ID)
  ) %>%
  distinct(
    Patient.ID
  ) %>%
  pull(
    Patient.ID
  )

r_patient_max <- tidyr::crossing(
  Ligand = all_ligands,
  Patient.ID = all_patients
) %>%
  left_join(
    r_patient_observed %>%
      dplyr::select(
        Ligand,
        Patient.ID,
        GSE.ID,
        r
      ),
    by = c(
      "Ligand",
      "Patient.ID"
    )
  ) %>%
  mutate(
    coupling_GSE.ID = GSE.ID,
    coupling_observed = !is.na(r),
    r = replace_na(r, 0)
  )

## Build patient-level clinical data----

patient_clinical <- meta_clinical_clean %>%
  filter(
    !is.na(Patient.ID)
  ) %>%
  dplyr::select(
    Patient.ID,
    death,
    death_5y,
    OS_time,
    OS_time_5y,
    recurrence,
    any_of("RFS_time")
  ) %>%
  distinct()

## Check clinical consistency----

clinical_duplicates <- patient_clinical %>%
  dplyr::count(
    Patient.ID
  ) %>%
  dplyr::filter(
    n > 1
  )

if(nrow(clinical_duplicates) > 0){
  stop("Some patients have inconsistent clinical information; resolve before joining.")
}

## Add patient-level clinical data----

r_patient_max <- r_patient_max %>%
  left_join(
    patient_clinical,
    by = "Patient.ID"
  )

# Retain only patients with at least one QC-passing selected sample.
patient_qc <- meta_clinical_clean %>%
  filter(!is.na(Patient.ID)) %>%
  group_by(Patient.ID) %>%
  summarise(n_matched_samples = n_distinct(GSE.ID, na.rm = TRUE),
            n_passing_samples = n_distinct(GSE.ID[GSE.ID %in% ligand_sample_coupling$Sample], na.rm = TRUE),
            .groups = "drop")
r_patient_max <- left_join(r_patient_max, patient_qc, by = "Patient.ID")
write.csv(patient_qc, file.path(patient_dir, "patient_coupling_QC.csv"), row.names = FALSE)
# Report patients censored within five years for the binary ROC endpoint.
roc_followup <- patient_clinical %>%
  mutate(early_censored_5y = !is.na(death) & death == 0 & !is.na(OS_time) & OS_time < five_year_days)
write.csv(roc_followup, file.path(patient_dir, "death_5y_followup_check.csv"), row.names = FALSE)
n_early <- sum(roc_followup$early_censored_5y)
if (n_early > 0) warning(n_early, " patients censored before five years; included under the binary endpoint definition.")

## Save patient-level coupling----

saveRDS(r_patient_max, file.path(patient_dir, "ligand_patient_max_coupling.rds"))
write.csv(r_patient_max, file.path(patient_dir, "ligand_patient_max_coupling.csv"), row.names = FALSE)

## Save session info----

writeLines(capture.output(sessionInfo()), file.path(log_dir, "03_build_patient_coupling_sessionInfo.txt"))
