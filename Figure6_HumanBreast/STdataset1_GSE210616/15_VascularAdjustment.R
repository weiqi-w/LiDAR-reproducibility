source("00_CelltypeFunctions.R", local=TRUE)
options(digits=7)
# Analyze EFNB2 survival after vascular adjustment----

library(Matrix)
library(dplyr)
library(purrr)
library(survival)
library(broom)
library(ggplot2)
library(patchwork)

# Load data----

r_patient_max <- readRDS(
  patient_file
)

c2l_major_list <- readRDS(
  c2l_major_file
)

# Prepare EFNB2 patient data----

r_patient_EFNB2 <- r_patient_max %>%
  filter(
    Ligand == target_ligand
  )

## Check sample column----

if("coupling_GSE.ID" %in% colnames(r_patient_EFNB2)){

  r_patient_EFNB2 <- r_patient_EFNB2 %>%
    mutate(
      analysis_GSE.ID = coupling_GSE.ID
    )

} else if("GSE.ID" %in% colnames(r_patient_EFNB2)){

  warning(
    "coupling_GSE.ID not found. Using GSE.ID. ",
    "Make sure GSE.ID is the sample that produced the patient-level maximum r."
  )

  r_patient_EFNB2 <- r_patient_EFNB2 %>%
    mutate(
      analysis_GSE.ID = GSE.ID
    )

} else {

  stop(
    "No coupling_GSE.ID or GSE.ID found in r_patient_max."
  )
}

# Calculate sample-level vascular composition----

sample_cellprop <- imap_dfr(
  c2l_major_list,
  function(mat, sample_name){

    mat <- as.matrix(
      mat
    )

    if(
      !"Endothelial" %in% colnames(mat) ||
      !"PVL" %in% colnames(mat)
    ){
      return(NULL)
    }

    rs <- rowSums(
      mat,
      na.rm = TRUE
    )

    keep <- is.finite(rs) &
      rs > 0

    if(sum(keep) == 0){
      return(NULL)
    }

    mat <- mat[
      keep,
      ,
      drop = FALSE
    ]

    prop <- mat /
      rowSums(
        mat,
        na.rm = TRUE
      )

    data.frame(
      GSE.ID = sample_name,
      n_spots = nrow(prop),
      Endothelial_prop = mean(
        prop[, "Endothelial"],
        na.rm = TRUE
      ),
      PVL_prop = mean(
        prop[, "PVL"],
        na.rm = TRUE
      )
    )
  }
)

# Check vascular composition----

message(
  "Cell2location samples: ",
  nrow(sample_cellprop)
)

summary(
  sample_cellprop$Endothelial_prop
)

summary(
  sample_cellprop$PVL_prop
)

vascular_cor <- cor.test(
  sample_cellprop$Endothelial_prop,
  sample_cellprop$PVL_prop,
  method = "spearman",
  exact = FALSE
)

vascular_cor

# Build survival analysis data----

cox_df <- r_patient_EFNB2 %>%
  filter(
    !is.na(Patient.ID),
    !is.na(analysis_GSE.ID),
    is.finite(r),
    !is.na(OS_time_5y),
    is.finite(OS_time_5y),
    OS_time_5y > 0,
    death_5y %in% c(0, 1)
  ) %>%
  distinct(
    Patient.ID,
    .keep_all = TRUE
  ) %>%
  left_join(
    sample_cellprop,
    by = c(
      "analysis_GSE.ID" = "GSE.ID"
    )
  ) %>%
  filter(
    is.finite(Endothelial_prop),
    is.finite(PVL_prop)
  )

# Check analysis cohort----

message(
  "Patients in Cox analysis: ",
  nrow(cox_df)
)

message(
  "5-year deaths: ",
  sum(
    cox_df$death_5y == 1,
    na.rm = TRUE
  )
)

message(
  "5-year alive/censored: ",
  sum(
    cox_df$death_5y == 0,
    na.rm = TRUE
  )
)

table(
  cox_df$death_5y,
  useNA = "ifany"
)

if (nrow(cox_df) < 3L || length(unique(cox_df$death_5y)) < 2L) stop("Insufficient survival observations.")
model_sds <- vapply(cox_df[c("r", "Endothelial_prop", "PVL_prop")], sd, numeric(1))
if (any(!is.finite(model_sds) | model_sds <= 0)) stop("Zero or non-finite variance in Cox covariates.")

# Check correlations----

cor_r_endothelial <- cor.test(
  cox_df$r,
  cox_df$Endothelial_prop,
  method = "spearman",
  exact = FALSE
)

cor_r_pvl <- cor.test(
  cox_df$r,
  cox_df$PVL_prop,
  method = "spearman",
  exact = FALSE
)

cor_endothelial_pvl <- cor.test(
  cox_df$Endothelial_prop,
  cox_df$PVL_prop,
  method = "spearman",
  exact = FALSE
)

cor_r_endothelial
cor_r_pvl
cor_endothelial_pvl

# Standardize variables----

cox_df <- cox_df %>%
  mutate(
    r_z = as.numeric(
      scale(r)
    ),
    Endothelial_z = as.numeric(
      scale(Endothelial_prop)
    ),
    PVL_z = as.numeric(
      scale(PVL_prop)
    )
  )

# Fit Cox models----

## Model 1: EFNB2 coupling----

cox_m1 <- coxph(
  Surv(
    OS_time_5y,
    death_5y
  ) ~ r_z,
  data = cox_df
)

## Model 2: adjust for Endothelial----

cox_m2 <- coxph(
  Surv(
    OS_time_5y,
    death_5y
  ) ~
    r_z +
    Endothelial_z,
  data = cox_df
)

## Model 3: adjust for PVL----

cox_m3 <- coxph(
  Surv(
    OS_time_5y,
    death_5y
  ) ~
    r_z +
    PVL_z,
  data = cox_df
)

## Model 4: adjust for Endothelial and PVL----

cox_m4 <- coxph(
  Surv(
    OS_time_5y,
    death_5y
  ) ~
    r_z +
    Endothelial_z +
    PVL_z,
  data = cox_df
)

# Proportional-hazards diagnostics (do not change the fitted models).
ph_models <- list(unadjusted = cox_m1, endothelial = cox_m2, PVL = cox_m3, endothelial_PVL = cox_m4)
ph_diagnostics <- lapply(ph_models, function(model) {
  tryCatch(as.data.frame(survival::cox.zph(model)$table), error = function(e) {
    warning(conditionMessage(e)); NULL
  })
})
ph_table <- bind_rows(lapply(names(ph_diagnostics), function(nm) {
  x <- ph_diagnostics[[nm]]
  if (is.null(x)) return(data.frame(model = nm, term = NA_character_, chisq = NA_real_, df = NA_real_, p = NA_real_))
  data.frame(model = nm, term = rownames(x), x, row.names = NULL)
}))
write.csv(ph_table, file.path(table_dir, "EFNB2_vascular_cox_PH_diagnostics.csv"), row.names = FALSE)

# Extract Cox results----

extract_cox <- function(
    model,
    model_name
){

  broom::tidy(
    model,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    mutate(
      model = model_name,
      .before = 1
    ) %>%
    dplyr::select(
      model,
      term,
      HR = estimate,
      CI_low = conf.low,
      CI_high = conf.high,
      p = p.value
    )
}

cox_results <- bind_rows(
  extract_cox(
    cox_m1,
    "Model 1: r"
  ),
  extract_cox(
    cox_m2,
    "Model 2: r + Endothelial"
  ),
  extract_cox(
    cox_m3,
    "Model 3: r + PVL"
  ),
  extract_cox(
    cox_m4,
    "Model 4: r + Endothelial + PVL"
  )
)

cox_results

# Save tables----

write.csv(
  sample_cellprop,
  file.path(
    table_dir,
    "EFNB2_sample_vascular_proportion.csv"
  ),
  row.names = FALSE
)

write.csv(
  cox_df,
  file.path(
    table_dir,
    "EFNB2_vascular_adjusted_cox_input.csv"
  ),
  row.names = FALSE
)

write.csv(
  cox_results,
  file.path(
    table_dir,
    "EFNB2_vascular_adjusted_cox_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  cox_results,
  file.path(
    figure_dir,
    "EFNB2_Cox_4_comparison_sourcedata.csv"
  ),
  row.names = FALSE
)

write.csv(
  cox_results,
  file.path(
    figure_dir,
    "EFNB2_Cox_adjustment_comparison_sourcedata.csv"
  ),
  row.names = FALSE
)

# Save correlation results----

cor_results <- data.frame(
  comparison = c(
    "r vs Endothelial proportion",
    "r vs PVL proportion",
    "Endothelial vs PVL proportion"
  ),
  rho = c(
    unname(
      cor_r_endothelial$estimate
    ),
    unname(
      cor_r_pvl$estimate
    ),
    unname(
      cor_endothelial_pvl$estimate
    )
  ),
  p = c(
    cor_r_endothelial$p.value,
    cor_r_pvl$p.value,
    cor_endothelial_pvl$p.value
  )
)

write.csv(
  cor_results,
  file.path(
    table_dir,
    "EFNB2_vascular_proportion_correlations.csv"
  ),
  row.names = FALSE
)

# Save figures----





# Save RDS----

vascular_survival_results <- list(
  sample_cellprop = sample_cellprop,
  cox_input = cox_df,
  correlations = cor_results,
  cox_results = cox_results,
  ph_diagnostics = ph_diagnostics,
  models = list(
    unadjusted = cox_m1,
    endothelial = cox_m2,
    PVL = cox_m3,
    endothelial_PVL = cox_m4
  )
)

saveRDS(
  vascular_survival_results,
  file.path(
    intermediate_dir,
    "EFNB2_vascular_adjusted_survival.rds"
  )
)

# Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "06_EFNB2_vascular_adjusted_survival_sessionInfo.txt"
  )
)
