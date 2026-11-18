# Screen all ligands by composite-event ROC and Cox regression.

library(dplyr)
library(ggplot2)
library(pROC)
library(survival)
library(survminer)

# Create output directories----

dir.create(association_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

ligand_clinical_coupling <- readRDS(
  file.path(
    intermediate_dir,
    "ligand_clinical_coupling.rds"
  )
)

# Check required columns----

required_cols <- c(
  "Ligand",
  "SEQ.ID",
  "r",
  "composite_event",
  "composite_time"
)

missing_cols <- setdiff(
  required_cols,
  colnames(ligand_clinical_coupling)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing columns in coupling data: ",
    paste(missing_cols, collapse = ", ")
  )
}

# Check survival data----

survival_check <- ligand_clinical_coupling %>%
  distinct(
    SEQ.ID,
    composite_event,
    composite_time
  )

if (any(!is.na(survival_check$composite_event) & !survival_check$composite_event %in% c(0, 1))) {
  stop("composite_event must be coded as 0 or 1.")
}

if (any(survival_check$composite_time <= 0, na.rm = TRUE)) {
  stop("composite_time must be greater than 0.")
}

message(
  "Samples: ",
  nrow(survival_check),
  "; events: ",
  sum(survival_check$composite_event == 1, na.rm = TRUE)
)

# ROC analysis----

composite_roc <- calculate_ligand_roc(
  data = ligand_clinical_coupling,
  outcome_col = "composite_event",
  min_positive = roc_min_positive,
  min_negative = roc_min_negative,
  ci = roc_ci
)

write.csv(
  composite_roc,
  file.path(
    association_dir,
    "ROC_composite_event.csv"
  ),
  row.names = FALSE
)

# Plot top ROC features----

roc_plot_data <- composite_roc %>%
  filter(
    !is.na(AUC)
  ) %>%
  arrange(
    desc(AUC)
  ) %>%
  slice_head(
    n = 10
  ) %>%
  mutate(
    Ligand = factor(
      Ligand,
      levels = rev(Ligand)
    )
  )

if (nrow(roc_plot_data) == 0) stop("No valid AUC results for the ranked plot.")
auc_limits <- range(c(0.45, 0.9, roc_plot_data$AUC))
if (any(auc_limits != c(0.45, 0.9))) warning("Expanded AUC axis to retain all selected features.")
write.csv(roc_plot_data, file.path(figure_dir, "composite_event_AUC_top10_sourcedata.csv"), row.names = FALSE)

p_auc <- ggplot(
  roc_plot_data,
  aes(
    x = AUC,
    y = Ligand
  )
) +
  geom_vline(
    xintercept = 0.5,
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey70"
  ) +
  geom_vline(
    xintercept = 0.8,
    linetype = "dashed",
    linewidth = 0.6,
    color = "grey55"
  ) +
  geom_segment(
    aes(
      x = 0.5,
      xend = AUC,
      yend = Ligand
    ),
    linewidth = 0.8,
    color = "grey75"
  ) +
  geom_point(
    size = 3.5,
    color = "#B74F46"
  ) +
  scale_x_continuous(
    limits = auc_limits,
    breaks = if (all(auc_limits == c(0.45, 0.9))) seq(0.5, 0.9, 0.1) else seq(0, 1, 0.1)
  ) +
  labs(
    x = "AUC",
    y = NULL,
    title = "Top spatial coupling features for composite event"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 11
    ),
    axis.title.x = element_text(
      size = 12
    )
  )

ggsave(
  file.path(
    figure_dir,
    "composite_event_AUC_top10.pdf"
  ),
  p_auc,
  width = 4,
  height = 5
)

# Cox analysis----

cox_composite <- calculate_ligand_cox(
  data = ligand_clinical_coupling,
  event_col = "composite_event",
  time_col = "composite_time",
  min_events = cox_min_events,
  minprop = cox_minprop,
  scale_r = cox_scale_r
)

write.csv(
  cox_composite,
  file.path(
    association_dir,
    "Cox_composite.csv"
  ),
  row.names = FALSE
)

# Build survival summary----

survival_summary <- composite_roc %>%
  rename_with(
    ~ paste0("ROC_", .x),
    -Ligand
  ) %>%
  full_join(
    cox_composite %>%
      rename_with(
        ~ paste0("Cox_", .x),
        -Ligand
      ),
    by = "Ligand"
  )

write.csv(
  survival_summary,
  file.path(
    table_dir,
    "ligand_survival_summary.csv"
  ),
  row.names = FALSE
)

saveRDS(
  survival_summary,
  file.path(
    intermediate_dir,
    "ligand_survival_summary.rds"
  )
)

# Save session info----

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    log_dir,
    "05_ligand_survival_screen_sessionInfo.txt"
  )
)
