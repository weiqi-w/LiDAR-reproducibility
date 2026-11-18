# Screen ligand survival association----

library(dplyr)
library(tidyr)
library(ggplot2)
library(pROC)
library(survival)
library(survminer)

## Load data----

r_patient_max <- readRDS(file.path(patient_dir, "ligand_patient_max_coupling.rds"))

## ROC analysis----

death_roc <- calculate_ligand_roc(
  data = r_patient_max, outcome_col = "death",
  min_positive = roc_min_positive, min_negative = roc_min_negative, ci = roc_ci
)

death_5y_roc <- calculate_ligand_roc(
  data = r_patient_max, outcome_col = "death_5y",
  min_positive = roc_min_positive, min_negative = roc_min_negative, ci = roc_ci
)

recurrence_roc <- calculate_ligand_roc(
  data = r_patient_max, outcome_col = "recurrence",
  min_positive = roc_min_positive, min_negative = roc_min_negative, ci = roc_ci
)

write.csv(death_roc, file.path(association_dir, "ROC_death.csv"), row.names = FALSE)
write.csv(death_5y_roc, file.path(association_dir, "ROC_death5y.csv"), row.names = FALSE)
write.csv(recurrence_roc, file.path(association_dir, "ROC_recurrence.csv"), row.names = FALSE)

## Build ROC summary----

roc_summary <- death_roc %>%
  rename_with(~ paste0("death_", .x), -Ligand) %>%
  full_join(death_5y_roc %>% rename_with(~ paste0("death5y_", .x), -Ligand), by = "Ligand") %>%
  full_join(recurrence_roc %>% rename_with(~ paste0("recurrence_", .x), -Ligand), by = "Ligand")

write.csv(roc_summary, file.path(table_dir, "ligand_ROC_summary.csv"), row.names = FALSE)

## Plot top mortality features----

roc_plot_data <- death_5y_roc %>%
  dplyr::select(Ligand, death_5y = AUC) %>%
  left_join(death_roc %>% dplyr::select(Ligand, death = AUC), by = "Ligand") %>%
  arrange(desc(death_5y)) %>%
  slice_head(n = 10) %>%
  mutate(Ligand = factor(Ligand, levels = rev(Ligand)))

write.csv(roc_plot_data, file.path(figure_dir, "mortality_AUC_top10_sourcedata.csv"))

p_dumbbell <- ggplot(roc_plot_data, aes(y = Ligand)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.5, color = "grey70") +
  geom_vline(xintercept = 0.8, linetype = "dashed", linewidth = 0.6, color = "grey55") +
  geom_segment(aes(x = death, xend = death_5y, yend = Ligand), linewidth = 0.8, color = "grey75") +
  geom_point(aes(x = death, color = "Death"), size = 3.2) +
  geom_point(aes(x = death_5y, color = "5-year death"), size = 4) +
  scale_color_manual(values = c("Death" = "#E6AAA3", "5-year death" = "#B74F46"), breaks = c("5-year death", "Death"), name = NULL) +
  scale_x_continuous(limits = c(0.45, 0.9), breaks = seq(0.5, 0.9, 0.1)) +
  labs(x = "AUC", y = NULL, title = "Top spatial coupling features for mortality") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(size = 12, face = "bold"), axis.text.y = element_text(size = 11), axis.title.x = element_text(size = 12), legend.position = "top")

ggsave(file.path(figure_dir, "mortality_AUC_top10.pdf"), p_dumbbell, width = 4, height = 5)

## Cox analysis----

cox_os <- calculate_ligand_cox(
  data = r_patient_max, event_col = "death", time_col = "OS_time",
  min_events = cox_min_events, minprop = cox_minprop, scale_r = cox_scale_r
)

cox_os_5y <- calculate_ligand_cox(
  data = r_patient_max, event_col = "death_5y", time_col = "OS_time_5y",
  min_events = cox_min_events, minprop = cox_minprop, scale_r = cox_scale_r
)

cox_rfs <- NULL
if ("RFS_time" %in% names(r_patient_max)) {
  cox_rfs <- calculate_ligand_cox(
    data = r_patient_max, event_col = "recurrence", time_col = "RFS_time",
    min_events = cox_min_events, minprop = cox_minprop, scale_r = cox_scale_r
  )
} else warning("RFS_time is absent from clinical metadata. RFS Cox analysis skipped; recurrence ROC retained.")

write.csv(cox_os, file.path(association_dir, "Cox_OS.csv"), row.names = FALSE)
write.csv(cox_os_5y, file.path(association_dir, "Cox_OS5y.csv"), row.names = FALSE)
if (!is.null(cox_rfs)) write.csv(cox_rfs, file.path(association_dir, "Cox_RFS.csv"), row.names = FALSE)

## Build Cox summary----

cox_summary <- cox_os %>%
  rename_with(~ paste0("death_", .x), -Ligand) %>%
  full_join(cox_os_5y %>% rename_with(~ paste0("death5y_", .x), -Ligand), by = "Ligand")
if (!is.null(cox_rfs)) cox_summary <- cox_summary %>%
  full_join(cox_rfs %>% rename_with(~ paste0("recurrence_", .x), -Ligand), by = "Ligand")

write.csv(cox_summary, file.path(table_dir, "ligand_Cox_summary.csv"), row.names = FALSE)

## Save session info----

writeLines(capture.output(sessionInfo()), file.path(log_dir, "04_ligand_survival_screen_sessionInfo.txt"))
