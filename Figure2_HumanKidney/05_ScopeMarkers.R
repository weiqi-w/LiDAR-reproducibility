source("00_Functions.R")
# Compare effective spatial ranges using one-versus-rest Wilcoxon tests.

library(dplyr)
library(tidyr)

## Read scope data----
scope_data <- readRDS(
  file.path(
    scope_dir,
    "ligand_scope.rds"
  )
)

scope_wide <- scope_data$wide_table

## Add sample labels----
scope_wide_label <- scope_wide

colnames(scope_wide_label) <- c(
  "Ligand",
  sample_info$Label[
    match(
      colnames(scope_wide)[-1],
      sample_info$ID
    )
  ]
)

scope_long <- scope_wide_label %>%
  pivot_longer(
    -Ligand,
    names_to = "Label",
    values_to = "Diffusion"
  ) %>%
  left_join(
    sample_info,
    by = "Label"
  )

# Differential scope analysis----

markers <- find_markers_one_vs_all(
  scope_long,
  ligand_col = "Ligand",
  group_col = "Group",
  value_col = "Diffusion",
  min_samples = 2,
  test_method = "wilcox"
)

## Select tumor injury markers----
up_markers <- markers %>%
  filter(
    group == "Tumor Injury Kidney",
    direction == "up"
  ) %>%
  arrange(
    p_adj,
    desc(mean_diff)
  ) %>%
  top_n(
    10,
    wt = -p_adj
  )

down_markers <- markers %>%
  filter(
    group == "Tumor Injury Kidney",
    direction == "down"
  ) %>%
  arrange(
    p_adj,
    desc(mean_diff)
  ) %>%
  top_n(
    10,
    wt = -p_adj
  )

## Save differential results----
saveRDS(
  markers,
  file.path(
    association_dir,
    "scope_markers.rds"
  )
)

write.csv(
  markers,
  file.path(
    table_dir,
    "ligand_scope_markers.csv"
  ),
  row.names = FALSE
)

write.csv(
  up_markers,
  file.path(
    table_dir,
    "tumor_injury_scope_up_top10.csv"
  ),
  row.names = FALSE
)

write.csv(
  down_markers,
  file.path(
    table_dir,
    "tumor_injury_scope_down_top10.csv"
  ),
  row.names = FALSE
)

write.csv(
  scope_long,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_all_samples.csv"
  ),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "05_ScopeMarkers_sessionInfo.txt"))
