source("00_Functions.R")
# Plot a row-scaled heatmap of effective spatial ranges for ranked injury-associated ligands.

library(ComplexHeatmap)
library(circlize)
library(dplyr)

## Read scope data----
scope_data <- readRDS(
  file.path(
    scope_dir,
    "ligand_scope.rds"
  )
)

scope_wide <- scope_data$wide_table

markers <- readRDS(
  file.path(
    association_dir,
    "scope_markers.rds"
  )
)

## Select ligands----
heatmap_ligands <- markers %>%
  filter(
    group == "Tumor Injury Kidney",
    direction %in% c("up", "down")
  ) %>%
  group_by(direction) %>%
  arrange(
    p_adj,
    desc(mean_diff),
    .by_group = TRUE
  ) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  pull(Ligand) %>%
  unique()

## Build heatmap matrix----
scope_heatmap_df <- scope_wide %>%
  filter(
    Ligand %in% heatmap_ligands
  )

if (nrow(scope_heatmap_df) == 0L) stop("No ranked ligands available for the heatmap.")

scope_heatmap_mat <- scope_heatmap_df %>%
  tibble::column_to_rownames(
    "Ligand"
  ) %>%
  as.matrix()

## Keep sample order----
sample_order <- sample_info$ID

scope_heatmap_mat <- scope_heatmap_mat[
  ,
  sample_order,
  drop = FALSE
]

## Rename samples----
colnames(scope_heatmap_mat) <- sample_info$Label[
  match(
    colnames(scope_heatmap_mat),
    sample_info$ID
  )
]

## Scale each ligand----
scope_heatmap_scaled <- t(
  scale(
    t(scope_heatmap_mat)
  )
)

scope_heatmap_scaled[!is.finite(scope_heatmap_scaled)] <- NA_real_
## Prepare column annotation----
annotation_df <- sample_info %>%
  filter(
    ID %in% sample_order
  ) %>%
  arrange(
    match(ID, sample_order)
  )

## Save source data----
heatmap_source <- as.data.frame(
  scope_heatmap_mat
) %>%
  tibble::rownames_to_column(
    "Ligand"
  )

write.csv(
  heatmap_source,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_heatmap_raw.csv"
  ),
  row.names = FALSE
)

heatmap_scaled_source <- as.data.frame(
  scope_heatmap_scaled
) %>%
  tibble::rownames_to_column(
    "Ligand"
  )

write.csv(
  heatmap_scaled_source,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_heatmap_scaled.csv"
  ),
  row.names = FALSE
)

write.csv(
  annotation_df,
  file.path(
    source_data_dir,
    "kidney_ligand_scope_heatmap_annotation.csv"
  ),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "07_ScopeHeatmap_sessionInfo.txt"))
