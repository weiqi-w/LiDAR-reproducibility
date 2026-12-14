source("00_Functions.R")
# Compare samples using effective spatial ranges and fitted ligand parameters.

library(dplyr)
library(ggplot2)
library(ggforce)

## Read intermediate data----
scope_data <- readRDS(
  file.path(
    scope_dir,
    "ligand_scope.rds"
  )
)

param_df <- readRDS(
  file.path(
    scope_dir,
    "ligand_parameters.rds"
  )
)

scope_wide <- scope_data$wide_table

## Prepare labeled scope matrix----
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

# Scope-based hierarchical clustering----

scope_mat <- t(as.matrix(scope_wide_label[, -1]))
colnames(scope_mat) <- scope_wide_label$Ligand

if (any(!is.finite(scope_mat))) stop("Incomplete scope matrix: inspect missing cutoff crossings before clustering; no imputation is applied.")
dist_matrix <- dist(scope_mat)
if (any(!is.finite(dist_matrix))) stop("Non-finite sample distances: check the scope matrix.")

hc <- hclust(
  dist_matrix,
  method = "ward.D2"
)

hcdata <- dendro_data_k(
  hc,
  k = 2
)

hcdata$labels <- hcdata$labels %>%
  left_join(
    sample_info %>%
      dplyr::select(Label, Group),
    by = c("label" = "Label")
  )

write.csv(hcdata$segments,file.path(source_data_dir,"kidney_scope_hclust_segments.csv"),row.names=FALSE)

## Save source data----
write.csv(
  as.matrix(scope_mat),
  file.path(
    source_data_dir,
    "kidney_scope_hclust_matrix.csv"
  )
)

write.csv(
  hcdata$labels,
  file.path(
    source_data_dir,
    "kidney_scope_hclust_labels.csv"
  ),
  row.names = FALSE
)

# Scope-based PCA----

# Reuse the same sample-by-ligand matrix with named ligand columns.
scope_mat_var <- prepare_pca_matrix(scope_mat, "Scope matrix")

pca_res <- prcomp(
  scope_mat_var,
  center = TRUE,
  scale. = TRUE
)

pca_df <- data.frame(
  pca_res$x,
  Sample = rownames(scope_mat)
) %>%
  left_join(
    sample_info %>%
      dplyr::select(
        ID,
        Label,
        Group
      ),
    by = c("Sample" = "Label")
  )

pca_df$Group <- factor(
  pca_df$Group,
  levels = group_levels
)

## Save source data----
write.csv(
  pca_df,
  file.path(
    source_data_dir,
    "kidney_scope_PCA.csv"
  ),
  row.names = FALSE
)

write.csv(
  as.data.frame(
    pca_res$rotation
  ),
  file.path(
    table_dir,
    "kidney_scope_PCA_loadings.csv"
  )
)

# Parameter-based exploratory analysis----

param_mat <- param_df %>%
  dplyr::select(-Sample) %>%
  as.matrix()

rownames(param_mat) <- param_df$Sample

param_mat_var <- prepare_pca_matrix(param_mat, "Parameter matrix")

## Correlation----
cor_matrix <- cor(
  t(param_mat_var),
  method = "pearson",
  use = "pairwise.complete.obs"
)

saveRDS(
  cor_matrix,
  file.path(
    association_dir,
    "parameter_sample_correlation.rds"
  )
)

## Euclidean clustering----
dist_euclidean <- dist(
  scale(param_mat_var),
  method = "euclidean"
)

hc_param <- hclust(
  dist_euclidean,
  method = "ward.D2"
)

saveRDS(
  hc_param,
  file.path(
    association_dir,
    "parameter_hclust.rds"
  )
)

## Parameter PCA----
pca_param <- prcomp(
  param_mat_var,
  center = TRUE,
  scale. = TRUE
)

pca_param_df <- data.frame(
  pca_param$x,
  Sample = rownames(param_mat_var)
) %>%
  left_join(
    sample_info %>%
      dplyr::select(ID, Label),
    by = c("Sample" = "ID")
  )

write.csv(
  pca_param_df,
  file.path(
    table_dir,
    "ligand_parameter_PCA.csv"
  ),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "04_SampleSimilarity_sessionInfo.txt"))
