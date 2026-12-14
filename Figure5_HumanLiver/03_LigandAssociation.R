source("00_Functions.R", local=TRUE)
# Calculate regional Spearman correlations and plot global ligand–distance associations.

library(dplyr)
library(purrr)
library(ggplot2)
library(ggrepel)

# Prepare directories----
ensure_dir(table_dir)

# Calculate side-specific ligand–distance associations ----
for (sample_id in samples) {

  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(
    intermediate_dir,
    sample_id
  )

  sample_table_dir <- file.path(
    table_dir,
    sample_id
  )

  ensure_dir(sample_table_dir)

  ## Load data----
  distance_table <- readRDS(
    file.path(
      sample_intermediate_dir,
      "edge_distance.rds"
    )
  )

  score_mat <- readRDS(
    file.path(
      sample_intermediate_dir,
      "aggregated_score.rds"
    )
  )

  ligand_diffusion <- readRDS(
    file.path(
      sample_intermediate_dir,
      "ligand_diffusion.rds"
    )
  )

  ## Align distance data----
  distance_table <- distance_table[
    match(
      rownames(score_mat),
      distance_table$cell
    ),
  ]

  if (
    any(is.na(distance_table$cell)) ||
    !identical(
      distance_table$cell,
      rownames(score_mat)
    )
  ) {
    stop(
      "Failed to align distance and LiDAR scores for ",
      sample_id
    )
  }

  ## Calculate Spearman correlation----
  calculate_group_cor <- function(group_name) {

    idx <- which(
      distance_table$tcn == group_name &
        !is.na(
          distance_table$avg_crossgroup_dist10
        )
    )

    rho <- apply(
      score_mat[idx, , drop = FALSE],
      2,
      function(x) {
        safe_spearman(x, distance_table$avg_crossgroup_dist10[idx])
      }
    )

    data.frame(
      Ligand = names(rho),
      region = group_name,
      rho = as.numeric(rho)
    )
  }

  cor_result <- bind_rows(
    calculate_group_cor("t"),
    calculate_group_cor("n")
  )

  ## Add diffusion statistics----
  cor_result <- cor_result %>%
    left_join(
      ligand_diffusion %>%
        dplyr::select(
          Ligand,
          diffusion_r = r,
          diffusion_p = p.value,
          diffusion_sig
        ),
      by = "Ligand"
    )

  ## Save results----
  saveRDS(
    cor_result,
    file.path(
      sample_intermediate_dir,
      "ligand_distance_association.rds"
    )
  )

  write.csv(
    cor_result,
    file.path(
      sample_table_dir,
      "ligand_distance_association.csv"
    ),
    row.names = FALSE
  )

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "03_ligand_distance_association_",
        sample_id,
        ".txt"
      )
    )
  )
}


combined <- bind_rows(lapply(samples,function(id) {
  z <- readRDS(file.path(intermediate_dir,id,"ligand_distance_association.rds"))
  z$sample <- id
  z
})) %>% filter(is.finite(rho)) %>% group_by(sample,region) %>%
  arrange(rho,Ligand,.by_group=TRUE) %>% mutate(rank=row_number()) %>% ungroup()
ensure_dir(file.path(table_dir,"supplementary"))
write.csv(combined,file.path(table_dir,"supplementary","Supp_global_ligand_distance_association.csv"),row.names=FALSE)
