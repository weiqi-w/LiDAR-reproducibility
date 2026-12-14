source("00_Functions.R", local=TRUE)
# Perform side-specific GO enrichment and tumor-side GSEA from ligand–distance correlations.

library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
library(cowplot)

# Process samples----
for (sample_id in samples) {

  message("Processing ", sample_id)

  ## Prepare paths----
  sample_intermediate_dir <- file.path(
    intermediate_dir,
    sample_id
  )

  sample_figure_dir <- file.path(
    figure_dir,
    sample_id
  )

  sample_table_dir <- file.path(
    table_dir,
    sample_id
  )

  ensure_dir(sample_figure_dir)
  ensure_dir(sample_table_dir)

  ## Load association data----
  cor_result <- readRDS(
    file.path(
      sample_intermediate_dir,
      "ligand_distance_association.rds"
    )
  )

  ## Select edge-associated ligands----
  ligand_cor_t <- cor_result %>%
    filter(
      region == "t",
      diffusion_sig,
      rho < cor_cutoff
    ) %>%
    pull(Ligand)

  ligand_cor_n <- cor_result %>%
    filter(
      region == "n",
      diffusion_sig,
      rho < cor_cutoff
    ) %>%
    pull(Ligand)

  ## Run GO enrichment----
  ego_t <- run_go_enrichment(
    ligand_cor_t
  )

  ego_n <- run_go_enrichment(
    ligand_cor_n
  )

  go_result <- list(
    tumor = ego_t,
    normal = ego_n
  )

  saveRDS(
    go_result,
    file.path(
      sample_intermediate_dir,
      "go_enrichment.rds"
    )
  )

  ## Refresh tables even when a region has no enriched terms.
  write_go <- function(x, filename) {
    z <- if (is.null(x)) data.frame(Description = character()) else as.data.frame(x)
    write.csv(z, file.path(sample_table_dir, filename), row.names = FALSE)
  }
  write_go(ego_t, "GO_tumor.csv")
  write_go(ego_n, "GO_normal.csv")

  ## Prepare GO plot data----
  plotdata_t <- prepare_go_plot_data(
    ego_t,
    n = n_go_terms,
    reverse = FALSE
  )

  plotdata_n <- prepare_go_plot_data(
    ego_n,
    n = n_go_terms,
    reverse = TRUE
  )

  write_go(plotdata_t, "GO_tumor_plot_source.csv")
  write_go(plotdata_n, "GO_normal_plot_source.csv")

  # GSEA----
  if (run_gsea[[sample_id]]) {

    cor_t <- cor_result %>%
      filter(
        region == "t",
        !is.na(rho)
      ) %>%
      transmute(
        gene = Ligand,
        cor = -rho
      ) %>%
      arrange(desc(cor))

    # Reverse the sign so edge-associated ligands rank positively
    gene_map <- map_gene_symbols(cor_t$gene)

    gsea_data <- gene_map %>%
      left_join(
        cor_t,
        by = c(
          "SYMBOL" = "gene"
        )
      ) %>%
      filter(!is.na(cor)) %>%
      group_by(ENTREZID) %>%
      slice_max(
        order_by = abs(cor),
        n = 1,
        with_ties = FALSE
      ) %>%
      ungroup() %>%
      arrange(desc(cor))

    gene_list <- gsea_data$cor
    names(gene_list) <- gsea_data$ENTREZID
    write.csv(gsea_data, file.path(sample_table_dir, "GSEA_ranked_ligands.csv"), row.names = FALSE)

    if (length(gene_list) < 2L) {
      warning("Too few mapped ligands for GSEA in ", sample_id)
    } else {
      set.seed(random_seed)
      gsego <- gseGO(
        geneList = gene_list,
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",
        pvalueCutoff = 0.2
      )

      saveRDS(
        gsego,
        file.path(
          sample_intermediate_dir,
          "gsea_go.rds"
        )
      )

      write.csv(
        as.data.frame(gsego),
        file.path(
          sample_table_dir,
          "GSEA_GO.csv"
        ),
        row.names = FALSE
      )
    }
  }

  capture.output(
    sessionInfo(),
    file = file.path(
      log_dir,
      paste0(
        "04_functional_enrichment_",
        sample_id,
        ".txt"
      )
    )
  )
}
