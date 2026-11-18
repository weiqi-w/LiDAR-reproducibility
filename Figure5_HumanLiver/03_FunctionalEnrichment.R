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

  ## Save GO tables----
  if (!is.null(ego_t)) {
    write.csv(
      as.data.frame(ego_t),
      file.path(
        sample_table_dir,
        "GO_tumor.csv"
      ),
      row.names = FALSE
    )
  }

  if (!is.null(ego_n)) {
    write.csv(
      as.data.frame(ego_n),
      file.path(
        sample_table_dir,
        "GO_normal.csv"
      ),
      row.names = FALSE
    )
  }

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

  if (is.null(plotdata_t) || is.null(plotdata_n)) {
    warning("One or both sides have no GO terms to plot for ", sample_id)
  }
  if (!is.null(plotdata_t) || !is.null(plotdata_n)) {

    combined_data <- bind_rows(plotdata_t, plotdata_n) %>%
      select(Count, p.adjust)

    count_limits <- range(
      combined_data$Count,
      na.rm = TRUE
    )

    neglog_padj_limits <- range(
      -log2(combined_data$p.adjust),
      na.rm = TRUE
    )

    if (!is.null(plotdata_t)) {
      write.csv(plotdata_t, file.path(sample_table_dir, "GO_tumor_plot_source.csv"), row.names = FALSE)
    }
    if (!is.null(plotdata_n)) {
      write.csv(plotdata_n, file.path(sample_table_dir, "GO_normal_plot_source.csv"), row.names = FALSE)
    }

    ## Prepare plot theme----
    mytheme <- theme(
      axis.text.x = element_text(
        hjust = 0.5,
        size = 20
      ),
      axis.ticks.y = element_blank(),
      axis.text.y = element_text(size = 20),
      axis.title.x = element_text(size = 20),
      axis.title.y = element_text(size = 20),
      axis.line = element_line(linewidth = 1),
      plot.margin = grid::unit(
        c(1, 1, 1, 1),
        "cm"
      ),
      plot.title = element_text(
        hjust = 0.5,
        size = 22
      ),
      legend.title = element_text(size = 22),
      legend.text = element_text(size = 20),
      legend.position = "right",
      legend.background = element_rect(
        fill = "transparent"
      ),
      axis.line.y = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank()
    )

    ## Plot tumor GO----
    if (!is.null(plotdata_t)) {
      pt <- ggplot(
        plotdata_t,
        aes(
          x = Description,
          y = GeneRatio
        )
      ) +
        coord_flip() +
        geom_col(
          aes(
            fill = -log2(p.adjust)
          ),
          width = 0.05
        ) +
        geom_point(
          aes(
            size = Count,
            color = -log2(p.adjust)
          )
        ) +
        scale_size_continuous(
          range = c(4, 10),
          limits = count_limits
        ) +
        scale_color_gradient(
          low = "#E0E0E0",
          high = tumor_color,
          limits = neglog_padj_limits
        ) +
        scale_fill_gradient(
          low = "#E0E0E0",
          high = tumor_color,
          limits = neglog_padj_limits
        ) +
        scale_y_continuous(
          expand = expansion(
            add = c(0.1, 0.1)
          ),
          limits = c(-0.8, 0.8),
          breaks = seq(
            -0.8,
            0.8,
            0.2
          ),
          labels = c(
            0.8, 0.6, 0.4, 0.2,
            0,
            0.2, 0.4, 0.6, 0.8
          )
        ) +
        labs(
          x = NULL,
          y = "GeneRatio",
          title = "GO Enrichment",
          fill = "-log2(p.adjust)",
          color = "-log2(p.adjust)"
        )

      pt_nolegend <- pt +
        theme_bw() +
        mytheme +
        geom_text(
          aes(
            y = -0.05,
            label = Description
          ),
          hjust = 1,
          color = "black",
          size = 6
        ) +
        scale_x_discrete(labels = NULL) +
        theme(legend.position = "none")

      ggsave(
        file.path(
          sample_figure_dir,
          "GO_tumor_nolegend.pdf"
        ),
        pt_nolegend,
        width = 14,
        height = 5
      )

      plot_legend <- get_legend(
        pt +
          theme_bw() +
          mytheme
      )

      ggsave(
        file.path(
          sample_figure_dir,
          "GO_tumor_legend.pdf"
        ),
        plot_legend,
        width = 3,
        height = 5
      )

    }

    ## Plot normal GO----
    if (!is.null(plotdata_n)) {
      pn <- ggplot(
        plotdata_n,
        aes(
          x = Description,
          y = GeneRatio
        )
      ) +
        coord_flip() +
        geom_col(
          aes(
            fill = -log2(p.adjust)
          ),
          width = 0.05
        ) +
        geom_point(
          aes(
            size = Count,
            color = -log2(p.adjust)
          )
        ) +
        scale_size_continuous(
          range = c(4, 10),
          limits = count_limits
        ) +
        scale_color_gradient(
          low = "#E0E0E0",
          high = normal_color,
          limits = neglog_padj_limits
        ) +
        scale_fill_gradient(
          low = "#E0E0E0",
          high = normal_color,
          limits = neglog_padj_limits
        ) +
        scale_y_continuous(
          expand = expansion(
            add = c(0.1, 0.1)
          ),
          limits = c(-0.8, 0.8),
          breaks = seq(
            -0.8,
            0.8,
            0.2
          ),
          labels = c(
            0.8, 0.6, 0.4, 0.2,
            0,
            0.2, 0.4, 0.6, 0.8
          )
        ) +
        labs(
          x = NULL,
          y = "GeneRatio",
          title = "GO Enrichment",
          fill = "-log2(p.adjust)",
          color = "-log2(p.adjust)"
        )

      pn_nolegend <- pn +
        theme_bw() +
        mytheme +
        geom_text(
          aes(
            y = 0.05,
            label = Description
          ),
          hjust = 0,
          color = "black",
          size = 6
        ) +
        scale_x_discrete(labels = NULL) +
        theme(legend.position = "none")

      ggsave(
        file.path(
          sample_figure_dir,
          "GO_normal_nolegend.pdf"
        ),
        pn_nolegend,
        width = 14,
        height = 5
      )
      # If the tumor plot is absent, export a legend for the available normal plot.
      if (is.null(plotdata_t)) {
        normal_legend <- get_legend(pn + theme_bw() + mytheme)
        ggsave(file.path(sample_figure_dir, "GO_normal_legend.pdf"),
               normal_legend, width = 3, height = 5)
      }
    }
  }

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
