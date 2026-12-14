major_colors <- c(
  "PVL" = "#605A7A",
  "Endothelial" = "#64718A",
  "CAFs" = "#678798",
  "Normal Epithelial" = "#699BA0",
  "Myeloid" = "#70AAA0",
  "Cancer Epithelial" = "#82B69B",
  "Plasmablasts" = "#9FC18F",
  "B-cells" = "#C1CB83",
  "T-cells" = "#DDD486"
)

## Minor-to-major mapping----

minor_to_major <- c(
  "B cells Memory" = "B-cells",
  "B cells Naive" = "B-cells",
  "CAFs MSC iCAF-like" = "CAFs",
  "CAFs myCAF-like" = "CAFs",
  "Cancer Basal SC" = "Cancer Epithelial",
  "Cancer Cycling" = "Cancer Epithelial",
  "Cancer Her2 SC" = "Cancer Epithelial",
  "Cancer LumA SC" = "Cancer Epithelial",
  "Cancer LumB SC" = "Cancer Epithelial",
  "Cycling PVL" = "PVL",
  "Cycling T-cells" = "T-cells",
  "Cycling_Myeloid" = "Myeloid",
  "DCs" = "Myeloid",
  "Endothelial ACKR1" = "Endothelial",
  "Endothelial CXCL12" = "Endothelial",
  "Endothelial Lymphatic LYVE1" = "Endothelial",
  "Endothelial RGS5" = "Endothelial",
  "Luminal Progenitors" = "Normal Epithelial",
  "Macrophage" = "Myeloid",
  "Mature Luminal" = "Normal Epithelial",
  "Monocyte" = "Myeloid",
  "Myoepithelial" = "Normal Epithelial",
  "NK cells" = "T-cells",
  "NKT cells" = "T-cells",
  "Plasmablasts" = "Plasmablasts",
  "PVL Differentiated" = "PVL",
  "PVL Immature" = "PVL",
  "T cells CD4+" = "T-cells",
  "T cells CD8+" = "T-cells"
)


plot_r_scatter <- function(
    df,
    ct,
    point_fill = "#DCE6EF",
    point_color = "#4F6D7A"
){

  plot_df <- df %>%
    dplyr::filter(
      cell_type == ct,
      is.finite(r),
      is.finite(log2_enrichment)
    )

  cor_test <- suppressWarnings(
    stats::cor.test(
      plot_df$r,
      plot_df$log2_enrichment,
      method = "spearman",
      exact = FALSE
    )
  )

  rho <- unname(
    cor_test$estimate
  )

  p_value <- cor_test$p.value

  cor_label <- paste0(
    "rho = ",
    sprintf("%.2f", rho),
    "\nP = ",
    format.pval(
      p_value,
      digits = 2,
      eps = 0.001
    )
  )

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = r,
      y = log2_enrichment
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey65"
    ) +
    ggplot2::geom_point(
      size = 3.2,
      alpha = 0.9,
      shape = 21,
      fill = point_fill,
      color = point_color,
      stroke = 1
    ) +
    ggplot2::geom_smooth(
      method = "lm",
      se = FALSE,
      linewidth = 0.9,
      color = point_color
    ) +
    ggplot2::annotate(
      "text",
      x = Inf,
      y = Inf,
      label = cor_label,
      hjust = 1.1,
      vjust = 1.2,
      size = 4
    ) +
    ggplot2::labs(
      x = "EFNB2 spatial coupling",
      y = expression(
        log[2] * " fold enrichment"
      ),
      title = ct
    ) +
    ggplot2::theme_classic(
      base_size = 13
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = 14
      )
    )
}

# Plot pair bubble----

plot_pair_bubble <- function(
    overall_rank,
    title = NULL,
    cell_order = NULL
){

  ## Order cell types----

  if(is.null(cell_order)){

    cell_order <- overall_rank %>%
      dplyr::group_by(
        sender_type
      ) %>%
      dplyr::summarise(
        overall_percentile = mean(
          median_percentile,
          na.rm = TRUE
        ),
        .groups = "drop"
      ) %>%
      dplyr::arrange(
        overall_percentile
      ) %>%
      dplyr::pull(
        sender_type
      )
  }


  ## Apply shared axis order----

  plot_df <- overall_rank %>%
    dplyr::mutate(
      sender_type = factor(
        sender_type,
        levels = cell_order
      ),
      receiver_type = factor(
        receiver_type,
        levels = cell_order
      )
    )


  ## Draw bubble plot----

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = receiver_type,
      y = sender_type
    )
  ) +
    ggplot2::geom_point(
      ggplot2::aes(
        size = top10pct_prop,
        color = median_percentile
      )
    ) +
    ggplot2::scale_size(
      range = c(2, 7),
      limits = c(0, 1),
      name = "Top 10% proportion", labels = fixed_2
    ) +
    ggplot2::scale_color_gradientn(
      colours = c(
        "#D9EAF7",
        "#F7F7F7",
        "#EF8A62",
        "#B2182B"
      ),
      values = scales::rescale(
        c(
          0,
          0.5,
          0.8,
          1
        )
      ),
      limits = c(0, 1),
      name = "Median percentile", labels = fixed_2
    ) +
    ggplot2::labs(
      x = "Receiver",
      y = "Sender",
      title = title
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      )
    )
}


plot_spatial_score <- function(df, variable, title){

  ggplot(df, aes(x = x, y = y, color = .data[[variable]])) +
    ggrastr::geom_point_rast(
      size = 1.2,
      raster.dpi = 600
    ) +
    scale_color_viridis_c(
      option = "magma",
      na.value = "grey90"
    ) +
    coord_fixed() +
    scale_y_reverse() +
    labs(
      title = title,
      x = NULL,
      y = NULL,
      color = NULL
    ) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 11,
        face = "bold"
      ),
      legend.position = "right"
    )
}

