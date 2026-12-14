source("../00_Common.R",local=TRUE)
source("../00_PlotFunctions.R",local=TRUE)
paths <- cohort_paths("STdataset1_GSE210616")
figure_dir <- paths$plot
read_fig <- function(nm) read_csv(file.path(paths$plotdata,"figures",nm))
read_tab <- function(nm) read_csv(file.path(paths$plotdata,"tables",nm))
library(patchwork)
source("00_PlotHelpers.R",local=TRUE)
target_ligand <- "EFNB2"
roc_plot_data <- read_fig("mortality_AUC_top10_sourcedata.csv")
roc_plot_data$Ligand <- factor(roc_plot_data$Ligand,levels=rev(as.character(roc_plot_data$Ligand)))
p_dumbbell <- ggplot(roc_plot_data, aes(y = Ligand)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.5, color = "grey70") +
  geom_vline(xintercept = 0.8, linetype = "dashed", linewidth = 0.6, color = "grey55") +
  geom_segment(aes(x = death, xend = death_5y, yend = Ligand), linewidth = 0.8, color = "grey75") +
  geom_point(aes(x = death, color = "Death"), size = 3.2) +
  geom_point(aes(x = death_5y, color = "5-year death"), size = 4) +
  scale_color_manual(values = c("Death" = "#E6AAA3", "5-year death" = "#B74F46"), breaks = c("5-year death", "Death"), name = NULL) +
  scale_x_continuous(limits = c(0.45, 0.9), breaks = seq(0.5, 0.9, 0.1), labels = fixed_2) +
  labs(x = "AUC", y = NULL, title = "Top spatial coupling features for mortality") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(size = 12, face = "bold"), axis.text.y = element_text(size = 11), axis.title.x = element_text(size = 12), legend.position = "top")

ggsave(file.path(figure_dir, "mortality_AUC_top10.pdf"), p_dumbbell, width = 4, height = 5)


p <- render_roc(read_tab("EFNB2_ROC_curve_5y_death.csv"),read_tab("EFNB2_ROC_5y_death.csv"),"EFNB2 spatial coupling predicts 5-year death")
ggsave(file.path(figure_dir,"EFNB2_spatial_coupling_ROC_5y_death.pdf"),p,width=4,height=4)
p <- render_km(read_fig("EFNB2_spatial_coupling_KM_5y_death_plot_data.csv"),"EFNB2 spatial coupling")
save_pages(file.path(figure_dir,"EFNB2_spatial_coupling_KM_5y_death.pdf"),list(p),5,5)
# Frozen group-specific expression values and survival endpoints.
e <- read_fig("EFNB2_EPHB4_pseudobulk_KM_plot_data.csv")
expr_names <- c("EFNB2","EPHB4","EFNB2_EPHB4")
expr_titles <- c("EFNB2 expression","EPHB4 expression","EFNB2−EPHB4 expression")
ps <- lapply(seq_along(expr_names),function(i)render_km(e[e$Variable==expr_names[i],,drop=FALSE],expr_titles[i],kind="expression"))
p_all <- survminer::arrange_ggsurvplots(ps,print=FALSE,ncol=3,nrow=1,risk.table.height=0.25)
save_pages(file.path(figure_dir,"EFNB2_EPHB4_pseudobulk_KM.pdf"),list(p_all),15,5)
# Read the exact selected example order exported by the component stage.
example_order <- read_fig("EFNB2_lidar_components_sample_order.csv")$Sample
spatial_pages <- list()
for(sample_name in example_order) {
  plot_df <- read_fig(paste0(sample_name,"_EFNB2_lidar_components_sourcedata.csv"))
  ## Plot ligand expression----

  p_ligand_exp <- plot_spatial_score(
    plot_df,
    "ligand_exp",
    paste0(
      target_ligand,
      " expression"
    )
  ) +
    scale_color_viridis_c(
      option = "F",
      direction = -1,
      begin = 0,
      end = 0.95
    )

  ## Plot ligand activity----

  p_ligand_act <- plot_spatial_score(
    plot_df,
    "ligand_act",
    paste0(
      target_ligand,
      " activity (Z-score)"
    )
  ) +
    scale_color_gradientn(
      colors = colorRampPalette(
        c(
          "#355C9A",
          "#8FB9D4",
          "#F3F3F3",
          "#D98C8C",
          "#A63D40"
        )
      )(100)
    )

  ## Plot sender score----

  p_sender <- plot_spatial_score(
    plot_df,
    "sender_score",
    paste0(
      target_ligand,
      " Sender score"
    )
  ) +
    scale_color_gradientn(
      colors = colorRampPalette(
        c(
          "#DCEAF4",
          "#A6CEE3",
          "#6BAED6",
          "#3182BD",
          "#08519C",
          "#08306B"
        )
      )(100)
    )

  ## Plot receiver score----

  p_receiver <- plot_spatial_score(
    plot_df,
    "receiver_score",
    paste0(
      target_ligand,
      " Receiver score"
    )
  ) +
    scale_color_viridis_c(
      option = "G",
      direction = -1,
      begin = 0.3,
      end = 1
    )

  ## Combine plots----

  plot_list <- list(
    p_ligand_exp,
    p_ligand_act,
    p_sender,
    p_receiver
  )

  p_all <- wrap_plots(
    plot_list,
    ncol = 4
  ) +
    plot_annotation(
      title = sample_name,
      theme = theme(
        plot.title = element_text(
          size = 16,
          face = "bold",
          hjust = 0.5
        )
      )
    )

  spatial_pages[[sample_name]] <- p_all
}
save_pages(file.path(figure_dir,"EFNB2_lidar_components.pdf"),spatial_pages,16,6)
# Restore cell-type ordering from frozen enrichment values (not from factor integer codes).
plot_df_major <- read_fig("EFNB2_major_hotspot_enrichment_sourcedata.csv")
plot_df_minor <- read_fig("EFNB2_minor_hotspot_enrichment_sourcedata.csv")
order_ct <- function(d) d %>% group_by(cell_type) %>% summarise(median_enrichment=median(log2_enrichment,na.rm=TRUE),.groups="drop") %>% arrange(median_enrichment) %>% pull(cell_type)
plot_df_major$cell_type <- factor(plot_df_major$cell_type,levels=order_ct(plot_df_major))
plot_df_minor$cell_type <- factor(plot_df_minor$cell_type,levels=order_ct(plot_df_minor))
p_major <- ggplot(
  plot_df_major,
  aes(
    x = cell_type,
    y = log2_enrichment,
    fill = cell_type,
    color = cell_type
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 1234),
    size = 2,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = major_colors
  ) +
  scale_color_manual(
    values = major_colors
  ) +
  labs(
    x = NULL,
    y = expression(
      log[2] *
        " fold enrichment of cell proportion"
    ),
    title =
      "Cell-type enrichment in EFNB2 CCC hotspots"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "none"
  )

p_minor <- ggplot(
  plot_df_minor,
  aes(
    x = cell_type,
    y = log2_enrichment,
    fill = major_type,
    color = major_type
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 1234),
    size = 1.8,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = major_colors
  ) +
  scale_color_manual(
    values = major_colors
  ) +
  labs(
    x = NULL,
    y = expression(
      log[2] *
        " fold enrichment of cell proportion"
    ),
    title =
      "Cell-subtype enrichment in EFNB2 CCC hotspots",
    fill = "Major cell type",
    color = "Major cell type"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    )
  )

## Save hotspot enrichment plots----

ggsave(
  file.path(
    figure_dir,
    "EFNB2_major_hotspot_enrichment.pdf"
  ),
  p_major,
  width = 5,
  height = 4
)

ggsave(
  file.path(
    figure_dir,
    "EFNB2_minor_hotspot_enrichment.pdf"
  ),
  p_minor,
  width = 15,
  height = 5
)


plot_df_r <- read_fig("EFNB2_minor_enrichment_vs_spatial_coupling_sourcedata.csv") %>% arrange(rho) %>% mutate(cell_type=factor(cell_type,levels=cell_type))
p_minor_r <- ggplot(
  plot_df_r,
  aes(
    x = cell_type,
    y = rho
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(
      xend = cell_type,
      y = 0,
      yend = rho,
      color = rho
    ),
    linewidth = 0.8,
    alpha = 0.75
  ) +
  geom_point(
    aes(
      color = rho
    ),
    size = 4,
    alpha = 0.9
  ) +
  geom_point(
    data = plot_df_r %>%
      filter(
        FDR < 0.05
      ),
    shape = 21,
    fill = NA,
    color = "#D62728",
    size = 5.3,
    stroke = 1.1,
    show.legend = FALSE
  ) +
  scale_color_gradient2(
    low = "#3973A5",
    mid = "#F2F0EA",
    high = "#C95F4B",
    midpoint = 0,
    limits = c(
      -1,
      1
    ),
    name = "Spearman rho"
  ) +
  labs(
    x = NULL,
    y = expression(
      "Spearman " * rho
    ),
    title =
      "Cell-subtype enrichment associated with EFNB2 spatial coupling"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    figure_dir,
    "EFNB2_minor_enrichment_vs_spatial_coupling.pdf"
  ),
  p_minor_r,
  width = 8,
  height = 6
)


minor_enrichment_r_df <- read_fig("EFNB2_enrichment_vs_spatial_coupling_scatter_sourcedata.csv")
p_up <- plot_r_scatter(
  df = minor_enrichment_r_df,
  ct = "Cancer LumB SC",
  point_fill = "#F2D8CF",
  point_color = "#B65C47"
)

p_down <- plot_r_scatter(
  df = minor_enrichment_r_df,
  ct = "T cells CD8+",
  point_fill = "#DCE6EF",
  point_color = "#4F6D7A"
)

p_scatter <- p_up /
  p_down

ggsave(
  file.path(
    figure_dir,
    "EFNB2_enrichment_vs_spatial_coupling_scatter.pdf"
  ),
  p_scatter,
  width = 3.3,
  height = 6
)


major_enrichment_r_df <- read_fig("EFNB2_enrichment_vs_spatial_coupling_scatter_2_sourcedata.csv")
p_1 <- plot_r_scatter(
  df = major_enrichment_r_df,
  ct = "Endothelial",
  point_fill = "#DCE6EF",
  point_color = "#4F6D7A"
)

p_2 <- plot_r_scatter(
  df = major_enrichment_r_df,
  ct = "PVL",
  point_fill = "#DCE6EF",
  point_color = "#4F6D7A"
)

p_12 <- p_1 /
  p_2

ggsave(
  file.path(
    figure_dir,
    "EFNB2_enrichment_vs_spatial_coupling_scatter_2.pdf"
  ),
  p_12,
  width = 3.3,
  height = 6
)


overall_rank_all <- read_fig("EFNB2_pairwise_all_sourcedata.csv")
overall_rank_alive <- read_fig("EFNB2_pairwise_alive_5y_sourcedata.csv")
overall_rank_death <- read_fig("EFNB2_pairwise_death_5y_sourcedata.csv")
pair_cell_order <- overall_rank_all %>%
  group_by(
    sender_type
  ) %>%
  summarise(
    score = mean(
      median_percentile,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(
    score
  ) %>%
  pull(
    sender_type
  )

## Plot all samples----

p_pair_all <- plot_pair_bubble(
  overall_rank = overall_rank_all,
  title = "All patients",
  cell_order = pair_cell_order
)

## Plot five-year death----

p_pair_death <- plot_pair_bubble(
  overall_rank = overall_rank_death,
  title = "5-year death",
  cell_order = pair_cell_order
)

## Plot five-year alive----

p_pair_alive <- plot_pair_bubble(
  overall_rank = overall_rank_alive,
  title = "5-year alive",
  cell_order = pair_cell_order
)

## Save pairwise plots----

pdf(
  file.path(
    figure_dir,
    "EFNB2_pairwise_CCC.pdf"
  ),
  width = 6,
  height = 6,
  onefile = TRUE
)

print(
  p_pair_all
)

print(
  p_pair_death
)

print(
  p_pair_alive
)

dev.off()

ggsave(
  file.path(
    figure_dir,
    "EFNB2_pairwise_all.pdf"
  ),
  p_pair_all,
  width = 6,
  height = 6
)

ggsave(
  file.path(
    figure_dir,
    "EFNB2_pairwise_death_5y.pdf"
  ),
  p_pair_death,
  width = 6,
  height = 6
)

ggsave(
  file.path(
    figure_dir,
    "EFNB2_pairwise_alive_5y.pdf"
  ),
  p_pair_alive,
  width = 6,
  height = 6
)


cox_results <- read_fig("EFNB2_Cox_4_comparison_sourcedata.csv")
# Compare EFNB2 coupling across models----

cox_compare_df <- cox_results %>%
  filter(
    term == "r_z"
  ) %>%
  mutate(
    model_label = recode(
      model,
      "Model 1: r" =
        "Unadjusted",
      "Model 2: r + Endothelial" =
        "Adjusted for\nendothelial proportion",
      "Model 3: r + PVL" =
        "Adjusted for\nPVL proportion",
      "Model 4: r + Endothelial + PVL" =
        "Adjusted for endothelial +\nPVL proportions"
    ),
    model_label = factor(
      model_label,
      levels = rev(
        c(
          "Unadjusted",
          "Adjusted for\nendothelial proportion",
          "Adjusted for\nPVL proportion",
          "Adjusted for endothelial +\nPVL proportions"
        )
      )
    ),
    label = paste0(
      "HR = ",
      sprintf(
        "%.2f",
        HR
      ),
      " (",
      sprintf(
        "%.2f",
        CI_low
      ),
      "-",
      sprintf(
        "%.2f",
        CI_high
      ),
      "), P = ",
      format.pval(
        p,
        digits = 2,
        eps = 0.001
      )
    )
  )

# Plot Cox comparison----

p_cox_compare <- ggplot(
  cox_compare_df,
  aes(
    x = HR,
    y = model_label
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey60"
  ) +
  geom_errorbarh(
    aes(
      xmin = CI_low,
      xmax = CI_high
    ),
    height = 0.12,
    linewidth = 0.8,
    color = "grey45"
  ) +
  geom_point(
    size = 3.8,
    color = "#B74F46"
  ) +
  geom_text(
    aes(
      label = label
    ),
    nudge_y = 0.22,
    size = 3.3,
    hjust = 0.5
  ) +
  scale_x_log10(
    breaks = c(
      0.5,
      1,
      2,
      4,
      8
    )
  ) +
  scale_y_discrete(
    expand = expansion(
      add = c(
        0.5,
        0.7
      )
    )
  ) +
  labs(
    x = "Hazard ratio for mortality (95% CI)",
    y = NULL,
    title = "EFNB2 spatial coupling after vascular adjustment"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      size = 12,
      face = "bold",
      hjust = 0.5
    ),
    axis.title.x = element_text(
      size = 11
    ),
    plot.margin = margin(
      8,
      12,
      8,
      8
    )
  )


# Prepare all Cox terms----

cox_plot_df <- cox_results %>%
  mutate(
    term_label = recode(
      term,
      "r_z" =
        "EFNB2 spatial coupling",
      "Endothelial_z" =
        "Endothelial proportion",
      "PVL_z" =
        "PVL proportion"
    ),
    label = paste0(
      "HR = ",
      sprintf(
        "%.2f",
        HR
      ),
      " (",
      sprintf(
        "%.2f",
        CI_low
      ),
      "-",
      sprintf(
        "%.2f",
        CI_high
      ),
      "), P = ",
      format.pval(
        p,
        digits = 2,
        eps = 0.001
      )
    )
  )

# Plot one Cox model----

plot_cox_model <- function(
    data,
    model_name,
    title
){

  plot_df <- data %>%
    filter(
      model == model_name
    ) %>%
    mutate(
      term_label = factor(
        term_label,
        levels = rev(
          term_label
        )
      )
    )

  xmin <- min(
    c(
      1,
      plot_df$CI_low
    ),
    na.rm = TRUE
  )

  xmax <- max(
    c(
      1,
      plot_df$CI_high
    ),
    na.rm = TRUE
  )

  xmin <- xmin * 0.8
  xmax <- xmax * 1.25

  ggplot(
    plot_df,
    aes(
      x = HR,
      y = term_label
    )
  ) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey60"
    ) +
    geom_errorbarh(
      aes(
        xmin = CI_low,
        xmax = CI_high
      ),
      height = 0.12,
      linewidth = 0.8,
      color = "grey45"
    ) +
    geom_point(
      size = 3.6,
      color = "#B74F46"
    ) +
    geom_text(
      aes(
        label = label
      ),
      nudge_y = 0.22,
      size = 3.3,
      hjust = 0.5
    ) +
    scale_x_log10(
      breaks = c(
        0.25,
        0.5,
        1,
        2,
        4,
        8
      ),
      limits = c(
        xmin,
        xmax
      )
    ) +
    scale_y_discrete(
      expand = expansion(
        add = c(
          0.5,
          0.7
        )
      )
    ) +
    labs(
      x = "Hazard ratio for mortality (95% CI)",
      y = NULL,
      title = title
    ) +
    theme_classic(
      base_size = 13
    ) +
    theme(
      plot.title = element_text(
        size = 12,
        face = "bold",
        hjust = 0.5
      ),
      axis.text.y = element_text(
        size = 10.5
      ),
      axis.title.x = element_text(
        size = 11
      ),
      plot.margin = margin(
        8,
        12,
        8,
        8
      )
    )
}

# Plot four Cox models----

p_cox_m1 <- plot_cox_model(
  cox_plot_df,
  model_name = "Model 1: r",
  title = "Unadjusted model"
)

p_cox_m2 <- plot_cox_model(
  cox_plot_df,
  model_name = "Model 2: r + Endothelial",
  title = "Adjusted for endothelial proportion"
)

p_cox_m3 <- plot_cox_model(
  cox_plot_df,
  model_name = "Model 3: r + PVL",
  title = "Adjusted for PVL proportion"
)

p_cox_m4 <- plot_cox_model(
  cox_plot_df,
  model_name = "Model 4: r + Endothelial + PVL",
  title = "Adjusted for endothelial + PVL proportions"
)

p_four_models <- (
  p_cox_m1 +
    p_cox_m2
) / (
  p_cox_m3 +
    p_cox_m4
)



ggsave(file.path(figure_dir,"EFNB2_Cox_4_comparison.pdf"),p_cox_compare,width=5,height=5)
ggsave(file.path(figure_dir,"EFNB2_Cox_adjustment_comparison.pdf"),p_four_models,width=10,height=6)
