source("../00_Common.R",local=TRUE)
source("../00_PlotFunctions.R",local=TRUE)
paths <- cohort_paths("STdataset2_PNAS")
figure_dir <- paths$plot
read_fig <- function(nm) read_csv(file.path(paths$plotdata,"figures",nm))
read_tab <- function(nm) read_csv(file.path(paths$plotdata,"tables",nm))
roc_plot_data <- read_fig("composite_event_AUC_top10_sourcedata.csv")
roc_plot_data$Ligand <- factor(roc_plot_data$Ligand,levels=rev(as.character(roc_plot_data$Ligand)))
auc_limits <- range(c(0.45,0.9,roc_plot_data$AUC))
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


colors <- c("#5E8C8A","#D08A5B")
p <- render_roc(read_tab("EFNB2_ROC_curve_composite.csv"),read_tab("EFNB2_ROC_composite.csv"),"EFNB2 spatial coupling and composite event",xlabel="1 - Specificity")
ggsave(file.path(figure_dir,"EFNB2_spatial_coupling_ROC_composite.pdf"),p,width=4,height=4)
p <- render_km(read_fig("EFNB2_spatial_coupling_KM_composite_plot_data.csv"),"EFNB2 spatial coupling",ylab="Composite event-free survival",colors=colors,break.time.by = 40)
save_pages(file.path(figure_dir,"EFNB2_spatial_coupling_KM_composite.pdf"),list(p),5,5)
e <- read_fig("EFNB2_EPHB4_pseudobulk_KM_plot_data.csv")
expr_names <- c("EFNB2","EPHB4","EFNB2_EPHB4")
expr_titles <- c("EFNB2 expression","EPHB4 expression","EFNB2-EPHB4 expression")
ps <- lapply(seq_along(expr_names),function(i)render_km(e[e$Variable==expr_names[i],,drop=FALSE],expr_titles[i],ylab="Composite event-free survival",colors=colors,break.time.by = 40,kind="expression"))
p_all <- survminer::arrange_ggsurvplots(ps,print=FALSE,ncol=3,nrow=1,risk.table.height=0.25)
save_pages(file.path(figure_dir,"EFNB2_EPHB4_pseudobulk_KM.pdf"),list(p_all),15,5)
