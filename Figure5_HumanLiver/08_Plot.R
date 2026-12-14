source("00_Functions.R", local=TRUE)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(cowplot)
library(ComplexHeatmap)
library(circlize)
library(grid)
options(digits=7)
readp <- function(...) read.csv(file.path(table_dir,...),check.names=FALSE,stringsAsFactors=FALSE)
for (sample_id in samples) {
 sample_figure_dir <- file.path(figure_dir,sample_id); ensure_dir(sample_figure_dir)
 sample_table_dir <- file.path(table_dir,sample_id)
 distance_colors <- make_distance_colors(region_clusters[[sample_id]]$transition)
 z <- readp(sample_id,"region_spatial_source.csv")
 z$region <- factor(z$region,levels=names(region_colors)); z$distance_group <- factor(z$distance_group,levels=names(distance_colors))
 stopifnot(!anyNA(z$region),!anyNA(z$distance_group))
 # CSV-only spatial rendering: original image coordinates, no tissue background.
 p_region <- ggplot(z,aes(imagecol,-imagerow,color=region))+ggrastr::geom_point_rast(size=0.8,raster.dpi=600)+scale_color_manual(values=region_colors,labels=c(t="Tumor",n="Normal",c="Transition"))+coord_fixed()+theme_void()+labs(color="Region")
 p_distance <- ggplot(z,aes(imagecol,-imagerow,color=distance_group))+ggrastr::geom_point_rast(size=0.8,raster.dpi=600)+scale_color_manual(values=distance_colors)+coord_fixed()+theme_void()+labs(color=NULL)
 cent <- z %>% group_by(distance_group) %>% summarise(imagecol=median(imagecol),imagerow=median(imagerow),.groups="drop")
 p_distance <- p_distance+geom_text(data=cent,aes(label=distance_group),color="black",size=3,show.legend=FALSE)
 for (nm in c("Region","8Distancegroup")) {
  pp <- if(nm=="Region") p_region else p_distance
  ggsave(file.path(sample_figure_dir,paste0(nm,"_legend.pdf")),pp,width=3,height=3)
  ggsave(file.path(sample_figure_dir,paste0(nm,".pdf")),pp+theme(legend.position="none"),width=3,height=3)
 }
 z <- readp(sample_id,"Supp_edge_signed_distance_source.csv")
 max_abs <- max(abs(z$signed_distance),na.rm=TRUE)
 pp <- ggplot(z,aes(imagecol,-imagerow,color=signed_distance))+ggrastr::geom_point_rast(size=.3,raster.dpi=raster_dpi)+scale_color_gradient2(low=normal_color,mid="grey95",high=tumor_color,limits=c(-max_abs,max_abs),na.value=transition_color,name="Signed distance",labels=function(x)sprintf("%.2f",x))+coord_fixed()+theme_void()
 ggsave(file.path(sample_figure_dir,"Supp_edge_signed_distance.pdf"),pp,width=3,height=3)
}
# Global association: derive labels and colours from the frozen rank table.
supp_figure_dir <- file.path(figure_dir,"supplementary"); ensure_dir(supp_figure_dir)
plotdata <- readp("supplementary","Supp_global_ligand_distance_association.csv") %>% mutate(region_label=recode(region,t="Tumor",n="Normal"),panel=paste(sample,region_label))
# Select labels----
auto_labels <- plotdata %>%
  group_by(sample, region) %>%
  arrange(rank, .by_group = TRUE) %>%
  summarise(
    negative = list(head(Ligand, n_ligand_labels_each_side)),
    positive = list(tail(Ligand, n_ligand_labels_each_side)),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    labels = list(
      unique(c(
        negative,
        positive,
        edge_ligands_highlight
      ))
    )
  ) %>%
  ungroup() %>%
  dplyr::select(sample, region, labels)

plotdata <- plotdata %>%
  left_join(auto_labels, by = c("sample", "region")) %>%
  rowwise() %>%
  mutate(label = ifelse(Ligand %in% labels, Ligand, NA_character_)) %>%
  ungroup() %>%
  dplyr::select(-labels)

# Prepare point colors----
plotdata <- plotdata %>%
  mutate(
    edge_associated = rho < cor_cutoff,
    point_color = case_when(
      edge_associated & region == "t" ~ tumor_color,
      edge_associated & region == "n" ~ normal_color,
      TRUE ~ "grey70"
    )
  )

# Set panel order----
plotdata$panel <- factor(
  plotdata$panel,
  levels = c(
    "ICC-1L Normal",
    "ICC-1L Tumor",
    "HCC-4L Normal",
    "HCC-4L Tumor"
  )
)

# Plot global association----
p <- ggplot(
  plotdata,
  aes(x = rho, y = rank)
) +
  geom_rect(
    data = distinct(plotdata, panel),
    aes(
      xmin = -Inf,
      xmax = cor_cutoff,
      ymin = -Inf,
      ymax = Inf
    ),
    inherit.aes = FALSE,
    fill = "grey95"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_vline(
    xintercept = cor_cutoff,
    linetype = "dotted",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_point(
    aes(color = point_color),
    size = 1.5
  ) +
  scale_color_identity() +
  ggrepel::geom_text_repel(
    data = plotdata %>% filter(!is.na(label)),
    aes(label = label),
    size = 2.5,
    min.segment.length = 0,
    box.padding = 0.25,
    point.padding = 0.15,
    max.overlaps = Inf,
    seed = 1234
  ) +
  facet_wrap(
    ~ panel,
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    x = "Spearman correlation with distance",
    y = "Ligand rank"
  ) +
  theme_classic(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 9, face = "bold"),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8)
  )

# Save figure----
ggsave(
  file.path(
    supp_figure_dir,
    "Supp_global_ligand_distance_association.pdf"
  ),
  p,
  width = 7,
  height = 6
)


for(sample_id in samples) {
 sample_table_dir <- file.path(table_dir,sample_id); sample_figure_dir <- file.path(figure_dir,sample_id)
 read_go <- function(side) {f <- file.path(sample_table_dir,paste0("GO_",side,"_plot_source.csv")); z <- read.csv(f,check.names=FALSE); if(!nrow(z)) return(NULL); z$Description <- factor(z$Description,levels=rev(unique(z$Description))); z}
 plotdata_t <- read_go("tumor"); plotdata_n <- read_go("normal")
  if (is.null(plotdata_t) || is.null(plotdata_n)) {
    warning("One or both sides have no GO terms to plot for ", sample_id)
  }
  if (!is.null(plotdata_t) || !is.null(plotdata_n)) {

    combined_data <- bind_rows(plotdata_t, plotdata_n) %>%
      dplyr::select(Count, p.adjust)

    count_limits <- range(
      combined_data$Count,
      na.rm = TRUE
    )

    neglog_padj_limits <- range(
      -log2(combined_data$p.adjust),
      na.rm = TRUE
    )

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
          labels = function(x) sprintf("%.2f",abs(x))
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
          labels = function(x) sprintf("%.2f",abs(x))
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

}

for(sample_id in samples) {
 sample_figure_dir <- file.path(figure_dir,sample_id); distance_colors <- make_distance_colors(region_clusters[[sample_id]]$transition)
 source_dir <- file.path(table_dir,sample_id,"ligand_profiles")
 files <- list.files(source_dir,pattern="_spot_profile[.]csv$",full.names=TRUE)
 stopifnot(length(files)>0)
 ligand_order_file <- file.path(table_dir,sample_id,"spatial_ligand_order.csv")
 ligand_order <- read.csv(ligand_order_file)$Ligand
 files <- file.path(source_dir,paste0(ligand_order,"_spot_profile.csv")); stopifnot(all(file.exists(files)))
 pdf(file.path(sample_figure_dir,"ccc_lineplot.pdf"),width=5,height=5)
 for(f in files) {
 ligand <- sub("_spot_profile[.]csv$","",basename(f)); plotdata <- read.csv(f); means <- read.csv(file.path(source_dir,paste0(ligand,"_regional_mean.csv")))
 plotdata$region <- factor(plotdata$region,levels=names(distance_colors)); means$region <- factor(means$region,levels=names(distance_colors))
    ymin <- min(
      means$mean_score,
      na.rm = TRUE
    )

    ymax <- max(
      means$mean_score,
      na.rm = TRUE
    )

    yrange <- ymax - ymin

    if (
      !is.finite(yrange) ||
      yrange == 0
    ) {
      yrange <- max(
        abs(c(ymin, ymax)),
        1
      ) * 0.1
    }

    ymin_plot <- ymin - 0.1 * yrange
    ymax_plot <- ymax + 0.1 * yrange

    ## Plot regional means----
    p_mean <- ggplot(
      means,
      aes(
        x = region,
        y = mean_score,
        color = region,
        group = 1
      )
    ) +
      geom_line(
        color = "#FBBA9F",
        linewidth = 1.2
      ) +
      geom_point(size = 3) +
      scale_color_manual(
        values = distance_colors
      ) +
      theme_test() +
      labs(
        x = "Region",
        y = paste0(
          "log10(",
          ligand,
          " + 1)"
        ),
        title = paste(
          "Average LiDAR score of",
          ligand,
          "across regions"
        )
      ) +
      coord_cartesian(
        ylim = c(
          ymin_plot,
          ymax_plot
        )
      ) +
      theme(
        axis.text.x = element_text(
          angle = 0,
          hjust = 0.5
        ),
        legend.position = "none"
      )

    ## Plot continuous distance----
    p_spot <- ggplot(
      plotdata,
      aes(
        x = distance_signed,
        y = log10_score,
        color = region
      )
    ) +
      geom_point(alpha = 0.6) +
      geom_smooth(
        color = "#FA694A",
        se = FALSE,
        linewidth = 1.2
      ) +
      scale_color_manual(
        values = distance_colors
      ) +
      theme_test() +
      labs(
        x = "Distance to the edge",
        y = paste0(
          "log10(",
          ligand,
          " + 1)"
        ),
        title = paste(
          "LiDAR score of",
          ligand,
          "across tumor edge"
        )
      ) +
      theme(
        axis.text.x = element_text(
          angle = 0,
          hjust = 0.5
        ),
        legend.position = "none"
      )

    print(
      p_spot /
        p_mean +
        plot_layout(
          heights = c(1.5, 1)
        )
    )
  }

  dev.off()


}

for(sample_id in samples) {
 profile_data <- readp("supplementary",paste0("Supp_ligand_edge_profiles_",sample_id,".csv"))
 distance_colors <- make_distance_colors(region_clusters[[sample_id]]$transition)
 profile_data$region <- factor(profile_data$region,levels=names(distance_colors)); profile_data$Ligand <- factor(profile_data$Ligand,levels=unique(profile_data$Ligand))
 profile_ligands <- levels(profile_data$Ligand)
  ## Plot ligand profiles----
  p <- plot_ligand_profiles(
    profile_data = profile_data,
    colors = distance_colors,
    ncol = profile_ncol
  )

  ## Save figure----
  n_rows <- ceiling(
    length(profile_ligands) /
      profile_ncol
  )

  figure_height <- max(
    3,
    n_rows * 1
  )

  ggsave(
    file.path(
      supp_figure_dir,
      paste0(
        "Supp_ligand_edge_profiles_",
        sample_id,
        ".pdf"
      )
    ),
    p,
    width = 8,
    height = figure_height
  )
}


for(sample_id in samples) {
 sample_figure_dir <- file.path(figure_dir,sample_id)
 heatmat_scaled <- as.matrix(read.csv(file.path(table_dir,sample_id,"ligand_edge_heatmap_scaled.csv"),row.names=1,check.names=FALSE))
 meta <- readp(sample_id,"ligand_edge_heatmap_annotation.csv"); stopifnot(identical(colnames(heatmat_scaled),meta$cell),all(is.finite(heatmat_scaled)))
 region_sorted <- meta$region
  ## Prepare annotation----
  region_col <- region_colors[
    unique(region_sorted)
  ]

  col_anno <- columnAnnotation(
    Region = region_sorted,
    col = list(
      Region = region_col
    ),
    annotation_legend_param = list(
      title = "Region"
    )
  )

  color_fun <- colorRamp2(
    c(-2, 0, 2),
    heatmap_colors
  )

  ## Build heatmap----
  ht <- Heatmap(
    heatmat_scaled,
    name = "Score",
    col = color_fun,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    top_annotation = col_anno,
    row_title = "Ligands",
    column_title =
      "Cells (Sorted by distance to the edge)",
    heatmap_legend_param = list(
      title = "LiDAR score"
    ),
    row_names_gp = gpar(
      fontsize = 8
    ),
    column_names_gp = gpar(
      fontsize = 8
    )
  )

  ## Save heatmap----
  pdf(
    file.path(
      sample_figure_dir,
      "ligand_edge_heatmap.pdf"
    ),
    width = 8.8,
    height = 6.8
  )

  drawn_ht <- draw(
    ht,
    padding = unit(
      c(1, 1, 1, 1),
      "cm"
    )
  )

  dev.off()
}

for(sample_id in samples) {
 sample_figure_dir <- file.path(figure_dir,sample_id); source_dir <- file.path(table_dir,sample_id,"spatial_lidar_scores")
 ligand_diff_sig <- readp(sample_id,"spatial_ligand_order.csv")$Ligand
 pdf(file.path(sample_figure_dir,"aggregated_score_spatialplot_combined.pdf"),height=3.3,width=12)
 for(ligand in ligand_diff_sig) {
  plotdata_all <- read.csv(file.path(source_dir,paste0(ligand,"_spatial_score.csv")),check.names=FALSE)
    x_range <- range(
      plotdata_all$row,
      na.rm = TRUE
    )

    y_range <- range(
      plotdata_all$col,
      na.rm = TRUE
    )

    plotdata_t <- plotdata_all %>%
      filter(tcn == "t")

    plotdata_n <- plotdata_all %>%
      filter(tcn == "n")

    # Use independent color ranges for the three spatial panels.
    p_all <- plot_spatial_lidar_score(
      plotdata_all,
      ligand,
      "(all)",
      xlim = x_range,
      ylim = y_range
    )

    p_t <- plot_spatial_lidar_score(
      plotdata_t,
      ligand,
      "(tumor)",
      xlim = x_range,
      ylim = y_range
    )

    p_n <- plot_spatial_lidar_score(
      plotdata_n,
      ligand,
      "(normal)",
      xlim = x_range,
      ylim = y_range
    )

    combined_plot <-
      p_all +
      p_t +
      p_n +
      plot_layout(
        ncol = 3
      )

    print(combined_plot)
  }

  dev.off()

}
