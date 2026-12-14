# Define project paths, analysis parameters, palettes and shared downstream functions.
# Run from Figure5_HumanLiver/; execute this file before the numbered analysis scripts.



# Project paths----
project_dir <- path.expand(Sys.getenv("HL_DATA_ROOT", "."))

data_dir <- c(
  "HCC-4L" = file.path(project_dir, "data", "HCC-4L"),
  "ICC-1L" = file.path(project_dir, "data", "ICC-1L")
)

intermediate_dir <- file.path(project_dir, "data_intermediate")
table_dir <- file.path(project_dir, "Plotdata")
figure_dir <- file.path(project_dir, "Plot")
log_dir <- file.path(project_dir, "logs")

samples <- c("HCC-4L", "ICC-1L")

# Input files----
data_file <- "data.rds"
lidar_file <- "lidardata.rds"

# Analysis parameters----
k_edge <- 10

ligand_p_cutoff <- 0.05
ligand_r_cutoff <- 0

cor_cutoff <- -0.2

n_go_terms <- 8
n_heatmap_ligands <- 50

# Region definition----
region_clusters <- list("HCC-4L"=list(transition=TRUE), "ICC-1L"=list(transition=FALSE))

# Optional analysis----
run_gsea <- c(
  "HCC-4L" = FALSE,
  "ICC-1L" = TRUE
)

# Colors----
region_colors <- c(
  "t" = "#424280",
  "n" = "#6CB5A4",
  "c" = "#E0E0E0"
)

tumor_color <- "#424280"
normal_color <- "#6CB5A4"
transition_color <- "#E0E0E0"

heatmap_colors <- c("#4979B6", "white", "#D9352A")

# Supplementary parameters----
edge_ligands_highlight <- c("ITGAL", "CCL8", "VTN", "INHBA")
n_ligand_labels_each_side <- 5

profile_ncol <- 5

raster_dpi <- 300

# Total candidate count before adding highlighted ligands and removing duplicates.
n_profile_ligands <- 20

# Random seed----
random_seed <- 1234
set.seed(random_seed)

# Directory functions----
ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

image_coordinates <- function(data) {
  xy <- data@images[["slice1"]]@coordinates
  ids <- colnames(data)
  stopifnot(!anyDuplicated(rownames(xy)), all(ids %in% rownames(xy)))
  xy[ids, c("imagecol", "imagerow"), drop = FALSE]
}

# Region functions----
assign_regions <- function(data, sample_id) {
  meta <- data[[]]
  ids <- colnames(data)
  if (!"tcn" %in% names(meta)) stop("Missing tcn in data.rds for ", sample_id)
  stopifnot(!anyDuplicated(rownames(meta)), setequal(ids, rownames(meta)))
  z <- as.character(meta[ids, "tcn"])
  z <- tolower(trimws(z))
  z <- unname(c(t="t",tumor="t",n="n",normal="n",c="c",transition="c")[z])
  expected <- if(region_clusters[[sample_id]]$transition) c("t","n","c") else c("t","n")
  if(anyNA(z)||!setequal(z,expected)) stop("Invalid region labels for ",sample_id)
  data$tcn <- setNames(z,colnames(data))
  data
}

# LiDAR score functions----
align_score_matrix <- function(score_mat, cells) {
  if (is.null(rownames(score_mat))) {
    stop("LiDAR aggregated score matrix has no row names.")
  }

  if (anyDuplicated(cells) || anyDuplicated(rownames(score_mat))) {
    stop("Duplicate cell identifiers prevent unambiguous score alignment.")
  }
  missing_cells <- setdiff(cells, rownames(score_mat))

  if (length(missing_cells) > 0) {
    stop(
      "LiDAR score matrix is missing ",
      length(missing_cells),
      " cells from the Seurat object."
    )
  }

  score_mat[cells, , drop = FALSE]
}

# Distance functions----
calculate_nearest_distance <- function(source_df, target_df, k = 10) {
  if (nrow(source_df) == 0) {
    stop("Source region contains no cells.")
  }

  if (nrow(target_df) < k) {
    stop("Target region contains fewer cells than k.")
  }

  query_mat <- as.matrix(source_df[, c("imagecol", "imagerow")])
  target_mat <- as.matrix(target_df[, c("imagecol", "imagerow")])

  nn <- RANN::nn2(target_mat, query = query_mat, k = k)

  data.frame(
    cell = source_df$cell,
    tcn = source_df$tcn,
    avg_distance = rowMeans(nn$nn.dists)
  )
}

assign_distance_group <- function(distance, prefix) {
  breaks <- quantile(
    distance,
    probs = seq(0, 1, 0.25),
    na.rm = TRUE
  )

  if (length(unique(breaks)) != length(breaks)) {
    stop(
      "Distance quantile breaks are not unique for group ",
      prefix,
      "."
    )
  }

  cut(
    distance,
    breaks = breaks,
    include.lowest = TRUE,
    labels = paste0(prefix, 1:4)
  )
}

make_distance_colors <- function(has_transition = FALSE) {
  colors_t <- colorRampPalette(
    c("#424280", "#E0E0E0")
  )(5)

  colors_n <- colorRampPalette(
    c("#6CB5A4", "#E0E0E0")
  )(5)

  if (has_transition) {
    c(
      setNames(colors_n[4:1], paste0("N", 4:1)),
      setNames("#E0E0E0", "Transition"),
      setNames(colors_t[1:4], paste0("T", 1:4))
    )
  } else {
    c(
      setNames(colors_n[4:1], paste0("N", 4:1)),
      setNames(colors_t[1:4], paste0("T", 1:4))
    )
  }
}

# Enrichment functions----
map_gene_symbols <- function(genes) {
  genes <- unique(as.character(genes[!is.na(genes)]))
  keys <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "SYMBOL")
  valid <- intersect(genes, keys)
  if (!length(valid)) {
    warning("No gene symbols could be mapped to Entrez IDs.")
    return(data.frame(SYMBOL = character(), ENTREZID = character()))
  }
  if (length(valid) < length(genes)) {
    warning(length(genes) - length(valid), " gene symbols were not found in the annotation database.")
  }
  clusterProfiler::bitr(valid, fromType = "SYMBOL", toType = "ENTREZID",
                        OrgDb = org.Hs.eg.db::org.Hs.eg.db)
}

run_go_enrichment <- function(genes) {
  genes <- unique(genes)

  if (length(genes) == 0) {
    return(NULL)
  }

  gene_df <- map_gene_symbols(genes)

  if (is.null(gene_df) || nrow(gene_df) == 0) {
    return(NULL)
  }

  clusterProfiler::enrichGO(
    gene = unique(gene_df$ENTREZID),
    OrgDb = org.Hs.eg.db::org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pvalueCutoff = 0.05,
    pAdjustMethod = "fdr",
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500
  )
}

parse_gene_ratio <- function(x) {
  parts <- strsplit(x, "/", fixed = TRUE)

  vapply(
    parts,
    function(z) as.numeric(z[1]) / as.numeric(z[2]),
    numeric(1)
  )
}

prepare_go_plot_data <- function(ego, n = 8, reverse = FALSE) {
  if (is.null(ego)) {
    return(NULL)
  }

  out <- as.data.frame(ego)

  if (nrow(out) == 0) {
    return(NULL)
  }

  out <- out %>%
    dplyr::slice_head(n = n) %>%
    dplyr::mutate(
      GeneRatio = parse_gene_ratio(GeneRatio)
    ) %>%
    dplyr::arrange(
      dplyr::desc(GeneRatio),
      p.adjust
    )

  if (reverse) {
    out$GeneRatio <- -out$GeneRatio
  }

  out$Description <- factor(
    out$Description,
    levels = rev(out$Description)
  )

  out
}

# Spatial plot functions----
plot_spatial_lidar_score <- function(
    plotdata,
    ligand,
    title_suffix = "",
    xlim = NULL,
    ylim = NULL
) {
  ggplot2::ggplot(
    plotdata,
    ggplot2::aes(
      x = row,
      y = col,
      color = score
    )
  ) +
    ggrastr::geom_point_rast(size = 0.8, alpha = 1, raster.dpi = 600)+
    ggplot2::scale_color_gradient2(
      low = "grey95",
      mid = "grey95",
      high = "#65000C",
      name = "LiDAR score"
    ) +
    ggplot2::coord_cartesian(
      xlim = xlim,
      ylim = ylim
    ) +
    ggplot2::labs(
      title = paste(ligand, title_suffix)
    ) +
    ggplot2::theme_test() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = 10),
      legend.text = ggplot2::element_text(size = 8)
    )
}

# Supplementary spatial functions----
plot_signed_edge_distance <- function(
    data,
    distance_var = "avg_crossgroup_dist10",
    image_name = "slice1",
    point_size = 0.3,
    raster_dpi = 300,
    normal_color = "#6CB5A4",
    tumor_color = "#424280",
    transition_color = "#E0E0E0"
) {
  coord <- data@images[[image_name]]@coordinates[colnames(data), , drop = FALSE]
  coord$cell <- rownames(coord)

  metadata <- data[[]]

  plotdata <- data.frame(
    cell = coord$cell,
    x = coord$imagecol,
    y = -coord$imagerow,
    tcn = metadata[match(coord$cell, rownames(metadata)), "tcn"],
    distance = metadata[match(coord$cell, rownames(metadata)), distance_var]
  )

  if (any(is.na(plotdata$tcn))) {
    stop("Failed to match region labels to spatial coordinates.")
  }

  plotdata$distance_signed <- ifelse(
    plotdata$tcn == "n",
    -plotdata$distance,
    ifelse(plotdata$tcn == "t", plotdata$distance, NA_real_)
  )

  max_abs <- max(abs(plotdata$distance_signed), na.rm = TRUE)
  if (!is.finite(max_abs)) stop("No finite signed edge distances are available.")

  ggplot2::ggplot(
    plotdata,
    ggplot2::aes(x = x, y = y, color = distance_signed)
  ) +
    ggrastr::geom_point_rast(
      size = point_size,
      alpha = 1,
      raster.dpi = raster_dpi
    ) +
    ggplot2::scale_color_gradient2(
      low = normal_color,
      mid = "grey95",
      high = tumor_color,
      midpoint = 0,
      limits = c(-max_abs, max_abs),
      na.value = transition_color,
      name = "Signed distance"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.title = ggplot2::element_text(size = 9),
      legend.text = ggplot2::element_text(size = 8)
    )
}

# Supplementary plot functions----
plot_ligand_profiles <- function(profile_data, colors, ncol = 5) {
  ggplot2::ggplot(
    profile_data,
    ggplot2::aes(
      x = region,
      y = mean_score_z,
      group = 1
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linewidth = 0.3,
      color = "grey80"
    ) +
    ggplot2::geom_line(
      linewidth = 0.5,
      color = "#555555"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(color = region),
      size = 1.5
    ) +
    ggplot2::scale_color_manual(
      values = colors,
      drop = FALSE
    ) +
    ggplot2::facet_wrap(
      ~ Ligand,
      ncol = ncol
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Scaled mean LiDAR score"
    ) +
    ggplot2::theme_classic(base_size = 8) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        size = 6
      ),
      axis.text.y = ggplot2::element_text(
        size = 6
      ),
      axis.title.y = ggplot2::element_text(
        size = 7
      ),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        size = 7,
        face = "italic"
      ),
      legend.position = "none"
    )
}

# Return NA when a Spearman correlation is undefined.
safe_spearman <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 2L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(NA_real_)
  }
  stats::cor(x, y, method = "spearman")
}

# Create output directories.
invisible(lapply(c(figure_dir, log_dir), ensure_dir))
