# Define project paths, analysis parameters, plotting palettes and shared utilities.
# Run from Figure4_MouseEmbryo/; execute this file before the numbered analysis scripts.

library(LiDAR)

# Paths----
project_dir <- path.expand(Sys.getenv("ME_DATA_ROOT", "."))

preprocess_dir <- file.path(project_dir, "data_intermediate", "Preprocess")
lidar_dir <- file.path(project_dir, "data_intermediate", "LiDAR")
benchmark_dir <- file.path(project_dir, "data", "Benchmark")

intermediate_dir <- file.path(project_dir, "data_intermediate")
result_dir <- file.path(project_dir, "Plotdata")
log_dir <- file.path(project_dir, "logs")

## Intermediate data----
benchmark_intermediate_dir <- file.path(intermediate_dir, "benchmark")
moran_intermediate_dir <- file.path(intermediate_dir, "moran")
ccc_intermediate_dir <- file.path(intermediate_dir, "ccc_cluster")
pairwise_intermediate_dir <- file.path(intermediate_dir, "pairwise")

## Result directories----
main_figure_dir <- result_dir
supp_figure_dir <- result_dir
table_dir <- file.path(result_dir, "tables")

# Input files----

## Spatial annotation----
seu_file <- file.path(
  preprocess_dir,
  "anno_E9.5_E1S1.MOSTA.rds"
)

## LiDAR----
lidar_file <- file.path(
  lidar_dir,
  "lidardata_E9.5_E1S1.MOSTA_thres10.rds"
)

lidar_moran_file <- file.path(
  lidar_dir,
  "MoranI_LiDAR_all_ligands.csv"
)

lidar_local_moran_file <- file.path(
  lidar_dir,
  "LocalMoran_LiDAR_hotspots_all_ligands.csv"
)

## COMMOT----
commot_score_file <- file.path(
  benchmark_dir,
  "COMMOT",
  "commot-all-receiver_10.csv"
)

commot_moran_file <- file.path(
  benchmark_dir,
  "COMMOT",
  "MoranI_COMMOT_all_ligands.csv"
)

## SpatialDM----
spatialdm_score_file <- file.path(
  benchmark_dir,
  "SpatialDM",
  "SpatialDM_78.csv"
)

spatialdm_moran_file <- file.path(
  benchmark_dir,
  "SpatialDM",
  "MoranI_SpatialDM_all_ligands.csv"
)

## stLearn----
stlearn_score_file <- file.path(
  benchmark_dir,
  "stLearn",
  "lr_scores.csv"
)

stlearn_moran_file <- file.path(
  benchmark_dir,
  "stLearn",
  "MoranI_stLearn_all_ligands.csv"
)

## Receptor baseline----
receptor_score_file <- file.path(
  benchmark_dir,
  "Receptor",
  "ligand_cores_receptor_exp.csv"
)

receptor_moran_file <- file.path(
  benchmark_dir,
  "Receptor",
  "MoranI_receptor_all_ligands.csv"
)

# Global parameters----

random_seed <- 1234

## Spatial neighbors----
moran_knn_k <- 6
moran_nsim <- 999

## Moran ligand selection----
moran_p_cutoff <- 0.001
moran_i_cutoff <- 0.5
moran_top_n <- 50
moran_spatial_top_n <- 10

## LiDAR ligand selection----
lidar_diffusion_p_cutoff <- 0.001
lidar_diffusion_r_cutoff <- 0
lidar_cluster_top_n <- 100

## CCC clustering----
ccc_pca_dims <- 1:20
ccc_resolution <- 0.8
expression_resolution <- 1.2

# Optional precomputed standalone pairwise matrix.
pairwise_score_file <- file.path(lidar_dir, "Bmp10_pairwise_score.rds")

## Pairwise communication----
pairwise_ligand <- "Bmp10"
pairwise_top_n <- 200

# Method order----

benchmark_methods <- c(
  "COMMOT",
  "SpatialDM",
  "stLearn",
  "Receptor",
  "LiDAR"
)

# Annotation order----

annotation_order <- c(
  "Cavity",
  "Brain",
  "Heart",
  "Liver",
  "Neural crest",
  "Connective tissue",
  "Notochord",
  "Sclerotome",
  "Branchial arch",
  "Dermomyotome",
  "AGM",
  "Mesenchyme"
  
)

row_order <- c(
  "9","12","11","10","0","14","4", "15","3","1","6","8","5","7","2","13","16"
)

# Colors----

## Benchmark methods----
benchmark_colors <- c(
  "COMMOT" = "#B1B9CF",
  "SpatialDM" = "#F09084",
  "stLearn" = "#91C7AE",
  "Receptor" = "grey",
  "LiDAR" = "#F7D060"
)

## Anatomical annotations----
annotation_colors <- c(
  "AGM" = "#A65628",
  "Brain" = "#377EB8",
  "Branchial arch" = "#FC8D62",
  "Cavity" = "grey",
  "Connective tissue" = "#FFFF33",
  "Dermomyotome" = "#F781BF",
  "Heart" = "#E41A1C",
  "Liver" = "#FF7F00",
  "Mesenchyme" = "#4DAF4A",
  "Neural crest" = "#66C2A5",
  "Notochord" = "#984EA3",
  "Sclerotome" = "#8DA0CB"
)

## CCC clusters----

ccc_colors <- c(
  "0"  = "#377EB8",
  "1"  = "#4F93B7",
  "2"  = "#F781BF",
  "3"  = "#66C2A5",
  "4"  = "#E41A1C",
  "5"  = "#8DA0CB",
  "6"  = "#E5D94A",
  "7"  = "#E88770",
  "8"  = "#6A3D9A",
  "9"  = "#BEBEBE",
  "10" = "#08519C",
  "11" = "#1F5A8A",
  "12" = "#969696",
  "13" = "#4FAE91",
  "14" = "#6B9DCA",
  "15" = "#FF7F00",
  "16" = "#83CBB3"
)

## Ligand expression clusters----

exp_cluster_colors <- c(
  "0"  = "#66C2A5",
  "1"  = "#377EB8",
  "2"  = "#A6DDBA",
  "3"  = "#2CA58D",
  "4"  = "#1B9E77",
  "5"  = "#6A3D9A",
  "6"  = "#9ECAE1",
  "7"  = "#BDBDBD",
  "8"  = "#E69524",
  "9"  = "#D8C91B",
  "10" = "#FB6A4A",
  "11" = "#CB181D",
  "12" = "#F781BF",
  "13" = "#08519C",
  "14" = "#80CDC1",
  "15" = "#4292C6"
)

## Sankey annotation colors----

annotation_sankey_colors <- c(
  "AGM" = "#B98A72",
  "Brain" = "#7899B8",
  "Branchial arch" = "#DCA18B",
  "Cavity" = "#C2C2C2",
  "Connective tissue" = "#D8D27A",
  "Dermomyotome" = "#D9A0C6",
  "Heart" = "#C86F6A",
  "Liver" = "#D99B5F",
  "Mesenchyme" = "#7FAF7B",
  "Neural crest" = "#84B6A6",
  "Notochord" = "#9A7FA5",
  "Sclerotome" = "#9AA4BF"
)

## Sankey CCC cluster colors----

ccc_sankey_colors <- c(
  "0"  = "#7899B8",
  "1"  = "#7FA4B8",
  "2"  = "#D9A0C6",
  "3"  = "#84B6A6",
  "4"  = "#C86F6A",
  "5"  = "#9AA4BF",
  "6"  = "#CFC979",
  "7"  = "#D19B89",
  "8"  = "#8C79A5",
  "9"  = "#C2C2C2",
  "10" = "#6689A8",
  "11" = "#5F7F99",
  "12" = "#AFAFAF",
  "13" = "#79A998",
  "14" = "#8CAAC5",
  "15" = "#D99B5F",
  "16" = "#9BC2B4"
)

## Heatmap----
heatmap_rb <- colorRampPalette(
  c(
    "#6E86C2",
    "#AFC3E8",
    "#F2F2F2",
    "#E39B9B",
    "#B85C5C"
  )
)(100)

## Sender, diffusion and receiver----
sender_colors <- colorRampPalette(
  c("grey90", "#0054A6")
)(100)

diffusion_colors <- colorRampPalette(
  c("grey90", "#7FA79F")
)(100)

receiver_colors <- colorRampPalette(
  c("grey90", "#7A00A8")
)(100)

pairwise_edge_colors <- colorRampPalette(
  c("grey90", "#A65628")
)(100)

# Create directories----

dir_list <- c(
  intermediate_dir,
  benchmark_intermediate_dir,
  moran_intermediate_dir,
  ccc_intermediate_dir,
  pairwise_intermediate_dir,
  main_figure_dir,
  supp_figure_dir,
  table_dir,
  log_dir
)

invisible(
  lapply(
    dir_list,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

# Set seed----

set.seed(random_seed)

library(dplyr)
library(ggplot2)

# Utility functions----

# Dual-gene 3D plot----
plot_dual_gene_3d <- function(
    coords,
    gene1,
    gene2,
    gene_name1,
    gene_name2,
    scale_factor = 1
) {
  
  plot_df <- data.frame(
    cell = coords$cell,
    x = -coords$x,
    y = coords$y,
    z1 = gene1 * scale_factor,
    z2 = -gene2 * scale_factor
  )
  
  plot_df$alpha1 <- scales::rescale(
    abs(plot_df$z1),
    to = c(0.1, 0.7)
  )
  
  plot_df$alpha2 <- scales::rescale(
    abs(plot_df$z2),
    to = c(0.1, 0.7)
  )
  
  colorscale_up <- list(
    c(0, "grey95"),
    c(1, "#DE2D26")
  )
  
  colorscale_down <- list(
    c(0, "#08519C"),
    c(1, "grey95")
  )
  
  x_range <- range(plot_df$x)
  y_range <- range(plot_df$y)
  extend_ratio <- 0.1
  
  x_min <- x_range[1] - diff(x_range) * extend_ratio
  x_max <- x_range[2] + diff(x_range) * extend_ratio
  y_min <- y_range[1] - diff(y_range) * extend_ratio
  y_max <- y_range[2] + diff(y_range) * extend_ratio
  
  line_df1 <- data.frame(
    x = seq(x_min, x_max, length.out = 200),
    y = seq(y_max, y_min, length.out = 200),
    z = 0
  )
  
  line_df2 <- data.frame(
    x = seq(x_min, x_max, length.out = 200),
    y = seq(y_min, y_max, length.out = 200),
    z = 0
  )
  
  p <- plotly::plot_ly(plot_df) %>%
    plotly::add_markers(
      x = ~x,
      y = ~y,
      z = ~z1,
      marker = list(
        size = 2,
        color = ~z1,
        colorscale = colorscale_up,
        opacity = ~alpha1
      ),
      name = gene_name1
    ) %>%
    plotly::add_markers(
      x = ~x,
      y = ~y,
      z = ~z2,
      marker = list(
        size = 2,
        color = ~z2,
        colorscale = colorscale_down,
        opacity = ~alpha2
      ),
      name = gene_name2
    ) %>%
    plotly::add_trace(
      data = line_df1,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "lines",
      line = list(
        color = "black",
        width = 3
      ),
      name = ""
    ) %>%
    plotly::add_trace(
      data = line_df2,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "lines",
      line = list(
        color = "grey",
        width = 3
      ),
      name = ""
    ) %>%
    plotly::layout(
      scene = list(
        xaxis = list(
          title = "",
          showticklabels = FALSE,
          showgrid = FALSE,
          zeroline = FALSE
        ),
        yaxis = list(
          title = "",
          showticklabels = FALSE,
          showgrid = FALSE,
          zeroline = FALSE
        ),
        zaxis = list(
          title = "",
          showticklabels = FALSE,
          showgrid = FALSE,
          zeroline = FALSE
        )
      ),
      title = paste0(
        gene_name1,
        " vs ",
        gene_name2,
        " spatial 3D score"
      ),
      legend = list(
        x = 0.8,
        y = 0.9
      )
    ) %>%
    plotly::config(
      edits = list(
        annotationPosition = TRUE,
        annotationTail = TRUE,
        annotationText = TRUE
      ),
      toImageButtonOptions = list(
        format = "svg"
      )
    )
  
  return(
    list(
      plot = p,
      data = plot_df
    )
  )
}

# Bivariate Moran's I----
calculate_bivariate_moran <- function(
    x,
    y,
    nb,
    wt,
    nsim = 999,
    seed = 1234
) {
  
  if (any(!is.finite(x))) {
    stop("Non-finite values found in x.")
  }
  
  if (any(!is.finite(y))) {
    stop("Non-finite values found in y.")
  }
  
  set.seed(seed)
  
  result <- sfdep::global_moran_bv(
    x = x,
    y = y,
    nb = nb,
    wt = wt,
    nsim = nsim,
    scale = TRUE
  )
  
  p_value <- (
    sum(
      abs(result$t) >= abs(result$t0)
    ) + 1
  ) / (
    length(result$t) + 1
  )
  
  return(
    data.frame(
      Moran_I = as.numeric(result$t0),
      p_value = p_value
    )
  )
}

# LiDAR spatial score plot----
plot_lidar_spatial <- function(
    seu,
    lidardata,
    ligand,
    point_size = 0.3,
    low_color = "grey95",
    high_color = "#2166AC"
) {
  
  coords <- Seurat::GetTissueCoordinates(seu)
  
  coords <- data.frame(
    cell = rownames(coords),
    x = coords[, 1],
    y = coords[, 2],
    stringsAsFactors = FALSE
  )
  
  score_mat <- lidardata@Lidarscore@aggregated_score
  
  if (!ligand %in% colnames(score_mat)) {
    stop(
      ligand,
      " is not found in aggregated_score."
    )
  }
  
  lidar_score <- score_mat[, ligand]
  
  if (is.null(names(lidar_score))) {
    names(lidar_score) <- rownames(score_mat)
  }
  
  common_cells <- intersect(
    coords$cell,
    names(lidar_score)
  )
  
  if (length(common_cells) == 0) {
    stop(
      "No matched spots between Seurat object and LiDAR score."
    )
  }
  
  plot_df <- coords %>%
    dplyr::filter(
      cell %in% common_cells
    ) %>%
    dplyr::mutate(
      score = lidar_score[
        match(
          cell,
          names(lidar_score)
        )
      ]
    )
  
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = x,
      y = y,
      color = score
    )
  ) +
    ggrastr::geom_point_rast(
      size = point_size,
      raster.dpi = 600
    ) +
    ggplot2::scale_color_gradient(
      low = low_color,
      high = high_color,
      na.value = "grey90"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::scale_y_reverse() +
    ggplot2::labs(
      title = paste0(
        ligand,
        " LiDAR score"
      ),
      color = "LiDAR score"
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold"
      ),
      legend.position = "right"
    )
  
  return(
    list(
      plot = p,
      data = plot_df
    )
  )
}

# GO enrichment----
run_go_enrichment <- function(
    gene_symbol_vector,
    moran_df = NULL,
    ont = "BP",
    p_cutoff = 0.05,
    q_cutoff = 0.2
) {
  
  gene_id <- clusterProfiler::bitr(
    gene_symbol_vector,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  if (nrow(gene_id) == 0) {
    return(NULL)
  }
  
  ego <- clusterProfiler::enrichGO(
    gene = gene_id$ENTREZID,
    OrgDb = org.Mm.eg.db,
    ont = ont,
    pAdjustMethod = "fdr",
    pvalueCutoff = p_cutoff,
    qvalueCutoff = q_cutoff,
    readable = TRUE
  )
  
  if (
    is.null(ego) ||
    nrow(ego@result) == 0
  ) {
    return(NULL)
  }
  
  result_df <- ego@result
  
  if (is.null(moran_df)) {
    return(result_df)
  }
  
  result_long <- result_df %>%
    tidyr::separate_rows(
      geneID,
      sep = "/"
    )
  
  merged_df <- result_long %>%
    dplyr::left_join(
      moran_df,
      by = c("geneID" = "ligand")
    )
  
  go_moran_summary <- merged_df %>%
    dplyr::mutate(
      GeneRatio_num = vapply(
        GeneRatio,
        function(x) {
          parts <- strsplit(
            x,
            "/",
            fixed = TRUE
          )[[1]]
          
          as.numeric(parts[1]) /
            as.numeric(parts[2])
        },
        numeric(1)
      )
    ) %>%
    dplyr::group_by(
      ID,
      Description
    ) %>%
    dplyr::summarise(
      mean_moranI = mean(
        Moran_I,
        na.rm = TRUE
      ),
      GeneRatio = dplyr::first(
        GeneRatio_num
      ),
      qvalue = dplyr::first(
        qvalue
      ),
      .groups = "drop"
    )
  
  return(go_moran_summary)
}

# GO Moran plot----
plot_go_moran <- function(
    go_df,
    label_n = 4,
    show_labels = TRUE
) {
  
  if (is.null(go_df) || nrow(go_df) == 0) {
    stop("GO result is empty.")
  }
  
  top_label <- go_df %>%
    dplyr::arrange(qvalue) %>%
    dplyr::slice_head(
      n = label_n
    )
  
  go_df <- go_df %>%
    dplyr::arrange(qvalue) %>%
    dplyr::slice_head(n = 20)
  
  p <- ggplot2::ggplot(
    go_df,
    ggplot2::aes(
      x = mean_moranI,
      y = -log10(qvalue),
      size = GeneRatio,
      color = -log10(qvalue)
    )
  ) +
    ggplot2::geom_point(
      alpha = 0.4
    ) +
    ggplot2::scale_color_gradient2(
      low = "#798FC7",
      mid = "white",
      high = "#BB6262",
      midpoint = 9.5
    ) +
    ggplot2::scale_size(
      range = c(1, 10),
      labels = scales::label_number(accuracy = 0.01)
    ) +
    ggplot2::scale_x_continuous(labels = scales::label_number(accuracy = 0.01)) +
    theme_Lidar1() +
    ggplot2::labs(
      x = "Mean Moran's I",
      y = "-log10(q-value)",
      color = "-log10(q-value)",
      size = "Gene ratio"
    )
  
  if (show_labels) {
    p <- p +
      ggrepel::geom_text_repel(
        data = top_label,
        ggplot2::aes(
          label = Description
        ),
        size = 4,
        max.overlaps = Inf,
        box.padding = 2,
        point.padding = 0.3
      )
  }
  
  return(p)
}

# Spatial score plot----
plot_spatial_score <- function(
    plot_df,
    score_col,
    title,
    palette_colors,
    point_size = 0.5
) {
  
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = x,
      y = y,
      color = .data[[score_col]]
    )
  ) +
    ggrastr::geom_point_rast(
      size = point_size,
      raster.dpi = 600
    ) +
    ggplot2::scale_color_gradientn(
      colors = palette_colors
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title,
      color = NULL
    ) +
    ggplot2::theme_void(
      base_size = 10
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10,
        face = "bold"
      ),
      legend.position = "right"
    )
  
  return(p)
}

# Prepare pairwise communication edges----
prepare_pairwise_edges <- function(
    comm_mat,
    cell_position,
    top_n = 200
) {
  
  if (length(dim(comm_mat)) != 2L || is.null(rownames(comm_mat)) || is.null(colnames(comm_mat))) {
    stop("Pairwise score must be a named matrix.")
  }
  if (anyDuplicated(rownames(comm_mat)) || anyDuplicated(colnames(comm_mat)) ||
      anyDuplicated(cell_position$cell)) {
    stop("Duplicated cell IDs in pairwise score or coordinates.")
  }
  if (!inherits(comm_mat, "sparseMatrix")) {
    comm_mat <- Matrix::Matrix(as.matrix(comm_mat), sparse = TRUE)
  }
  comm_summary <- summary(comm_mat)
  if (!all(c("i", "j", "x") %in% names(comm_summary))) {
    stop("Pairwise matrix must contain numeric communication scores.")
  }
  if (any(!is.finite(comm_summary$x))) stop("Non-finite pairwise scores.")
  
  comm_df <- data.frame(
    sender = rownames(comm_mat)[comm_summary$i],
    receiver = colnames(comm_mat)[comm_summary$j],
    value = comm_summary$x
  )
  
  top_edges <- comm_df %>%
    dplyr::slice_max(
      order_by = value,
      n = top_n,
      with_ties = FALSE
    ) %>%
    dplyr::left_join(
      cell_position,
      by = c(
        "sender" = "cell"
      )
    ) %>%
    dplyr::rename(
      x_sender = x,
      y_sender = y
    ) %>%
    dplyr::left_join(
      cell_position,
      by = c(
        "receiver" = "cell"
      )
    ) %>%
    dplyr::rename(
      x_receiver = x,
      y_receiver = y
    )
  
  if (any(!is.finite(as.matrix(top_edges[, c("x_sender", "y_sender", "x_receiver", "y_receiver")])))) {
    stop("Pairwise edges could not be matched to spatial coordinates.")
  }
  return(top_edges)
}

# Match annotation by cell----
match_annotation <- function(
    cells,
    seu,
    annotation_col = "annotation"
) {
  
  annotation_df <- data.frame(
    cell = Seurat::Cells(seu),
    annotation = seu[[annotation_col]][, 1],
    stringsAsFactors = FALSE
  )
  
  result <- data.frame(
    cell = cells,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::left_join(
      annotation_df,
      by = "cell"
    )
  
  return(result)
}

# Align precomputed method scores to the coordinate order.
align_benchmark_scores <- function(score, cells, method) {
  if (anyNA(cells) || anyDuplicated(cells)) stop("Invalid coordinate cell IDs.")
  explicit_ids <- if (is.data.frame(score)) .row_names_info(score, 1L) > 0L else !is.null(rownames(score))
  score <- if (inherits(score, "Matrix")) as.data.frame(as.matrix(score), check.names=FALSE) else as.data.frame(score, check.names = FALSE)
  if (nrow(score) != length(cells)) stop(method, ": score row count differs from coordinate count.")
  index_values <- function(v) {
    identical(v, as.character(seq_len(nrow(score)))) ||
      identical(v, as.character(seq_len(nrow(score)) - 1L))
  }
  ids <- rownames(score)
  if (explicit_ids && !is.null(ids) && !anyDuplicated(ids) && setequal(ids, cells)) {
    return(score[cells, , drop = FALSE])
  }
  # Prefer a complete ID match, including unnamed CSV index columns.
  for (j in seq_along(score)) {
    v <- as.character(score[[j]])
    if (!anyNA(v) && !anyDuplicated(v) && setequal(v, cells)) {
      rownames(score) <- v
      return(score[cells, , drop = FALSE])
    }
  }
  if (!is.null(ids) && !index_values(ids)) {
    stop(method, ": row names do not match coordinate IDs.")
  }
  candidates <- which(tolower(names(score)) %in%
    c("cell", "barcode", "spot_id", "spot", "cell_id", "id", "x", "", "unnamed: 0", "barcode_sample", "obs_names"))
  for (j in candidates) {
    v <- as.character(score[[j]])
    nm <- names(score)[j]
    if (tolower(nm) %in% c("x", "", "unnamed: 0") && index_values(v)) next
    stop(method, ": ID column ", nm, " does not match coordinate IDs.")
  }
  stop(method, ": no identifiable spot IDs.")
}

# Validate and return a required numeric score column.
get_score_column <- function(score, column, method) {
  if (!column %in% colnames(score)) stop(method, ": missing score column ", column)
  value <- score[, column]
  if (!is.numeric(value) || any(!is.finite(value))) stop(method, ": invalid scores in ", column)
  value
}

# Canonical source tables and output paths.
plot_dir <- file.path(project_dir, "Plot")
prior_dir <- path.expand(Sys.getenv("ME_PRIOR_DIR", file.path(project_dir, "..", "NicheNet_prior")))
raw_dir <- file.path(project_dir, "data", "Rawdata")
write_table <- function(x, module, name) {
  d <- file.path(result_dir, module); dir.create(d, recursive=TRUE, showWarnings=FALSE)
  write.csv(x, file.path(d,name), row.names=FALSE)
}
read_table <- function(module,name) read.csv(file.path(result_dir,module,name), check.names=FALSE)
fit_table <- function(x) {
  z <- x@Diffusion@ligand_diff
  if (!"r" %in% names(z)) z$r <- z$coupling
  stopifnot(all(c("Ligand","r","p.value") %in% names(z)))
  z
}
