# Visualize precomputed Bmp10 sender, exposure, receiver and pairwise communication scores.

library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(plotly)
library(ggrastr)

# Output directory----

figure_dir <- file.path(main_figure_dir, "sender_receiver")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Load data----

benchmark_data <- readRDS(file.path(benchmark_intermediate_dir, "benchmark_data.rds"))

seu_anno <- benchmark_data$seu
lidardata <- benchmark_data$lidardata

# Check ligand----

ligand_i <- pairwise_ligand

if (!ligand_i %in% rownames(lidardata@Lidarscore@sender_score)) {
  stop(ligand_i, " is missing from sender score.")
}

if (!ligand_i %in% rownames(lidardata@Lidarscore@receiver_score)) {
  stop(ligand_i, " is missing from receiver score.")
}

# Read the precomputed pairwise LiDAR score (no score calculation).
comm_mat <- lidardata@Lidarscore@pairwise_score[[ligand_i]]
if (is.null(comm_mat) && file.exists(pairwise_score_file)) {
  comm_mat <- readRDS(pairwise_score_file)
}
if (is.null(comm_mat)) {
  stop("Precomputed pairwise score missing for ", ligand_i,
       ". Supply it in lidardata or as ", pairwise_score_file)
}

# Get ligand diffusion----

ligand_diffusion <- get_ligand_conc(
  lidardata,
  ligand_list = ligand_i
)

# Prepare cell positions----

cell_position <- get_cell_positions(lidardata)

required_position_cols <- c("cell", "x", "y")
missing_cols <- setdiff(required_position_cols, colnames(cell_position))

if (length(missing_cols) > 0) {
  stop("Cell position table is missing columns: ", paste(missing_cols, collapse = ", "))
}

cell_position$y <- -cell_position$y

# Match scores by cell----

sender_score <- lidardata@Lidarscore@sender_score[ligand_i, ]
receiver_score <- lidardata@Lidarscore@receiver_score[ligand_i, ]

if (is.null(names(sender_score))) {
  names(sender_score) <- colnames(lidardata@Lidarscore@sender_score)
}

if (is.null(names(receiver_score))) {
  names(receiver_score) <- colnames(lidardata@Lidarscore@receiver_score)
}

if (is.null(rownames(ligand_diffusion))) stop("Missing cell IDs in ligand diffusion.")
diffusion_score <- ligand_diffusion[, 1]
names(diffusion_score) <- rownames(ligand_diffusion)
for (ids in list(cell_position$cell, names(sender_score), names(receiver_score), names(diffusion_score))) {
  stopifnot(!is.null(ids), !anyNA(ids), !anyDuplicated(ids), setequal(ids, cell_position$cell))
}

cell_position$sender_score <- sender_score[match(cell_position$cell, names(sender_score))]
cell_position$receiver_score <- receiver_score[match(cell_position$cell, names(receiver_score))]
cell_position$diffusion <- diffusion_score[match(cell_position$cell, names(diffusion_score))]

if (anyNA(cell_position$sender_score)) {
  stop("Failed to match sender score to cell positions.")
}

if (anyNA(cell_position$receiver_score)) {
  stop("Failed to match receiver score to cell positions.")
}

if (anyNA(cell_position$diffusion)) {
  stop("Failed to match diffusion score to cell positions.")
}

# Prepare top pairwise edges----

top_edges <- prepare_pairwise_edges(
  comm_mat = comm_mat,
  cell_position = cell_position,
  top_n = pairwise_top_n
)

if (nrow(top_edges) == 0) {
  stop("No pairwise communication edges were identified.")
}

# Save pairwise intermediate data----

pairwise_result <- list(
  ligand = ligand_i,
  pairwise_score = comm_mat,
  cell_position = cell_position,
  top_edges = top_edges
)

saveRDS(
  pairwise_result,
  file.path(pairwise_intermediate_dir, paste0(ligand_i, "_pairwise_result.rds"))
)

# Plot sender, diffusion and receiver----

p_sender <- plot_spatial_score(
  plot_df = cell_position,
  score_col = "sender_score",
  title = paste0(ligand_i, " sender score"),
  palette_colors = sender_colors
)

p_diffusion <- plot_spatial_score(
  plot_df = cell_position,
  score_col = "diffusion",
  title = paste0(ligand_i, " diffusion"),
  palette_colors = diffusion_colors
)

p_receiver <- plot_spatial_score(
  plot_df = cell_position,
  score_col = "receiver_score",
  title = paste0(ligand_i, " receiver score"),
  palette_colors = receiver_colors
)

p_components <- p_sender + p_diffusion + p_receiver + plot_layout(ncol = 2)

ggsave(
  file.path(figure_dir, paste0(ligand_i, "_sender_diffusion_receiver.pdf")),
  p_components,
  width = 9,
  height = 9
)

# Save component source data----

component_sourcedata <- cell_position %>%
  select(cell, x, y, sender_score, diffusion, receiver_score)

write.csv(
  component_sourcedata,
  file.path(figure_dir, paste0(ligand_i, "_sender_diffusion_receiver_sourcedata.csv")),
  row.names = FALSE
)

# Prepare 3D point colors----

sender_cols <- sender_colors
receiver_cols <- receiver_colors
diffusion_cols <- diffusion_colors

sender_break <- cut(
  cell_position$sender_score,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

receiver_break <- cut(
  cell_position$receiver_score,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

diffusion_break <- cut(
  cell_position$diffusion,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

points3d <- cell_position %>%
  mutate(
    sender_color = sender_cols[sender_break],
    diffusion_color = diffusion_cols[diffusion_break],
    receiver_color = receiver_cols[receiver_break]
  )

# Prepare 3D edge colors----

edge_break <- cut(
  top_edges$value,
  breaks = 100,
  include.lowest = TRUE,
  labels = FALSE
)

edge_colors <- pairwise_edge_colors[edge_break]

lines3d <- data.frame(
  x = as.vector(rbind(top_edges$x_sender, top_edges$x_receiver, NA)),
  y = as.vector(rbind(top_edges$y_sender, top_edges$y_receiver, NA)),
  z = as.vector(rbind(rep(100, nrow(top_edges)), rep(0, nrow(top_edges)), NA)),
  color = rep(edge_colors, each = 3)
)

# Plot 3D sender-receiver communication----

fig <- plot_ly()

fig <- fig %>%
  add_trace(
    data = points3d,
    x = ~x,
    y = ~y,
    z = rep(100, nrow(points3d)),
    type = "scatter3d",
    mode = "markers",
    marker = list(color = ~sender_color, size = 2, opacity = 0.6),
    name = "Sender"
  ) %>%
  add_trace(
    data = points3d,
    x = ~x,
    y = ~y,
    z = rep(60, nrow(points3d)),
    type = "scatter3d",
    mode = "markers",
    marker = list(color = ~diffusion_color, size = 2, opacity = 0.6),
    name = "Diffusion"
  ) %>%
  add_trace(
    data = points3d,
    x = ~x,
    y = ~y,
    z = rep(0, nrow(points3d)),
    type = "scatter3d",
    mode = "markers",
    marker = list(color = ~receiver_color, size = 2, opacity = 0.6),
    name = "Receiver"
  ) %>%
  add_trace(
    data = lines3d,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "lines",
    line = list(width = 3, color = ~color),
    showlegend = FALSE
  ) %>%
  layout(
    scene = list(
      xaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
      yaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
      zaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE),
      camera = list(eye = list(x = -1.8, y = 0.5, z = 1.05))
    )
  ) %>%
  config(
    edits = list(
      annotationPosition = TRUE,
      annotationTail = TRUE,
      annotationText = TRUE
    ),
    toImageButtonOptions = list(format = "svg")
  )

# Export pairwise communication color bar----

stopifnot(length(pairwise_edge_colors) >= 100)

edge_range <- range(top_edges$value, na.rm = TRUE)

# Match the 100 equal-width intervals used by cut()
edge_legend_df <- data.frame(
  ymin = head(seq(edge_range[1], edge_range[2], length.out = 101), -1),
  ymax = tail(seq(edge_range[1], edge_range[2], length.out = 101), -1),
  fill = pairwise_edge_colors[seq_len(100)]
)

edge_ticks <- pretty(edge_range, n = 4)
edge_ticks <- edge_ticks[
  edge_ticks >= edge_range[1] &
    edge_ticks <= edge_range[2]
]

p_edge_colorbar <- ggplot(edge_legend_df) +
  geom_rect(
    aes(
      xmin = 0,
      xmax = 1,
      ymin = ymin,
      ymax = ymax,
      fill = fill
    ),
    color = NA
  ) +
  scale_fill_identity() +
  scale_y_continuous(
    position = "right",
    breaks = edge_ticks,
    labels = scales::label_number(),
    expand = expansion(mult = 0)
  ) +
  scale_x_continuous(expand = expansion(mult = 0)) +
  labs(
    title = "Pairwise\ncommunication score",
    x = NULL,
    y = NULL
  ) +
  theme_void(base_size = 10) +
  theme(
    axis.text.y = element_text(
      color = "black",
      margin = margin(l = 8)
    ),
    axis.ticks.y = element_line(color = "black", linewidth = 0.3),
    axis.ticks.length = grid::unit(2, "pt"),
    plot.title = element_text(size = 10, hjust = 0),
    plot.margin = margin(5, 8, 5, 5)
  )

ggsave(
  file.path(figure_dir, paste0(ligand_i, "_pairwise_colorbar.pdf")),
  p_edge_colorbar,
  width = 1,
  height = 3
)
# Export 3D plot----

html_file <- file.path(figure_dir, paste0(ligand_i, "_sender_receiver_3D.html"))

htmlwidgets::saveWidget(fig, html_file, selfcontained = TRUE)

# Save 3D source data----

point_sourcedata <- points3d %>%
  select(cell, x, y, sender_score, diffusion, receiver_score)

write.csv(
  point_sourcedata,
  file.path(figure_dir, paste0(ligand_i, "_sender_receiver_3D_points_sourcedata.csv")),
  row.names = FALSE
)

edge_sourcedata <- top_edges %>%
  select(sender, receiver, value, x_sender, y_sender, x_receiver, y_receiver)

write.csv(
  edge_sourcedata,
  file.path(figure_dir, paste0(ligand_i, "_sender_receiver_3D_edges_sourcedata.csv")),
  row.names = FALSE
)

# Save necessary tables----

write.csv(
  edge_sourcedata,
  file.path(table_dir, paste0(ligand_i, "_top_pairwise_edges.csv")),
  row.names = FALSE
)

# Session information----

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "07_sender_receiver_visualization_sessionInfo.txt")
)
