# Visualize precomputed CellPhoneDB IL1B interactions in original and distance-defined groups.

library(ggplot2)
library(stringr)
library(patchwork)
library(dplyr)
library(qs)

output_dir <- "HumanST/4_Clusterlevel/Plot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read the precomputed CellPhoneDB results for both annotations.
if (!all(dir.exists(file.path("HumanST/4_Clusterlevel", c("result251014", "result251014fib2"))))) {
  stop("Both precomputed CellPhoneDB result directories are required.")
}

# Read CellPhoneDB output and organize results----
resultname = "HumanST/4_Clusterlevel/result251014" # for p_fib1

read_cpdb_tables <- function(directory) {
  filenames <- list.files(directory)
  table_types <- sub("^[^_]+_[^_]+_(.*)_(?:[^_]+_[^_]+_[^_]+_[^_]+)$", "\\1", filenames, perl = TRUE)
  keys <- c("pvalues", "means")
  paths <- vapply(keys, function(key) {
    hits <- filenames[table_types == key]
    if (length(hits) != 1L) stop(directory, ": expected one ", key, " table.")
    file.path(directory, hits)
  }, character(1))
  lapply(paths, read.delim, check.names = FALSE)
}
cpdb_list_fib1 <- read_cpdb_tables(resultname)

# Filter for IL1B - IL1 receptor interaction----
cpdb_list_fib1$pvalues <- cpdb_list_fib1$pvalues %>%
  filter(gene_a == "IL1B" & partner_b == "complex:IL1_receptor")

cpdb_list_fib1$means <- cpdb_list_fib1$means %>%
  filter(gene_a == "IL1B" & partner_b == "complex:IL1_receptor")

# CellPhoneDB Dotplot function----
cellphoneDB_Dotplot <- function(pvals.data,
                                means.data,
                                target.cells_1,
                                target.cells_2 = NA,
                                gene_a = NA,
                                gene_b = NA,
                                p.cutoff = 0.05,
                                p_highlight = 0.01,
                                xlab = NULL,
                                ylab = NULL,
                                title = NULL,
                                ...) {
  # Select actual cell-pair columns, not interaction metadata.
  pairs <- intersect(grep("|", names(pvals.data), fixed = TRUE, value = TRUE), names(means.data))
  match_cells <- function(target) {
    Reduce(`|`, lapply(target, function(x) grepl(x, pairs, fixed = TRUE)))
  }
  keep <- match_cells(target.cells_1)
  if (!is.na(target.cells_2[1])) keep <- keep & match_cells(target.cells_2)
  pairs <- pairs[keep]
  stopifnot(length(pairs) > 0)
  keys <- c("id_cp_interaction", "gene_a", "gene_b")
  stopifnot(!anyDuplicated(pvals.data$id_cp_interaction), !anyDuplicated(means.data$id_cp_interaction))
  # With a cutoff of 1, display all positive-mean interactions, including p = 1.
  keep_rows <- apply(pvals.data[, pairs, drop = FALSE], 1, function(x) any(if (p.cutoff == 1) x <= 1 else x < p.cutoff, na.rm = TRUE))
  pvalsdf <- pvals.data[keep_rows, c(keys, pairs), drop = FALSE] %>%
    tidyr::pivot_longer(cols = all_of(pairs), names_to = "Celltypes", values_to = "pvals") %>%
    mutate(interacting_pair = ifelse(is.na(gene_b) | gene_b == "" | gene_b == "NULL",
                                    gene_a, paste0(gene_a, "_", gene_b)))
  meansdf <- means.data[, c("id_cp_interaction", pairs), drop = FALSE] %>%
    tidyr::pivot_longer(cols = all_of(pairs), names_to = "Celltypes", values_to = "means")
  pldf <- inner_join(pvalsdf, meansdf, by = c("id_cp_interaction", "Celltypes"))

  # Filter for selected ligands----
  if (!is.na(gene_a[1])) {
    gene_a.df <- str_split(pldf$interacting_pair, "_", simplify = TRUE)[, 1]
    pldf <- pldf[gene_a.df %in% gene_a, ]
  }

  if (!is.na(gene_b[1])) {
    gene_b.df <- str_split(pldf$interacting_pair, "_", simplify = TRUE)[, 2]
    pldf <- pldf[gene_b.df %in% gene_b, ]
  }

  # Prepare data for plotting----
  pldf <- pldf %>%
    filter(means > 0) %>%
    mutate(
      Celltypes = factor(Celltypes, levels = sort(unique(as.character(Celltypes)))),
      interacting_pair = factor(interacting_pair, levels = sort(unique(interacting_pair))),
      alpha_value = ifelse(pvals < p_highlight, 1, 0.5)
    )

  # Draw dot plot----
  pcc <- ggplot(pldf, aes(Celltypes, interacting_pair)) +
    geom_point(
      aes(color = means, size = -log10(pvals + 1e-4)),
      alpha = 0.8,
      stroke = 0
    ) +
    geom_point(
      data = subset(pldf, pvals < p_highlight),
      aes(size = -log10(pvals + 1e-4)),
      shape = 21,
      fill = NA,
      color = "#8C0E51",
      stroke = 1.2
    ) +
    scale_size_continuous(range = c(5, 10), name = "-log10(pvals)") +
    scale_color_gradient2(
      high = "#BC6161",
      mid = "grey95",
      low = "#7C94C9",
      midpoint = 0.04,
      name = "Means"
    ) +
    labs(y = ylab, x = xlab, title = title) +
    theme_Lidar1(x_text_angle = TRUE, legend_position = "right")+
    theme(panel.grid.major = element_line(color = "grey95"))

  return(pcc)
}

# Plot CellPhoneDB interaction dotplot (IL1B)----
p_fib1 = cellphoneDB_Dotplot(
  pvals.data = cpdb_list_fib1$pvalues,
  means.data = cpdb_list_fib1$means,
  target.cells_1 = "Myeloid",
  target.cells_2 = NA,
  gene_a = "IL1B",
  gene_b = NA,
  p.cutoff = 1,
  xlab = NULL,
  ylab = NULL,
  title = NULL,
  p_highlight = 0.05
)

# Combine plots----
p_fib1


# Read in result in fib 2 group----
resultname = "HumanST/4_Clusterlevel/result251014fib2" # for p_fib2
cpdb_list_fib2 <- read_cpdb_tables(resultname)

# Filter for IL1B - IL1 receptor interaction----
cpdb_list_fib2$pvalues <- cpdb_list_fib2$pvalues %>%
  filter(gene_a == "IL1B" & partner_b == "complex:IL1_receptor")

cpdb_list_fib2$means <- cpdb_list_fib2$means %>%
  filter(gene_a == "IL1B" & partner_b == "complex:IL1_receptor")

# Rename columns for new cell type labels----
replacements <- c("Proximal_Fib" = "Fib_Proximal",
                  "Distal_Fib" = "Fib_Distal")


# Plot CellPhoneDB interaction dotplot (IL1B)----
p_fib2 = cellphoneDB_Dotplot(
  pvals.data = cpdb_list_fib2$pvalues,
  means.data = cpdb_list_fib2$means,
  target.cells_1 = "Myeloid",
  target.cells_2 = NA,
  gene_a = "IL1B",
  gene_b = NA,
  p.cutoff = 1,
  xlab = NULL,
  ylab = NULL,
  title = NULL,
  p_highlight = 0.05

)

# Combine plots----
p_combined <- p_fib1 / p_fib2
ggsave(file.path(output_dir,"Dotplot_fib1_fib2.pdf"), plot = p_combined, width = 12, height = 6)
qsave(cpdb_list_fib1, file.path(output_dir,"cpdb_list_fib1.qs"))
qsave(cpdb_list_fib2, file.path(output_dir,"cpdb_list_fib2.qs"))

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanST_07_CellPhoneDB_sessionInfo.txt"))
