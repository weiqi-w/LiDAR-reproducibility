# Shared helpers for HumanTonsil reproducibility. Run from the module root.
suppressPackageStartupMessages({
  library(LiDAR)
  library(dplyr)
  library(ggplot2)
})
for (d in c("data","data_intermediate","Plotdata","Plot","logs")) dir.create(d, recursive = TRUE, showWarnings = FALSE)
raw_dir <- Sys.getenv("HT_RAW_DIR", "data/Rawdata")
preprocessed_path <- "data_intermediate/HumanTonsil_anno.qs"
fit_path <- function(bin, n_bins) file.path("data_intermediate", sprintf("lidardata_bin%s_thres%s.qs", bin, n_bins))
fit_csv_path <- function(bin, n_bins) file.path("Plotdata", sprintf("decay_bin%s_thres%s.csv", bin, n_bins))
range_settings <- data.frame(bin = 10L, n_bins = c(10L,30L,50L,70L,90L,100L))
bin_settings <- data.frame(bin = c(10L,20L,30L,40L,50L), n_bins = c(50L,25L,16L,12L,10L))
all_settings <- unique(rbind(range_settings, bin_settings))
require_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing input(s): ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(paths)
}
write_table <- function(x, name) write.csv(x, file.path("Plotdata", name), row.names = FALSE)
read_table <- function(name, fields = NULL) {
  path <- file.path("Plotdata", name)
  require_files(path)
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(fields %in% names(x))) stop("Missing fields in ", path, ": ", paste(setdiff(fields, names(x)), collapse = ", "))
  x
}
record_session <- function(script) writeLines(capture.output(sessionInfo()), file.path("logs", paste0(script, "_sessionInfo.txt")))
# Use the full fit table, not a significance-filtered getter; normalize naming only.
fit_table <- function(x) {
  tab <- as.data.frame(x@Diffusion@ligand_diff)
  if (!"r" %in% names(tab) && "coupling" %in% names(tab)) tab$r <- tab$coupling
  if (!"ki" %in% names(tab) && "kappa" %in% names(tab)) tab$ki <- tab$kappa
  stopifnot(all(c("Ligand", "ki", "n", "r", "p.value") %in% names(tab)),
            !anyNA(tab$Ligand), !anyDuplicated(tab$Ligand))
  tab
}
read_fit <- function(bin, n_bins) {
  p <- fit_path(bin, n_bins); require_files(p); qs::qread(p)
}
read_decay <- function(bin, n_bins) {
  p <- fit_csv_path(bin, n_bins)
  if (file.exists(p)) {
    tab <- read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
    stopifnot(all(c("Ligand","ki","n","r","p.value") %in% names(tab)), !anyDuplicated(tab$Ligand))
    return(tab)
  }
  fit_table(read_fit(bin,n_bins))
}
# Extract a vector by cell identity, never by an unverified row order.
cell_vector <- function(z, ids, label) {
  if (is.data.frame(z)) z <- as.matrix(z)
  if (is.matrix(z) || inherits(z, "Matrix")) {
    if (ncol(z) == 1L) { v <- as.numeric(z[,1]); names(v) <- rownames(z) }
    else if (nrow(z) == 1L) { v <- as.numeric(z[1,]); names(v) <- colnames(z) }
    else stop("Expected one feature: ", label)
  } else v <- z
  if (is.null(names(v)) || anyDuplicated(names(v)) || !setequal(names(v), ids)) stop("Cannot verify cell IDs for ", label)
  as.numeric(v[ids])
}
get_feature <- function(x, getter, ligand, ids) {
  if (!getter %in% getNamespaceExports("LiDAR")) stop("Installed LiDAR does not export ", getter, "; inspect the package accessor before proceeding.")
  cell_vector(getExportedValue("LiDAR", getter)(x, ligand_list = ligand), ids, paste(getter, ligand))
}
# Retain the supplied Hill-curve reconstruction convention for historical plots.
# Fraction of spatial units with detectable expression.
calc_pct <- function(exp) {
  pct <- rowSums(exp > 0) / ncol(exp)
  return(pct)
}

# Ligand diffusion analysis and plotting ----
# Filter ligands ----
filter_ligand_diff <- function(lidardata, gene_pct, core_pct,
                               secreted_ligand, membrane_ligand,
                               pct_threshold = 0.001, r_threshold = NULL,
                               r_n = NULL, p_threshold = 0.001) {
  ligand_diff <- fit_table(lidardata)
  stopifnot(!anyNA(gene_pct$gene), !anyDuplicated(gene_pct$gene),
            !anyNA(core_pct$gene), !anyDuplicated(core_pct$gene))

  ligand_diff <- ligand_diff %>%
    left_join(gene_pct, by = c("Ligand" = "gene")) %>%
    left_join(core_pct, by = c("Ligand" = "gene"))

  ligand_diff <- ligand_diff %>%
    mutate(Type = case_when(
      Ligand %in% secreted_ligand ~ "Secreted",
      Ligand %in% membrane_ligand ~ "Membrane",
      TRUE ~ ""
    )) %>%
    filter(Type != "", pct > pct_threshold, re_pct > pct_threshold, p.value < p_threshold)

  # Apply an optional coupling threshold.
  if (!is.null(r_threshold)) {
    ligand_diff <- ligand_diff %>%
      filter(r > r_threshold)
  }

  # Optionally retain the top-ranked ligands.
  if (!is.null(r_n)) {
    ligand_diff <- ligand_diff %>%
      arrange(desc(r)) %>%
      head(r_n)
  }
  return(ligand_diff)
}

# Reconstruct diffusion curves ----
analyze_ligand_diff <- function(df, bin, thres) {

  if (nrow(df) == 0L) {
    stop("No ligands passed the filtering criteria.")
  }
  all_curve <- list()

  for (i in seq_len(nrow(df))) {
    ligand <- df$Ligand[i]
    ki <- df$ki[i]
    n <- df$n[i]
    type <- df$Type[i]

    thres_adj <- thres + 1
    dist <- 0:((thres_adj - 1) * bin)

    # diffusion curve
    one_curve <- 1 / (1 + ((dist / ((thres_adj - 1) * bin)) / ki)^n)

    # normalize
    curve_norm <- ((one_curve - min(one_curve)) /
                          (max(one_curve) - min(one_curve)))

    plotdata <- data.frame(
      Ligand = ligand,
      Type = type,
      Distance = dist,
      Diffusion = curve_norm
    )

    all_curve[[i]] <- plotdata
  }

  curve_df <- bind_rows(all_curve)
  return(curve_df)
}


# Plot diffusion profiles ----
# curve plot
plot_curve <- function(curve_df) {
  ggplot(curve_df, aes(x = Distance, y = Diffusion,
                       color = Type, group = Ligand)) +
    geom_line(size = 1) +
    geom_point(size = 0.5) +
    theme_Lidar1(ratio = 2) +
    labs(title = "Ligand diffusion",
         x = "Distance", y = "Diffusion")
}

# Distribution at selected distance quantiles
plot_quantile_box <- function(df, n_bins = 10) {
  # Select observed distance values matching the quantile cut points (not intervals).
  quantiles <- quantile(df$Distance, probs = seq(0, 1, length.out = n_bins + 1))
  df_quantile <- df[df$Distance %in% quantiles, ]
  df_quantile$Quantile <- factor(round(df_quantile$Distance, 3))

  # Compute median per Quantile & Type
  df_median <- df_quantile %>%
    group_by(Quantile, Type) %>%
    summarise(med = median(Diffusion, na.rm = TRUE), .groups = "drop")

  # Plot
  ggplot(df_quantile, aes(x = Quantile, y = Diffusion, fill = Type)) +
    # Individual ligand values
    geom_point(size = 0.8, alpha = 0.3, color = "grey60", shape = 16, stroke = 0,
               position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8)) +

    # Distribution by ligand type
    geom_boxplot(width = 0.8,
                 position = position_dodge(width = 0.8),
                 outlier.shape = NA,
                 color = "grey80",
                 alpha = 0.3
    ) +

    # Connect type-specific medians
    geom_line(data = df_median, size = 1,
              aes(x = Quantile, y = med, color = Type, group = Type),
              position = position_dodge(width = 0.8)) +
    geom_point(data = df_median, size = 1.1,
               aes(x = Quantile, y = med, color = Type, group = Type),
               position = position_dodge(width = 0.8)) +

    theme_Lidar1() +
    scale_color_manual(values = c("Secreted" = "#1f78b4", "Membrane" = "#6a3d9a")) +
    scale_fill_manual(values = c("Secreted" = "#1f78b4", "Membrane" = "#6a3d9a")) +
    labs(x = "Distance (µm)", y = "Diffusion") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Optional boxplot of effective range
plot_min_distance <- function(curve_df, cutoff = 0.1) {
  df_min <- curve_df %>%
    filter(Diffusion < cutoff) %>%
    group_by(Ligand, Type) %>%
    summarise(MinDistance = min(Distance), .groups = "drop")

  ggplot(df_min, aes(x = Type, y = MinDistance, fill = Type)) +
    geom_boxplot(alpha = 0.4) +
    geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
    theme_Lidar1() +
    labs(x = "Ligand Type",
         y = paste0("Minimum Distance (Diffusion < ", cutoff, ")"),
         title = "Diffusion scope by Type")
}

plotdata_one_ligand_diff <- function(ligand_name, ki, n, r, p, bin = 10, thres = 10) {

  # Generate distance vector
  dist <- 0:((thres - 1) * bin)

  # Calculate Hill-type distance decay.
  one_ligand_diff <- 1 / (1 + ((dist / ((thres - 1) * bin)) / ki)^n)

  # Min-max normalization.
  diffusion_lidar <- ((one_ligand_diff - min(one_ligand_diff)) /
                             (max(one_ligand_diff) - min(one_ligand_diff)))

  # Prepare data frame for plotting
  plotdata <- data.frame(Distance = dist,
                         Diffusion = diffusion_lidar)
}
# Load shared species-specific NicheNet priors.
load_nichenet_prior <- function(
    species = c("human", "mouse"),
    prior_dir = "../NicheNet_prior"
) {
  
  species <- match.arg(species)
  
  suffix <- if (species == "human") "" else "_mouse"
  
  ltm_file <- file.path(
    prior_dir,
    paste0("ligand_target_matrix", suffix, ".rds")
  )
  
  lr_file <- file.path(
    prior_dir,
    paste0("lr_network", suffix, ".rds")
  )
  
  # Check required input files.
  stopifnot(
    file.exists(ltm_file),
    file.exists(lr_file)
  )
  
  list(
    ligand_target_matrix = readRDS(ltm_file),
    lr_network = readRDS(lr_file)
  )
}
