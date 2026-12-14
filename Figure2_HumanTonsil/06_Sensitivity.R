# Derive sensitivity plot data from saved fits; no model refitting.

source("00_Functions.R")

# Load fitted propagation parameters.
load_tables <- function(settings) {
  setNames(
    lapply(seq_len(nrow(settings)), function(i) {
      read_decay(settings$bin[i], settings$n_bins[i])
    }),
    paste(settings$bin, settings$n_bins, sep = "_")
  )
}

# Select the top 50 significant ligands.
top_sets <- function(tables) {
  lapply(tables, function(tab) {
    tab %>%
      filter(p.value < 0.0001, is.finite(r)) %>%
      arrange(desc(r)) %>%
      head(50) %>%
      pull(Ligand)
  })
}

# Export ligand membership tables for UpSet plots.
export_sets <- function(sets, name) {
  ids <- sort(unique(unlist(sets)))
  stopifnot(length(ids) > 0L)
  
  df <- data.frame(Ligand = ids, check.names = FALSE)
  
  for (nm in names(sets)) {
    df[[nm]] <- as.integer(ids %in% sets[[nm]])
  }
  
  write_table(df, name)
}

# Reconstruct a ligand-specific propagation curve.
curve_one <- function(tab, ligand, b, k) {
  
  d <- tab[tab$Ligand == ligand, , drop = FALSE]
  
  stopifnot(
    nrow(d) == 1L,
    is.finite(d$ki),
    is.finite(d$n),
    d$ki > 0,
    d$n > 0
  )
  
  plotdata_one_ligand_diff(
    ligand,
    d$ki,
    d$n,
    d$r,
    d$p.value,
    bin = b,
    thres = k + 1L
  )
}

# Combine curves across propagation settings.
curves <- function(tables, settings, ligand, across_range) {
  
  bind_rows(
    lapply(seq_len(nrow(settings)), function(i) {
      
      b <- settings$bin[i]
      k <- settings$n_bins[i]
      
      df <- curve_one(tables[[i]], ligand, b, k)
      
      df$Ligand <- ligand
      df$bin <- b
      df$thres <- k
      
      df$bin_thres <- if (across_range) {
        b * k
      } else {
        paste(b, k, sep = "_")
      }
      
      df
    })
  )
}

# Ligands selected for sensitivity visualization.
ligand_list <- c("CD28", "LTA")


# Sensitivity across maximum propagation distances ----

ranges <- load_tables(range_settings)

export_sets(
  top_sets(ranges),
  "upset_acrossrange.csv"
)

for (ligand in ligand_list) {
  
  write_table(
    curves(ranges, range_settings, ligand, TRUE),
    paste0("Diffusion_", ligand, "_acrossrange.csv")
  )
}


# Sensitivity across distance bin widths ----

bins <- load_tables(bin_settings)

sets <- top_sets(bins)

export_sets(
  sets,
  "upset_acrossbin.csv"
)

for (ligand in ligand_list) {
  
  write_table(
    curves(bins, bin_settings, ligand, FALSE),
    paste0("Diffusion_", ligand, "_acrossbin.csv")
  )
}


# Propagation curve similarity across bin widths ----

common <- Reduce(intersect, sets)

stopifnot(length(common) > 0L)

# Preserve the original heatmap convention: evaluate all fitted shapes using
# the common reference scale 0--500, not their individual physical maxima.
# This is shape similarity, not a strictly physical-distance comparison.

cor_list <- lapply(common, function(ligand) {
  
  m <- do.call(
    cbind,
    lapply(bins, function(tab) {
      curve_one(tab, ligand, 10, 50)$Diffusion
    })
  )
  
  colnames(m) <- names(bins)
  
  stats::cor(m)
})

stopifnot(
  all(vapply(
    cor_list,
    function(m) all(is.finite(m)),
    logical(1)
  ))
)

mean_cor <- Reduce(`+`, cor_list) / length(cor_list)

write_table(
  data.frame(
    setting = rownames(mean_cor),
    mean_cor,
    check.names = FALSE
  ),
  "Heatmap_diffusion_acrossbin.csv"
)

write_table(
  data.frame(Ligand = common),
  "common_ligands_acrossbin.csv"
)


# Record the software environment ----

record_session("06_Sensitivity")