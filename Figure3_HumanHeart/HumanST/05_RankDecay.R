# Compare rank-based signaling decay with fibroblast distance across methods.

library(ggplot2)
# Method comparison: rank-based signaling decay----


# Load required packages ----
library(Seurat)
library(dplyr)
library(qs)
library(data.table)

# Load data----

seu_anno <- qread(
  "HumanST/1_Preprocess/anno_ACH0011.qs"
)

all_results <- read_benchmark("HumanST/3_Benchmark/all_result.csv", colnames(seu_anno))

# Output----
output_dir <- "HumanST/3_Benchmark/Plot"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Methods----
method_names <- c(
  "COMMOT",
  "SpaTalk",
  "SpatialDM",
  "stLearn",
  "Receptor",
  "LiDAR"
)

method_order <- c(

  "COMMOT",
  "SpaTalk",
  "SpatialDM",
  "stLearn",
  "Receptor",
  "LiDAR"
)
method_colors = c("#8491B499", "#F39B7F99", "#3C548899", "#00A08799", "#4DBBD599", "#E64B3599")
names(method_colors) = method_order

# Check input----
stopifnot(all(method_names %in% colnames(all_results)))

distance <- seu_anno$avg_crossgroup_dist3

stopifnot(length(distance) == nrow(all_results))

# Add spot ID and distance----
all_results2 <- all_results %>%
  mutate(
    spot_id = colnames(seu_anno),
    distance = as.numeric(distance)
  )

# Keep fibroblast spots only----
# avg_crossgroup_dist3 is NA for non-fibroblast spots
fib_results <- all_results2 %>%
  filter(!is.na(distance))

cat("Total spots:", nrow(all_results2), "\n")
cat("Fibroblast spots:", nrow(fib_results), "\n")

# Save raw fibroblast-level data----
write.csv(
  fib_results,
  file.path(output_dir, "Method_comparison_fibroblast_raw.csv"),
  row.names = FALSE
)

# Score summary----
score_summary <- fib_results %>%
  summarise(
    across(
      all_of(method_names),
      list(
        zero_fraction = ~ mean(.x == 0, na.rm = TRUE),
        min = ~ min(.x, na.rm = TRUE),
        median = ~ median(.x, na.rm = TRUE),
        mean = ~ mean(.x, na.rm = TRUE),
        max = ~ max(.x, na.rm = TRUE)
      )
    )
  )

write.csv(
  score_summary,
  file.path(output_dir, "Method_comparison_score_summary.csv"),
  row.names = FALSE
)

# Long format----
plot_df <- fib_results %>%
  select(
    spot_id,
    distance,
    all_of(method_names)
  ) %>%
  tidyr::pivot_longer(
    cols = all_of(method_names),
    names_to = "method",
    values_to = "score"
  ) %>%
  filter(!is.na(score))

# Percentile rank within each method----
# High score = high percentile signaling score
plot_df <- plot_df %>%
  group_by(method) %>%
  mutate(
    score_rank = percent_rank(score)
  ) %>%
  ungroup()

# Define equal-sized distance bins----
n_bins <- 8

fib_bins <- fib_results %>%
  select(
    spot_id,
    distance
  ) %>%
  mutate(
    distance_bin = ntile(distance, n_bins)
  )

# Add distance bins----
plot_df <- plot_df %>%
  left_join(
    fib_bins %>%
      select(
        spot_id,
        distance_bin
      ),
    by = "spot_id"
  )

# Check bin size----
bin_size <- fib_bins %>%
  count(distance_bin)

print(bin_size)

# Rank-based decay curve----
rank_curve_df <- plot_df %>%
  group_by(
    method,
    distance_bin
  ) %>%
  summarise(
    n = n(),
    distance_median = median(distance, na.rm = TRUE),
    distance_mean = mean(distance, na.rm = TRUE),
    score_rank_mean = mean(score_rank, na.rm = TRUE),
    score_rank_median = median(score_rank, na.rm = TRUE),
    .groups = "drop"
  )

# Method order----
rank_curve_df$method <- factor(
  rank_curve_df$method,
  levels = method_order
)

plot_df$method <- factor(
  plot_df$method,
  levels = method_order
)

# Save curve source data----
write.csv(
  rank_curve_df,
  file.path(output_dir, "Method_comparison_rank_decay_curve.csv"),
  row.names = FALSE
)

# Spearman correlation----
# Raw score is used here because Spearman is rank-based
cor_df <- plot_df %>%
  group_by(method) %>%
  summarise(
    n = sum(complete.cases(distance, score)),
    rho = cor(
      distance,
      score,
      method = "spearman",
      use = "complete.obs"
    ),
    p_value = cor.test(
      distance,
      score,
      method = "spearman",
      exact = FALSE
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  )

cor_df$method <- factor(
  cor_df$method,
  levels = method_order
)

print(cor_df)

write.csv(
  cor_df,
  file.path(output_dir, "Method_comparison_spearman.csv"),
  row.names = FALSE
)

# Plot 1: rank-based decay curve----
p_decay <- ggplot(
  rank_curve_df,
  aes(
    x = distance_median,
    y = score_rank_mean,
    color = method
  )
) +
  geom_line(
    linewidth = 1
  ) +
  geom_point(
    size = 2
  ) +
  scale_color_manual(values = method_colors)+
  labs(
    x = "Distance to Myeloid cells",
    y = "Mean percentile signaling score",
    color = NULL
  ) +
  theme_Lidar1()


ggsave(
  file.path(
    output_dir,
    "Method_comparison_rank_decay_curve.pdf"
  ),
  plot = p_decay,
  width = 6,
  height = 4
)

# Plot 2: Spearman summary----
p_cor <- ggplot(
  cor_df,
  aes(
    x = method,
    y = rho
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    color = "grey70"
  ) +
  geom_point(
    size = 3
  ) +
  labs(
    x = NULL,
    y = "Spearman correlation with Myeloid distance"
  ) +
  theme_Lidar1(
    x_text_angle = TRUE
  )


ggsave(
  file.path(
    output_dir,
    "Method_comparison_spearman.pdf"
  ),
  plot = p_cor,
  width = 4.5,
  height = 4
)

# Save long-format source data----
write.csv(
  plot_df,
  file.path(
    output_dir,
    "Method_comparison_rank_source_data.csv"
  ),
  row.names = FALSE
)

# Save all source data----
source_data <- list(
  fibroblast_raw = fib_results,
  rank_long = plot_df,
  rank_decay_curve = rank_curve_df,
  spearman = cor_df,
  bin_size = bin_size,
  score_summary = score_summary
)

saveRDS(
  source_data,
  file.path(
    output_dir,
    "Method_comparison_source_data.rds"
  )
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanST_05_RankDecay_sessionInfo.txt"))
