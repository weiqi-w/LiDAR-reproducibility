source("00_Functions.R")
library(Seurat); library(dplyr); library(tidyr)
# The published rank analysis uses the non-imputed, untransformed per-spot scores.
# Align by barcode; preserve the Seurat order for ntile tie breaking.
seu_anno <- qs::qread(anno_file)
ids <- colnames(seu_anno)
all_results <- read_benchmark(st("Benchmark","all_result.csv"),ids)
method_names <- methods_hh; method_order <- methods_hh
stopifnot(all(method_names %in% names(all_results)))
distance <- get_meta(seu_anno)$avg_crossgroup_dist3
all_results2 <- all_results %>% mutate(spot_id=ids,distance=as.numeric(distance))
fib_results <- all_results2 %>% filter(!is.na(distance))
stopifnot(nrow(fib_results)>0L,all(is.finite(fib_results$distance)))
output_dir <- st("RankDecay"); dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
write.csv(fib_results,file.path(output_dir,"Method_comparison_fibroblast_raw.csv"),row.names=FALSE)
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
  pivot_longer(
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

record_session("HumanST_09_RankDecay")
