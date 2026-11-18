# Perform GO and KEGG enrichment and plot top-ranked GO terms.

library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)

# Read ranked ligand sets, including adjusted-P-value ties.
up_markers <- read.csv(file.path(table_dir, "tumor_injury_scope_up_top10.csv"))
down_markers <- read.csv(file.path(table_dir, "tumor_injury_scope_down_top10.csv"))

## Convert gene IDs----
up_genes <- bitr(
  up_markers$Ligand,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

down_genes <- bitr(
  down_markers$Ligand,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

## GO enrichment----
ego_up <- enrichGO(
  gene = up_genes$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "fdr",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

ego_down <- enrichGO(
  gene = down_genes$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "fdr",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

## KEGG enrichment----
kk_up <- enrichKEGG(
  gene = up_genes$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

kk_down <- enrichKEGG(
  gene = down_genes$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

## Save enrichment tables----
write.csv(
  as.data.frame(ego_up),
  file.path(
    table_dir,
    "GO_scope_up.csv"
  ),
  row.names = FALSE
)

write.csv(
  as.data.frame(ego_down),
  file.path(
    table_dir,
    "GO_scope_down.csv"
  ),
  row.names = FALSE
)

write.csv(
  as.data.frame(kk_up),
  file.path(
    table_dir,
    "KEGG_scope_up.csv"
  ),
  row.names = FALSE
)

write.csv(
  as.data.frame(kk_down),
  file.path(
    table_dir,
    "KEGG_scope_down.csv"
  ),
  row.names = FALSE
)

# Prepare GO figure data----

if (is.null(ego_up) || is.null(ego_down)) {
  stop("GO enrichment returned no result object. Check mapped ligand IDs.")
}

plotdata_up <- head(ego_up@result, 6) %>%
  mutate(GeneRatio = parse_gene_ratio(GeneRatio)) %>%
  arrange(desc(GeneRatio), p.adjust)

plotdata_up$Description <- factor(
  plotdata_up$Description,
  levels = rev(
    plotdata_up$Description
  )
)

plotdata_down <- head(ego_down@result, 6) %>%
  mutate(GeneRatio = parse_gene_ratio(GeneRatio)) %>%
  arrange(desc(GeneRatio), p.adjust) %>%
  mutate(GeneRatio = -GeneRatio)

plotdata_down$Description <- factor(
  plotdata_down$Description,
  levels = rev(
    plotdata_down$Description
  )
)

combined_data <- rbind(
  plotdata_up %>%
    select(Count, p.adjust),
  plotdata_down %>%
    select(Count, p.adjust)
)

neglog_padj <- -log2(combined_data$p.adjust)
finite_padj <- neglog_padj[is.finite(neglog_padj)]
if (!length(finite_padj)) stop("No finite GO enrichment scores to plot.")
neglog_padj_limits <- range(finite_padj)

# Plot GO enrichment----

p3 <- ggplot(
  plotdata_up,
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
    width = 0.6
  ) +
  geom_text(
    aes(
      y = 0,
      label = Description
    ),
    hjust = 0,
    nudge_y = 0.02,
    color = "black",
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      add = c(0.1, 0.2)
    ),
    limits = c(0, 0.8),
    breaks = seq(
      0,
      0.8,
      0.2
    )
  ) +
  scale_fill_gradient(
    low = "#E0E0E0",
    high = "#CA7B84",
    limits = neglog_padj_limits
  ) +
  labs(
    x = NULL,
    y = "GeneRatio",
    fill = "-log2(p.adjust)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line = element_line(
      linewidth = 0.5
    )
  )

p4 <- ggplot(
  plotdata_down,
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
    width = 0.6,
    alpha = 0.8
  ) +
  geom_text(
    aes(
      y = 0,
      label = Description
    ),
    hjust = 1,
    nudge_y = -0.02,
    color = "black",
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      add = c(0, 0.1)
    ),
    limits = c(-0.8, 0),
    breaks = seq(
      -0.8,
      0,
      0.2
    ),
    labels = c(
      0.8,
      0.6,
      0.4,
      0.2,
      0
    )
  ) +
  scale_fill_gradient(
    low = "#E0E0E0",
    high = "#1f78b4",
    limits = neglog_padj_limits
  ) +
  labs(
    x = NULL,
    y = "GeneRatio",
    fill = "-log2(p.adjust)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line = element_line(
      linewidth = 0.5
    )
  )


## Save figures----
ggsave(
  file.path(
    figure_dir,
    "tumor_injury_scope_up_GO.pdf"
  ),
  p3,
  width = 4,
  height = 4
)

ggsave(
  file.path(
    figure_dir,
    "tumor_injury_scope_down_GO.pdf"
  ),
  p4,
  width = 4,
  height = 4
)

## Save source data----
write.csv(
  plotdata_up,
  file.path(
    source_data_dir,
    "tumor_injury_scope_up_GO.csv"
  ),
  row.names = FALSE
)

write.csv(
  plotdata_down,
  file.path(
    source_data_dir,
    "tumor_injury_scope_down_GO.csv"
  ),
  row.names = FALSE
)

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "04_FunctionalEnrichment_sessionInfo.txt"))
