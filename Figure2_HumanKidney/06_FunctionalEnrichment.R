source("00_Functions.R")
library(dplyr)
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
writeLines(capture.output(sessionInfo()), file.path("logs", "06_FunctionalEnrichment_sessionInfo.txt"))
