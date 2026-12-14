source("00_Functions.R")
# Generate expression summaries from single-cell expression and ST annotation.

  library(Seurat); library(qs); library(dplyr)
  source_dir <- sc("IL1BExpression"); dir.create(source_dir,recursive=TRUE,showWarnings=FALSE)
x <- qs::qread(sc_file)
layer <- Sys.getenv("HH_SC_IL1B_LAYER","data")
stopifnot(layer %in% c("counts","data"))
if(layer=="data") x <- NormalizeData(x,assay="RNA",normalization.method="LogNormalize",scale.factor=10000)
il1b <- x[[]][,c("cell_type","major_labl","patient_region_id"),drop=FALSE]
il1b$IL1B_expression <- as.numeric(get_layer(x,"RNA",layer)["IL1B",rownames(il1b)])
rm(x)

il1b$cell_type <- recode(
  il1b$cell_type,
  "fibroblast of cardiac tissue" = "Fibroblast",
  "cardiac muscle myoblast" = "Cardiac myoblast",
  "cardiac endothelial cell" = "Endothelial",
  "immature innate lymphoid cell" = "ILC",
  "neuronal receptor cell" = "Neuronal",
  "pericyte" = "Pericyte",
  "mast cell" = "Mast",
  "lymphoid lineage restricted progenitor cell" = "Lymphoid prog.",
  "unknown" = "Unknown",
  "smooth muscle myoblast" = "SMC myoblast",
  "adipocyte of epicardial fat of left ventricle" = "Epicardial adipocyte"
)

# sp1: IL1B expression by cell type and region----
sp1_df <- il1b %>%
  group_by(cell_type, major_labl) %>%
  summarise(
    n_cells = n(),
    n_expr = sum(IL1B_expression > 0, na.rm = TRUE),
    mean_expr = mean(IL1B_expression, na.rm = TRUE),
    pct_expr = mean(IL1B_expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

sp1_df$major_labl <- factor(
  sp1_df$major_labl,
  levels = c("CTRL", "IZ", "BZ", "RZ", "FZ")
)

write.csv(
  sp1_df,
  file.path(source_dir, "Dotplot_IL1B_SC_source_data.csv"),
  row.names = FALSE
)

data <- qread(
  anno_file
)

il1b_exp <- FetchData(data, "IL1B")
data_il1b <- data.frame(
  IL1B_expression = il1b_exp[, 1],
  Celltype = data$celltype_noprolif[match(rownames(il1b_exp), colnames(data))],
  Gene = "IL1B"
)

sp2_df <- data_il1b %>%
  group_by(Celltype, Gene) %>%
  summarise(
    n_spots = n(),
    n_expr = sum(IL1B_expression > 0, na.rm = TRUE),
    mean_expr = mean(IL1B_expression, na.rm = TRUE),
    pct_expr = mean(IL1B_expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(
  sp2_df,
  file.path(source_dir, "Dotplot_IL1B_ST_celltype_source_data.csv"),
  row.names = FALSE
)

# This is SC sample-level expression; retain the published filename for compatibility.
sp3_df <- il1b %>%
  group_by(cell_type, patient_region_id) %>%
  summarise(
    n_cells = n(),
    n_expr = sum(IL1B_expression > 0, na.rm = TRUE),
    mean_expr = mean(IL1B_expression, na.rm = TRUE),
    pct_expr = mean(IL1B_expression > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

write.csv(
  sp3_df,
  file.path(source_dir, "Dotplot_IL1B_ST_sample_source_data.csv"),
  row.names = FALSE
)

saveRDS(list(sp1_SC_region=sp1_df,sp2_ST_celltype=sp2_df,sp3_sample_celltype=sp3_df),file.path(source_dir,"IL1B_dotplot_source_data.rds"))
record_session("HumanSC_02_IL1BExpression")
