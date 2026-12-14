source("00_Functions.R")
# Calculate the ST-derived module score in SC fibroblasts.
library(dplyr)
deg <- read_csv(st("fib2group_deg.csv")); require_cols(deg,c("X","p_val_adj","avg_log2FC"))
fib2_marker <- deg %>% filter(p_val_adj<0.001 & avg_log2FC>1) %>% arrange(-avg_log2FC) %>% top_n(10,wt=-p_val_adj)
write_table(fib2_marker,sc("FibroblastSignature","signature_genes.csv"))

library(Seurat); x <- qs::qread(sc_fib_file)
genes <- fib2_marker$X; stopifnot(length(genes)>0L,all(genes %in% rownames(x)))
x <- AddModuleScore(x,list(genes),assay=DefaultAssay(x),name="Fib2_score",seed=1)
r <- data.frame(cell=colnames(x),score=as.numeric(x$Fib2_score1),group=x$major_labl)
d <- data.frame(cell=colnames(x),score=as.numeric(x$Fib2_score1),group=x$days.after.infarction,major_labl=x$major_labl)
d <- d[d$major_labl=="IZ",,drop=FALSE]
write_table(r,sc("FibroblastSignature","Signature_across_regions.csv")); write_table(d,sc("FibroblastSignature","Signature_across_days.csv"))
write_qs(x,sc("All-snRNA-Spatial_fib_scored.qs"))
record_session("HumanSC_03_FibroblastSignature")
