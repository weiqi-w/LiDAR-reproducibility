source("00_Functions.R")

library(Seurat); x <- qs::qread(group_file)
Idents(x) <- x$fib2group
d <- FindMarkers(x,assay="SCT",test.use="wilcox",ident.1="2",ident.2="1",logfc.threshold=0,min.pct=0)
write_table(data.frame(X=rownames(d),d,check.names=FALSE),st("fib2group_deg.csv"))
record_session("HumanST_06_FibroblastDEG")
