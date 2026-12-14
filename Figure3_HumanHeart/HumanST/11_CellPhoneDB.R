source("00_Functions.R")
# Extract selected external CPDB tables; no Python rerun.
library(dplyr); library(tidyr)
extract_cpdb <- function(x) {
  stopifnot(all(c("means","pvalues") %in% names(x)))
  p <- x$pvalues; m <- x$means
  require_cols(p,c("id_cp_interaction","gene_a","partner_b","gene_b")); require_cols(m,c("id_cp_interaction","gene_a","partner_b"))
  p <- p[which(p$gene_a=="IL1B" & p$partner_b=="complex:IL1_receptor"),,drop=FALSE]
  m <- m[which(m$gene_a=="IL1B" & m$partner_b=="complex:IL1_receptor"),,drop=FALSE]
  pairs <- intersect(grep("|",names(p),fixed=TRUE,value=TRUE),names(m))
  pairs <- pairs[grepl("Myeloid",pairs,fixed=TRUE)]; stopifnot(length(pairs)>0L)
  stopifnot(!anyDuplicated(p$id_cp_interaction),!anyDuplicated(m$id_cp_interaction))
  p <- p[apply(p[,pairs,drop=FALSE],1,function(v) any(v<1,na.rm=TRUE)),,drop=FALSE]
  a <- pivot_longer(p[,c("id_cp_interaction","gene_a","gene_b",pairs),drop=FALSE],all_of(pairs),names_to="Celltypes",values_to="pvals")
  b <- pivot_longer(m[,c("id_cp_interaction",pairs),drop=FALSE],all_of(pairs),names_to="Celltypes",values_to="means")
  d <- inner_join(a,b,by=c("id_cp_interaction","Celltypes")) %>% filter(means>0) %>% mutate(interacting_pair=ifelse(is.na(gene_b)|gene_b==""|gene_b=="NULL",gene_a,paste0(gene_a,"_",gene_b)))
  d$Celltypes <- gsub("Proximal_Fib","Fib_Proximal",gsub("Distal_Fib","Fib_Distal",d$Celltypes,fixed=TRUE),fixed=TRUE)
  d
}
for(i in 1:2) {
  dest <- st("CellPhoneDB",paste0("cpdb_fib",i,"_dotplot.csv"))
  # Default: existing selected external output QS. Explicit TSV selection is also supported.
  folder <- external_st("CellPhoneDB",if(i==1L) "original_celltypes" else "distance_grouped")
  tsv <- file.path(folder,c("means.tsv","pvalues.tsv"))
  if(any(file.exists(tsv))) {
    require_files(tsv)
    x <- setNames(lapply(tsv,read.delim,check.names=FALSE,stringsAsFactors=FALSE),c("means","pvalues"))
  } else {
    x <- qs::qread(external_st("CellPhoneDB",paste0("cpdb_list_fib",i,".qs")))
  }
  d <- extract_cpdb(x); stopifnot(nrow(d)>0L)
  write_table(d,dest)
  d <- read_csv(dest); require_cols(d,c("Celltypes","interacting_pair","pvals","means")); stopifnot(all(is.finite(d$pvals)),all(d$pvals>=0&d$pvals<=1),all(d$means>0))
}
record_session("HumanST_11_CellPhoneDB")
