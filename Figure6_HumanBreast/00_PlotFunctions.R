# Plot-only utilities. No LiDAR, Seurat, raw counts, coupling screening or Cox fitting.
library(ggplot2)
library(dplyr)
library(survival)
library(survminer)
options(digits=7)
fixed_2 <- function(x) sprintf("%.2f",as.numeric(x))
# Render stored FPR/TPR and AUC/CI; no ROC refit.
render_roc <- function(roc_df,summary,main,xlabel="1 − Specificity") {
  stopifnot(all(c("FPR","TPR") %in% names(roc_df)),nrow(summary)==1L)
  auc_label <- paste0("AUC = ",fixed_2(summary$AUC),"\n95% CI: ",fixed_2(summary$CI_low),"–",fixed_2(summary$CI_high))
  ggplot(roc_df,aes(FPR,TPR)) + geom_abline(slope=1,intercept=0,linetype="dashed",linewidth=0.6,color="grey65") +
    geom_step(linewidth=1.1,color="#C95F4B") + annotate("text",x=0.97,y=0.05,label=auc_label,hjust=1,vjust=0,size=4) +
    scale_x_continuous(limits=c(-0.10,1.1),breaks=seq(0,1,0.2),expand=c(0,0),labels=fixed_2) +
    scale_y_continuous(limits=c(-0.10,1.1),breaks=seq(0,1,0.2),expand=c(0,0),labels=fixed_2) +
    coord_fixed() + labs(x=xlabel,y="Sensitivity",title=main) + theme_classic(base_size=13) +
    theme(plot.title=element_text(size=13,face="bold",hjust=0.5),axis.title=element_text(size=12),axis.text=element_text(size=11))
}
# The KM drawing statistic is evaluated on frozen groups and times. No threshold,
# sample selection, pseudobulk normalization, ROC, or Cox model is recomputed here.
render_km <- function(df,legend_title,ylab="Overall survival",colors=c("#6B8FB3","#D98670"),kind=c("coupling","expression","tcga"),break.time.by = NULL) {
  kind <- match.arg(kind)
  stopifnot(all(c("time","event","Group") %in% names(df)),all(is.finite(df$time)),all(df$time>0),all(df$event %in% 0:1),all(df$Group %in% c("Low","High")))
  df$Group <- factor(df$Group,levels=c("Low","High"));stopifnot(all(table(df$Group)>0))
  fit <- survival::survfit(survival::Surv(time,event)~Group,data=df)
  sv <- summary(fit)$surv;sv<-sv[is.finite(sv)];surv_min<-if(length(sv))min(sv) else 1
  args <- list(fit=fit,data=df,risk.table=TRUE,pval=TRUE,conf.int=FALSE,censor=TRUE,censor.shape="+",censor.size=if(kind=="expression")4 else 5,
               palette=colors,xlab="Time (Months)",ylab=ylab,legend.title=legend_title,legend.labs=c("Low","High"),legend="top",
               size=if(kind=="expression")1.1 else 1.2,risk.table.height=0.25,ggtheme=theme_classic(base_size=if(kind=="expression")13 else 14))
  if(kind!="expression")args$pval.coord<-c(0.05,max(0.05,surv_min-0.05))
  if (!is.null(break.time.by)) {
    args$break.time.by <- break.time.by
  }
  p <- do.call(survminer::ggsurvplot,args)
  if(kind=="tcga")p$plot<-p$plot+scale_y_continuous(limits=c(max(0,surv_min-0.1),1),breaks=scales::pretty_breaks(n=4))
  p
}
save_pages <- function(file,plots,width,height) {
  grDevices::pdf(file,width=width,height=height,onefile=TRUE)
  tryCatch({for(p in plots)print(p)},finally=grDevices::dev.off())
  invisible(file)
}
