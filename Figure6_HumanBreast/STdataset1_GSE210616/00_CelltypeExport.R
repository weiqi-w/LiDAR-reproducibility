# Shared table exports for newly computed or validated saved summaries.
celltype_tables <- function(kind,x) {
  switch(kind,
    hotspot=list("EFNB2_major_high10_low50_patient.csv"=x$major_highlow,
      "EFNB2_minor_high10_low50_patient.csv"=x$minor_highlow,
      "EFNB2_major_high10_low50_enrichment.csv"=x$major_summary,
      "EFNB2_minor_high10_low50_enrichment.csv"=x$minor_summary,
      "EFNB2_major_high10_composition.csv"=x$major_high_composition,
      "EFNB2_minor_high10_composition.csv"=x$minor_high_composition,
      "EFNB2_major_enrichment_patient_r.csv"=x$major_enrichment_r,
      "EFNB2_minor_enrichment_patient_r.csv"=x$minor_enrichment_r,
      "EFNB2_major_enrichment_vs_patient_r.csv"=x$major_enrichment_vs_r,
      "EFNB2_minor_enrichment_vs_patient_r.csv"=x$minor_enrichment_vs_r,
      "EFNB2_major_celltype_cor_patient.csv"=x$major_cor,
      "EFNB2_minor_celltype_cor_patient.csv"=x$minor_cor,
      "EFNB2_major_cor_consistency.csv"=x$major_cor_consistency,
      "EFNB2_minor_cor_consistency.csv"=x$minor_cor_consistency,
      "EFNB2_major_celltype_cor_vs_r.csv"=x$major_cor_r$stats,
      "EFNB2_minor_celltype_cor_vs_r.csv"=x$minor_cor_r$stats),
    driver=list("EFNB2_sender_receiver_driver.csv"=x$driver,
      "EFNB2_sender_driver_death.csv"=x$sender_death$all,
      "EFNB2_receiver_driver_death.csv"=x$receiver_death$all,
      "EFNB2_sender_driver_death_5y.csv"=x$sender_death_5y$all,
      "EFNB2_receiver_driver_death_5y.csv"=x$receiver_death_5y$all),
    pairwise=list("EFNB2_pairwise_celltype_strength.csv"=x$strength,
      "EFNB2_pairwise_celltype_rank.csv"=x$rank,
      "EFNB2_pairwise_rank_all.csv"=x$overall,
      "EFNB2_pairwise_rank_alive_5y.csv"=x$alive_5y,
      "EFNB2_pairwise_rank_death_5y.csv"=x$death_5y,
      "EFNB2_pairwise_rank_death_vs_alive_5y.csv"=x$death_vs_alive),
    stop("Unknown celltype summary"))
}
export_celltype <- function(kind,x,table_dir) {
  tabs <- celltype_tables(kind,x)
  if(!all(vapply(tabs,is.data.frame,logical(1)))) stop("Missing summary table: ",kind)
  dir.create(table_dir,recursive=TRUE,showWarnings=FALSE)
  for(nm in names(tabs)) write.csv(tabs[[nm]],file.path(table_dir,nm),row.names=FALSE)
}
