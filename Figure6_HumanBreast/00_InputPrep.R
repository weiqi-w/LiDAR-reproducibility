first_existing <- function(paths) {x <- paths[file.exists(paths) & !dir.exists(paths)]; if(length(x)) x[1] else NA_character_}
# Load GSE clinical metadata or reconstruct it using the original sample/patient join.
load_gse_meta <- function(data_dir) {
  sm <- read_csv(file.path(data_dir,"GSE210616_meta_samplepatient.csv"))
  pm <- read_csv(file.path(data_dir,"GSE210616_meta_patientclinical.csv"))
  sm$Patient.ID <- as.character(sm$Patient.ID);pm$Patient.ID<-as.character(pm$Patient.ID)
  assert_ids(sm$Sample.ID,"GSE Sample.ID");assert_ids(pm$Patient.ID,"GSE patient metadata")
  pm$recurrence <- ifelse(!is.na(pm$Days.to.recurrence),1L,0L)
  pm$death <- ifelse(!is.na(pm$Days.to.death),1L,0L)
  pm$RFS_time <- pm$Relapse.free.survival..Days.;pm$OS_time <- pm$Overall.Surival..Days.
  dplyr::left_join(sm,pm,by="Patient.ID")
}
load_pnas_meta_input <- function(data_dir,log_dir) {
  x <- read_csv(file.path(data_dir,"pnas_meta.csv"))
  clean_pnas_meta(x,file.path(log_dir,"clinical_time_orientation.csv"))
}
save_selected_metadata <- function(cohort,p,m,meta) {
  sel <- m[m$included,,drop=FALSE]
  if(cohort==cohort_names[1]) {
    x<-meta[as.character(meta$Sample.ID)%in%sel$clinical_key,,drop=FALSE]
    assert_ids(x$Sample.ID,"selected GSE Sample.ID")
    stopifnot(setequal(as.character(x$Sample.ID),sel$clinical_key))
    write.csv(x,file.path(p$intermediate,"meta_sample_clinical.csv"),row.names=FALSE)
  } else {
    x<-meta[match(sel$Sample,as.character(meta$SEQ.ID)),,drop=FALSE]
    assert_ids(x$SEQ.ID,"selected PNAS SEQ.ID")
    stopifnot(!any(x$rfi_years>x$os_years,na.rm=TRUE))
    saveRDS(x,file.path(p$intermediate,"clinical_meta_clean.rds"))
    write.csv(x,file.path(p$intermediate,"clinical_meta_clean.csv"),row.names=FALSE)
  }
}

library(Seurat)
library(dplyr)
raw_preprocess <- function(cohort) {
  if(cohort=="TCGA")return(invisible(NULL))
  p<-cohort_paths(cohort);g<-cohort==cohort_names[1]
  raw_dir<-file.path(p$data,"raw_visium")
  meta<-if(g)load_gse_meta(p$data) else load_pnas_meta_input(p$data,p$logs)
  if(!g) {
    anno<-read_object(first_existing(file.path(p$data,c("STutility_object.RDS","STutility_object.rds"))))
    anno_meta<-anno@meta.data
    anno_meta$barcode<-sub("^[^_]+_(.*)_\\d+$","\\1",rownames(anno_meta))
  }
  dirs<-list.dirs(raw_dir,recursive=FALSE,full.names=TRUE)
  if(!g)dirs<-dirs[grepl("^ST[0-9]+$",basename(dirs))]
  if(!length(dirs))stop("No raw sample folders: ",raw_dir)
  dir.create(file.path(p$intermediate,"preprocessed"),recursive=TRUE,showWarnings=FALSE)
  result<-list()
  for(d in dirs) {
    id<-basename(d);d0<-if(!g&&dir.exists(file.path(d,"outs")))file.path(d,"outs") else d
    h5<-file.path(d0,"filtered_feature_bc_matrix.h5");sp<-file.path(d0,"spatial")
    if(!file.exists(h5)||!dir.exists(sp))stop("Missing Space Ranger input: ",id)
    if(file.exists(file.path(sp,"tissue_lowres_image.png"))) {
      x <- Seurat::Load10X_Spatial(data.dir=d0,filename="filtered_feature_bc_matrix.h5",assay="Spatial",slice=id)
    } else {
      image <- Seurat::Read10X_Image(image.dir=sp,image.name="tissue_hires_image.png",assay="Spatial")
      x <- Seurat::Load10X_Spatial(data.dir=d0,filename="filtered_feature_bc_matrix.h5",assay="Spatial",slice=id,image=image)
    }
    if(!g) {
      prefix<-sub("^ST","sample",id)
      a<-anno_meta[startsWith(rownames(anno_meta),paste0(prefix,"_")),,drop=FALSE]
      stopifnot(nrow(a)>0,!anyDuplicated(a$barcode))
      rownames(a)<-a$barcode; cells<-intersect(colnames(x),rownames(a))
      if(!length(cells))stop("No annotated spots: ",id)
      x<-subset(x,cells=cells);x<-Seurat::AddMetaData(x,metadata=a[colnames(x),,drop=FALSE])
    }
    n<-ncol(x);key<-if(g)sub("^[^_]+_","",id) else id
    pid<-if(g)as.character(meta$Patient.ID[match(key,as.character(meta$Sample.ID))]) else as.character(meta$SEQ.ID[match(key,as.character(meta$SEQ.ID))])
    result[[id]]<-data.frame(Sample=id,clinical_key=key,Patient.ID=pid,n_spots=n,included=n>=800L)
    if(n<800L) {message("Excluded ",id,": ",n," spots");rm(x);next}
    if(is.na(pid))stop("Eligible sample has no clinical match: ",id)
    set.seed(1234)
    x<-Seurat::SCTransform(x,assay="Spatial",verbose=FALSE)
    x<-Seurat::RunPCA(x,npcs=30,verbose=FALSE)
    if(!g)x<-Seurat::RunUMAP(x,dims=1:30,seed.use=1234,verbose=FALSE)
    saveRDS(x,file.path(p$intermediate,"preprocessed",paste0(id,".rds")))
    rm(x);gc()
  }
  m<-do.call(rbind,result);assert_ids(m$Sample,"raw sample manifest")
  write.csv(m,file.path(p$logs,"sample_spot_QC.csv"),row.names=FALSE)
  write.csv(m[!m$included,,drop=FALSE],file.path(p$logs,"excluded_low_ncell_samples.csv"),row.names=FALSE)
  stopifnot(any(m$included),!anyNA(m$Patient.ID[m$included]))
  save_selected_metadata(cohort,p,m,meta)
  write.csv(m,file.path(p$intermediate,"sample_manifest.csv"),row.names=FALSE)
  invisible(get_selection(cohort))
}
