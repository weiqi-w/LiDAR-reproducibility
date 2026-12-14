# Shared paths and cohort validation. Run numbered scripts from their dataset code directory.
cohort_names <- c("STdataset1_GSE210616", "STdataset2_PNAS", "TCGA")
hb_base <- if(file.exists("00_Common.R")) normalizePath(".") else normalizePath("..")
project_root <- path.expand(Sys.getenv("HB_DATA_ROOT",hb_base))
prior_dir <- path.expand(Sys.getenv("HB_PRIOR_DIR",file.path(hb_base,"..","NicheNet_prior")))
requested_cohorts <- function() {
  x <- trimws(strsplit(Sys.getenv("HB_COHORTS",paste(cohort_names,collapse=",")),",",fixed=TRUE)[[1]])
  stopifnot(length(x)>0,!anyDuplicated(x),all(x%in%cohort_names));x
}
cohort_paths <- function(cohort) {
  stopifnot(cohort %in% cohort_names)
  root <- file.path(project_root, cohort)
  p <- list(root=root, data=file.path(root,"data"), intermediate=file.path(root,"data_intermediate"),
            plotdata=file.path(root,"Plotdata"), plot=file.path(root,"Plot"), logs=file.path(root,"logs"))
  invisible(lapply(p, dir.create, recursive=TRUE, showWarnings=FALSE))
  p
}
read_csv <- function(f) {
  
  d <- read.csv(
    f,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  # Remove legacy CSV row-name columns only.
  if (ncol(d) > 0L && identical(names(d)[1], "")) {
    
    if (anyNA(d[[1]]) || anyDuplicated(d[[1]])) {
      stop("Invalid unnamed row-name column: ", f)
    }
    
    d <- d[, -1, drop = FALSE]
    
    message("[REMOVED LEGACY ROW NAMES] ", basename(f))
  }
  
  # Validate remaining column names.
  if (anyNA(names(d)) ||
      any(!nzchar(names(d))) ||
      anyDuplicated(names(d))) {
    
    stop("Invalid CSV column names: ", f)
  }
  
  d
}
read_object <- function(f) {
  if (!file.exists(f)) stop("Missing input: ", f)
  if (grepl("\\.qs$",f,ignore.case=TRUE)) {if (!requireNamespace("qs",quietly=TRUE)) stop("Install qs to migrate QS inputs."); qs::qread(f)} else readRDS(f)
}
assert_ids <- function(ids, label) {
  if (anyNA(ids) || any(!nzchar(as.character(ids))) || anyDuplicated(ids)) stop("Invalid IDs: ", label)
}
get_selection <- function(cohort) {
  p <- cohort_paths(cohort)
  m <- read_csv(file.path(p$intermediate,"sample_manifest.csv"))
  stopifnot(all(c("Sample","Patient.ID","n_spots","included") %in% names(m)))
  assert_ids(m$Sample,"sample manifest")
  if (anyNA(m$included) || anyNA(m$n_spots) || any(m$included != (m$n_spots >= 800L))) stop("Invalid spot eligibility manifest.")
  s <- m[m$included, , drop=FALSE]
  if (anyNA(s$Patient.ID) || any(!nzchar(s$Patient.ID))) stop("Selected sample without clinical ID.")
  s
}
selected_list <- function(x, ids, label, complete=FALSE) {
  assert_ids(names(x),label)
  if (complete && !all(ids %in% names(x))) stop(label, " lacks selected samples: ", paste(setdiff(ids,names(x)),collapse=", "))
  x[intersect(ids,names(x))]
}
check_final_people <- function(cohort, x, field) {
  ids <- unique(as.character(x[[field]])); ids <- ids[!is.na(ids)]
  s <- get_selection(cohort)
  p <- cohort_paths(cohort)
  write.csv(data.frame(Patient.ID=sort(ids)),file.path(p$logs,"final_clinical_patients.csv"),row.names=FALSE)
  qc <- data.frame(cohort=cohort,n_spot_eligible_samples=nrow(s),n_spot_eligible_people=length(unique(s$Patient.ID)),n_final_people=length(ids),final_is_subset=all(ids %in% as.character(s$Patient.ID)))
  write.csv(qc,file.path(p$logs,"cohort_count_check.csv"),row.names=FALSE)
  print(qc)
  if (!length(ids) || !all(ids %in% as.character(s$Patient.ID))) stop("Final clinical cohort is empty or includes a spot-excluded patient; inspect cohort_count_check.csv.")
  td <- file.path(p$plotdata,"tables");dir.create(td,recursive=TRUE,showWarnings=FALSE)
  write.csv(s,file.path(td,"cohort_selected_samples.csv"),row.names=FALSE)
  write.csv(data.frame(Patient.ID=sort(ids)),file.path(td,"cohort_final_patients.csv"),row.names=FALSE)
  write.csv(qc,file.path(td,"cohort_count_check.csv"),row.names=FALSE)
}
# Check, correct once, and derive composite endpoints in days. Never swap per patient.
clean_pnas_meta <- function(m, audit_file=NULL) {
  need <- c("SEQ.ID","rfi_years","os_years","Relapse","OS_status")
  if (!all(need %in% names(m))) stop("PNAS clinical fields missing: ",paste(setdiff(need,names(m)),collapse=", "))
  assert_ids(m$SEQ.ID,"PNAS SEQ.ID")
  num <- function(x) { z <- suppressWarnings(as.numeric(as.character(x))); if(any(!is.na(x)&is.na(z))) stop("Non-numeric clinical value"); z }
  for (nm in need[-1]) m[[nm]] <- num(m[[nm]])
  r <- m$rfi_years; o <- m$os_years
  if(any(!is.na(r)&(!is.finite(r)|r<0)) || any(!is.na(o)&(!is.finite(o)|o<0))) stop("Invalid survival time.")
  orientation <- Sys.getenv("PNAS_TIME_COLUMNS","as_named")
  if (!orientation %in% c("as_named","verified_swap")) stop("Unknown PNAS time mapping")
  if (orientation=="verified_swap") { m$rfi_years <- o; m$os_years <- r }
  if (!is.null(audit_file)) write.csv(data.frame(mapping=orientation),audit_file,row.names=FALSE)
  if (any(m$rfi_years>m$os_years,na.rm=TRUE)) stop("Verify RFI and OS against the source. Automatic swaps are disabled.")
  if(any(!is.na(m$Relapse)&!m$Relapse %in% 0:1)||any(!is.na(m$OS_status)&!m$OS_status %in% 0:1)) stop("Invalid event coding.")
  m$composite_event <- dplyr::case_when(m$Relapse==1|m$OS_status==1 ~ 1L, m$Relapse==0 & m$OS_status==0 ~ 0L, TRUE ~ NA_integer_)
  m$composite_time <- dplyr::case_when(
    m$Relapse==1 & m$OS_status==1 ~ pmin(m$rfi_years,m$os_years,na.rm=TRUE),
    m$Relapse==1 ~ m$rfi_years,
    m$OS_status==1 ~ m$os_years,
    m$Relapse==0 & m$OS_status==0 ~ pmin(m$rfi_years,m$os_years,na.rm=TRUE),
    TRUE ~ NA_real_) * 365.25
  m$composite_time[!is.finite(m$composite_time)] <- NA_real_
  if(any(m$composite_time<=0,na.rm=TRUE)) stop("Non-positive composite time; inspect metadata.")
  m
}
fit_compat <- function(x) {
  if (all(c("r","coupling")%in%names(x)) && !isTRUE(all.equal(as.numeric(x$r),as.numeric(x$coupling))))stop("r and coupling disagree in fit table.")
  if (!"r" %in% names(x) && "coupling" %in% names(x)) x$r <- x$coupling
  stopifnot(all(c("Ligand","r","p.value") %in% names(x)))
  x
}
