# Collect LiDAR results----

library(dplyr)
library(purrr)

## Find LiDAR files----

lidar_files <- list.files(lidar_object_dir, pattern = "_lidardata\\.rds$", full.names = TRUE)

if (length(lidar_files) == 0) stop("No LiDAR object was found.")

sample_names_lidar <- sub("_lidardata\\.rds$", "", basename(lidar_files))

## Extract results----

Lidardata_diffusion <- list()
Lidardata_score <- list()
Lidardata_act <- list()

for (i in seq_along(lidar_files)) {

  sample_name <- sample_names_lidar[i]
  message("Processing: ", sample_name)

  lidardata <- readRDS(lidar_files[i])

  Lidardata_diffusion[[sample_name]] <- lidardata@Diffusion@ligand_diff
  Lidardata_score[[sample_name]] <- lidardata@Lidarscore@aggregated_score
  Lidardata_act[[sample_name]] <- lidardata@Diffusion@ligand_act

  message(sample_name, ": ", nrow(Lidardata_diffusion[[sample_name]]), " ligands retained")
}

## Save result lists----

saveRDS(Lidardata_diffusion, file.path(diffusion_dir, "Lidardata_diffusion_list.rds"))
saveRDS(Lidardata_score, file.path(diffusion_dir, "Lidardata_score_list.rds"))
saveRDS(Lidardata_act, file.path(diffusion_dir, "Lidardata_act_list.rds"))

## Build diffusion table----

diffusion_long <- imap_dfr(Lidardata_diffusion, ~ .x %>% mutate(Sample = .y, .before = 1))

saveRDS(diffusion_long, file.path(diffusion_dir, "ligand_diffusion_long.rds"))
write.csv(diffusion_long, file.path(diffusion_dir, "ligand_diffusion_long.csv"), row.names = FALSE)

library(Matrix)

sender_score_list <- list()
receiver_score_list <- list()
pairwise_score_list <- list()

for(i in seq_along(sample_names_lidar)){

  sample_name <- sample_names_lidar[i]
  lidar_file <- file.path(
    lidar_object_dir,
    paste0(sample_name, "_lidardata.rds")
  )

  message(
    "[",
    i,
    "/",
    length(sample_names_lidar),
    "] ",
    sample_name
  )

  if(!file.exists(lidar_file)){
    message("Skip ", sample_name, ": file not found.")
    next
  }

  tmp <- tryCatch(
    readRDS(lidar_file),
    error = function(e){
      message("Skip ", sample_name, ": failed to read RDS.")
      NULL
    }
  )

  if(is.null(tmp)){
    next
  }

  ## Sender score----

  sender_score <- tryCatch(
    tmp@Lidarscore@sender_score,
    error = function(e) NULL
  )

  if(
    !is.null(sender_score) &&
    !is.null(rownames(sender_score)) &&
    target_ligand %in% rownames(sender_score)
  ){
    sender_score_list[[sample_name]] <- sender_score[
      target_ligand,
      ,
      drop = FALSE
    ]
  }

  ## Receiver score----

  receiver_score <- tryCatch(
    tmp@Lidarscore@receiver_score,
    error = function(e) NULL
  )

  if(
    !is.null(receiver_score) &&
    !is.null(rownames(receiver_score)) &&
    target_ligand %in% rownames(receiver_score)
  ){
    receiver_score_list[[sample_name]] <- receiver_score[
      target_ligand,
      ,
      drop = FALSE
    ]
  }

  ## Pairwise score----

  pairwise_file <- file.path(lidar_object_dir, paste0(sample_name, "_lidardata_pairwise.rds"))
  pairwise_score <- NULL
  if (file.exists(pairwise_file)) {
    pairwise_object <- readRDS(pairwise_file)
    pairwise_score <- pairwise_object@Lidarscore@pairwise_score
    rm(pairwise_object)
  }
  if (is.null(pairwise_score) || !target_ligand %in% names(pairwise_score)) {
    pairwise_score <- tryCatch(tmp@Lidarscore@pairwise_score, error = function(e) NULL)
  }

  if(
    !is.null(pairwise_score) &&
    is.list(pairwise_score) &&
    target_ligand %in% names(pairwise_score)
  ){
    pairwise_score_list[[sample_name]] <- pairwise_score[[target_ligand]]
  }
}

availability <- data.frame(sample = sample_names_lidar,
  sender = sample_names_lidar %in% names(sender_score_list),
  receiver = sample_names_lidar %in% names(receiver_score_list),
  pairwise = sample_names_lidar %in% names(pairwise_score_list))
write.csv(availability, file.path(table_dir, "EFNB2_score_availability.csv"), row.names = FALSE)
if (any(!availability$pairwise)) warning("Some samples lack precomputed EFNB2 pairwise scores; see availability table.")

saveRDS(
  sender_score_list,
  file.path(diffusion_dir, "EFNB2_sender_score_list.rds")
)

saveRDS(
  receiver_score_list,
  file.path(diffusion_dir, "EFNB2_receiver_score_list.rds")
)

saveRDS(
  pairwise_score_list,
  file.path(diffusion_dir, "EFNB2_pairwise_score_list.rds")
)

## Save session info----

writeLines(capture.output(sessionInfo()), file.path(log_dir, "02_collect_LiDAR_results_sessionInfo.txt"))
