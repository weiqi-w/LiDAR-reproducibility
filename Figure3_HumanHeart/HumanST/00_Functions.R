# Define helpers for barcode-aligned benchmark and validation inputs.
# Run from Figure3_HumanHeart/; execute this file before the HumanST analysis scripts.

library(LiDAR)

# Align scores using explicit spot identifiers.
align_spot_rows <- function(df, spot_ids, context) {
  spot_ids <- as.character(spot_ids)
  stopifnot(!anyNA(spot_ids), !anyDuplicated(spot_ids))
  candidates <- names(df)[vapply(df, function(x) {
    x <- as.character(x)
    length(x) == length(spot_ids) && !anyNA(x) &&
      !anyDuplicated(x) && setequal(x, spot_ids)
  }, logical(1))]
  if (length(candidates)) {
    idx <- match(spot_ids, as.character(df[[candidates[1]]]))
    out <- df[idx, , drop = FALSE]
    rownames(out) <- spot_ids
    return(out)
  }
  known <- intersect(names(df), c("spot_id", "barcode", "Barcode", "Cell", "cell", "cell_id", "barcode_sample"))
  if (length(known)) stop(context, ": barcode mismatch in ", known[1])
  if (.row_names_info(df, 1L) > 0L && !anyDuplicated(rownames(df)) && setequal(rownames(df), spot_ids)) {
    return(df[match(spot_ids, rownames(df)), , drop = FALSE])
  }
  stop(context, ": no matching spot IDs.")
}

read_benchmark <- function(path, spot_ids) {
  df <- read.csv(path, check.names = FALSE)
  methods <- c("COMMOT", "SpaTalk", "SpatialDM", "stLearn", "Receptor", "LiDAR")
  stopifnot(all(methods %in% names(df)))
  df <- align_spot_rows(df, spot_ids, path)
  df[, names(df) %in% methods, drop = FALSE]
}

# Load matched IL1B scores, myeloid distances and fibroblast annotations.
read_fibroblast_data <- function() {
  lidardata <- qs::qread("HumanST/2_LiDAR/lidardata_thres_10.qs")
  seu_anno <- qs::qread("HumanST/1_Preprocess/anno_ACH0011.qs")
  scores <- lidardata@Lidarscore@aggregated_score
  ids <- colnames(seu_anno)
  stopifnot(!anyNA(ids), !anyDuplicated(ids), !is.null(rownames(scores)),
            !anyDuplicated(rownames(scores)), setequal(ids, rownames(scores)),
            "IL1B" %in% colnames(scores))
  one_ligand_receiver <- log10(scores[ids, "IL1B"] + 1)
  cordata <- data.frame(spot_id = ids,
    receiver_score = log10(one_ligand_receiver + 1),
    distance = seu_anno$avg_crossgroup_dist3)
  keep <- !is.na(seu_anno$celltype_noprolif) & seu_anno$celltype_noprolif == "Fib" &
    is.finite(cordata$receiver_score) & is.finite(cordata$distance)
  cordata <- cordata[keep, , drop = FALSE]
  list(seu = seu_anno, data = cordata)
}

# Align a single spatial feature before plotting.
align_spatial_feature <- function(feature, ids) {
  stopifnot(!anyNA(ids), !anyDuplicated(ids))
  if (is.null(dim(feature))) {
    stopifnot(!is.null(names(feature)), !anyDuplicated(names(feature)), setequal(names(feature), ids))
    return(feature[ids])
  }
  stopifnot(!is.null(rownames(feature)), !anyDuplicated(rownames(feature)), setequal(rownames(feature), ids))
  feature[ids, , drop = FALSE]
}
