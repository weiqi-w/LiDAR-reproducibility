# Define generation of 100 independently assigned ligand response profiles.

generate_incorrect_ligand <- function(cell_pos_label) {
  cell_pos_label <- cell_pos_label[, c("cell", "x", "y", "sim_clusters")]

  ncell <- nrow(cell_pos_label)
  nligand = 100
  nreceptor = 100


  ligandname = paste0("Ligand_", 1:nligand)
  receptorname = paste0("Receptor_", 1:nreceptor)

  clusters <- 0:25
  stopifnot(all(cell_pos_label$sim_clusters %in% as.character(clusters)))
  n_sets <- nligand

  group_list <- lapply(seq_len(n_sets), function(i) {
    perm <- sample(clusters)

    sender <- perm[1:10]
    receiver <- perm[11:20]
    # The six remaining clusters are non-interacting.

    data.frame(
      sim_clusters = clusters,
      label = factor(
        ifelse(clusters %in% sender, "Sender",
               ifelse(clusters %in% receiver, "Receiver",
                      "Non-interacting")),
        levels = c("Sender", "Receiver", "Non-interacting")
      )
    )
  })

  label_list = list()
  for (i in seq_len(n_sets)) {
    label_df <- group_list[[i]]

    label_df$sim_clusters = as.character(label_df$sim_clusters)
    cell_pos_newlabel <- left_join(
      cell_pos_label,
      label_df,
      by = "sim_clusters"
    )

    cell_pos_newlabel <- align_sim_positions(cell_pos_label, cell_pos_newlabel)
    cell_pos_newlabel$Label <- smooth_clusters(
      x = cell_pos_newlabel$x,
      y = cell_pos_newlabel$y,
      cluster = cell_pos_newlabel$label,
      k = 30,
      threshold = 0.6
    )

    label_list[[i]] = cell_pos_newlabel$Label
  }


  # Simulate Gene expression----

  gene_expression_list = list()

  for (i in seq_len(n_sets)) {

    label_df <- label_list[[i]]

    current_ligandname   <- paste0("Ligand_", i)
    current_receptorname <- paste0("Receptor_", i)

    gene_expression <- matrix(
      0,
      nrow = ncell,
      ncol = 2,
      dimnames = list(
        cell_pos_label$cell,
        c(current_ligandname, current_receptorname)
      )
    )

    # Sender cells: ligand
    idx_sender <- which(label_df == "Sender")
    gene_expression[idx_sender, current_ligandname] <-
      simulate_expr(length(idx_sender), meanlog = 0, sdlog = 0.6)

    # Receiver cells: receptor
    idx_receiver <- which(label_df == "Receiver")
    gene_expression[idx_receiver, current_receptorname] <-
      simulate_expr(length(idx_receiver), meanlog = 0, sdlog = 0.6)

    gene_expression_list[[i]] <- gene_expression
  }

  expr_all <- do.call(cbind, gene_expression_list)


  # Initialize the simulated LiDAR object.
  lidardata <- new_sim_lidardata(expr_all, cell_pos_label, ligandname, receptorname)

  # Calculate cell distances ----
  lidardata <- CalcLigandDist(lidardata,
                              dist_threshold = 10,
                              distance_bin = 5,
                              include_self = TRUE, RealDist = FALSE)

  # Simulate ligand-specific distance-decay profiles ----

  par1_short <- rnorm(nligand/2, mean = 0.2, sd = 0.03)
  par1_long  <- rnorm(nligand/2, mean = 0.5, sd = 0.05)
  par1_list <- c(par1_short, par1_long)
  par2_list <- runif(nligand, min = 2, max = 5)

  ligand_dist = lidardata@Diffusion@ligand_dist
  dist_threshold = lidardata@Diffusion@dist_threshold

  dist <- 0:(dist_threshold - 1)

  ligand_conc_list = list()
  for (i in 1:nligand){
    current_ligand <- ligandname[i]
    par1 = par1_list[[i]]
    par2 = par2_list[[i]]

    one_ligand_diff = 1 / (1 + ((dist / (dist_threshold - 1)) / par1)^par2)

    # Calculate ligand exposure.

    one_ligand_diff_nor <- maxmin(one_ligand_diff)
    one_ligand_dist_full <- ligand_dist[current_ligand, , ]
    if (!is.null(rownames(one_ligand_dist_full))) {
      stopifnot(setequal(rownames(one_ligand_dist_full), cell_pos_label$cell), !anyDuplicated(rownames(one_ligand_dist_full)))
      one_ligand_dist_full <- one_ligand_dist_full[cell_pos_label$cell, , drop = FALSE]
    }
    predict_value_full <- one_ligand_dist_full %*% one_ligand_diff_nor
    ligand_conc <- PredLigandConc(predict_value_full)
    ligand_conc_list[[i]] <- ligand_conc
  }

  ligand_conc <- do.call(cbind, ligand_conc_list)
  rownames(ligand_conc) <- cell_pos_label$cell
  colnames(ligand_conc) = ligandname

  ligand_pred_list = list()
  for (i in 1:nligand){
    current_ligand <- ligandname[i]
    current_receptor = receptorname[i]
    one_receptor_exp = lidardata@ImputationData@receptor_exp[current_receptor, cell_pos_label$cell]

    one_receptor_ind = ifelse(one_receptor_exp > 0, 1, 0)

    # Apply receptor gating.

    one_ligand_conc <- ligand_conc[,current_ligand]
    one_ligand_pred = one_ligand_conc * one_receptor_ind

    ligand_pred_list[[i]] <- one_ligand_pred
  }

  ligand_pred <- do.call(cbind, ligand_pred_list)
  rownames(ligand_pred) <- cell_pos_label$cell
  colnames(ligand_pred) = ligandname

  # Receptor-gated responses with noise ----

  set.seed(123)

  noise_sd <- 0.1        # Log-scale noise SD.
  perm_frac <- 0.1      # Permute 10% of spatial units.

  ligand_pred_noise <- apply(
    ligand_pred,
    2,
    function(x) {
      noise_factor <- exp(rnorm(length(x), mean = 0, sd = noise_sd))
      x * noise_factor
    }
  )

  ligand_pred_noise_perm <- apply(
    ligand_pred_noise,
    2,
    function(x) {
      idx_perm <- sample(seq_along(x), size = floor(perm_frac * length(x)))

      x_perm <- x
      x_perm[idx_perm] <- sample(x[idx_perm])

      x_perm
    }
  )
  dimnames(ligand_pred_noise) <- dimnames(ligand_pred)
  dimnames(ligand_pred_noise_perm) <- dimnames(ligand_pred)
  pos_exp = cbind(cell_pos_label, ligand_pred_noise_perm)


  return(pos_exp)
}

# Generate controls on the spatial positions used for the single-ligand simulation.
set.seed(123)
control_positions <- readRDS("Plotdata/simulated_positions.rds")
qs::qsave(generate_incorrect_ligand(control_positions), "Plotdata/incorrect_ligand_responses.qs")

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "02_IncorrectLigand_sessionInfo.txt"))
