# Evaluate IL1B signaling predictions against transferred experimental labels using ROC curves.

library(Seurat)
library(qs)
library(ggplot2)
library(dplyr)
library(pROC)
library(ggsci)

seu_anno <- qread("HumanST/1_Preprocess/anno_ACH0011.qs")
output_dir <- "HumanST/5_ROC"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fibtype = ifelse(seu_anno$celltype_noprolif == "Fib", TRUE, FALSE)

label <- read.csv("HumanST/5_ROC/transfer_label.csv")
label <- align_spot_rows(label, colnames(seu_anno)[fibtype], "transfer_label.csv")
label$FAP = ifelse(label$FAP =="Isotype_Pos", "IL1B", "Control")
label$IL1BmAb = ifelse(label$IL1BmAb =="Isotype", "IL1B", "Control")

all_results <- read_benchmark("HumanST/3_Benchmark/all_result.csv", colnames(seu_anno))
all_results_imp <- read_benchmark("HumanST/3_Benchmark/all_result_imp.csv", colnames(seu_anno))
stopifnot(identical(names(all_results), names(all_results_imp)))

response = c("NHDF", "FAP", "IL1BmAb")
predictors = colnames(all_results)

npg_cols <- pal_npg("nrc", alpha = 0.6)(length(predictors))
npg_cols_rev <- rev(npg_cols)

run_roc_analysis <- function(result_df, suffix){

  auc_values = list()
  roc_list = list()
  p_list = list()

  for (i in response){

    one_response = pull(label, i)
    all_results_fib = result_df[fibtype,]

    roc_list[[i]] <- lapply(predictors, function(pred) {
      roc(response = one_response,
          predictor = pull(all_results_fib, pred),
          levels = c("Control", "IL1B"),
          direction = "<")
    })

    names(roc_list[[i]]) <- predictors

    plot_data <- do.call(rbind, lapply(predictors, function(pred) {
      data.frame(
        Sensitivity = roc_list[[i]][[pred]]$sensitivities,
        Specificity = roc_list[[i]][[pred]]$specificities,
        Predictor = pred
      )
    }))

    plot_data$`1-Specificity` <- 1 - plot_data$Specificity
    plot_data$Predictor <- factor(plot_data$Predictor, levels = predictors)

    auc_values[[i]] <- sapply(roc_list[[i]], function(x) round(auc(x), 3))
    legend_labels <- paste0(names(auc_values[[i]]),
                            " (AUC = ", auc_values[[i]], ")")

    p_list[[i]] <- ggplot(plot_data,
                          aes(x = `1-Specificity`,
                              y = Sensitivity,
                              color = Predictor)) +
      geom_line(size = 1.5) +
      geom_abline(intercept = 0, slope = 1,
                  linetype = "dashed", color = "gray60") +
      labs(x = "1 - Specificity (False Positive Rate)",
           y = "Sensitivity (True Positive Rate)",
           color = "Methods") +
      scale_color_manual(values = npg_cols_rev,
                         labels = legend_labels) +
      theme_Lidar1(ratio = 1) +
      theme(legend.position = "right",
            plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 14)  )

    ggsave(
      filename = file.path(output_dir, paste0("ROC_", i, "_", suffix, ".pdf")),
      plot = p_list[[i]],
      width = 7,
      height = 6
    )

    write.csv(
      plot_data,
      file = file.path(output_dir, paste0("ROC_data_", i, "_", suffix, ".csv")),
      row.names = FALSE
    )
  }

  return(list(p_list = p_list,
              auc_values = auc_values,
              roc_list = roc_list))
}

# Original scores
res1 <- run_roc_analysis(all_results, "")

# Imputed scores
res2 <- run_roc_analysis(all_results_imp, "imp")

# Record the software environment.
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path("logs", "HumanST_06_ROC_sessionInfo.txt"))
