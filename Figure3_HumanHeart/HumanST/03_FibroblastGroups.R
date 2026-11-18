# Cluster fibroblasts using IL1B scores and myeloid distances.

library(Seurat)
library(qs)

fibroblast_input <- read_fibroblast_data()
cordata <- fibroblast_input$data
stopifnot(nrow(cordata) >= 2L, !anyDuplicated(cordata$spot_id),
          all(apply(cordata[, c("receiver_score", "distance")], 2, sd) > 0))
set.seed(123)
km <- kmeans(scale(cordata[, c("receiver_score", "distance")]), centers = 2)
high_group <- which.max(tapply(cordata$receiver_score, km$cluster, mean))
cordata$cluster <- ifelse(km$cluster == high_group, 2L, 1L)
write.csv(cordata, "HumanST/2_LiDAR/fibroblast_groups.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "HumanST/2_LiDAR/fibroblast_clustering_sessionInfo.txt")
