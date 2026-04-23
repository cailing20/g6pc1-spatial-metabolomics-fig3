rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

library(data.table)
library(mclust)

dir_create("reproducibility", "fig3_maldi", "derived", "smlip_PC")

smlip <- fread("pbp/smlip_pbp.csv")
smlip <- smlip[grep("set2", tissue_id)]

dat <- smlip[, -(1:8), with = FALSE]
pca <- prcomp(dat, scale. = TRUE, center = TRUE)
mask_df <- data.table(smlip[, c("x", "y", "tissue_id"), with = FALSE], pca$x[, 2:4])

mask_df[, c("class", "uncertainty") := {
  fit <- Mclust(cbind(PC2, PC3, PC4), G = 3)
  list(fit$classification, fit$uncertainty)
}, by = tissue_id]

top_class <- mask_df[order(-y), , by = tissue_id][!duplicated(tissue_id)][, .(tissue_id, class)]
top_class[, new.class := 3]
other_classes <- mask_df[!paste(tissue_id, class) %in% with(top_class, paste(tissue_id, class)), .N, by = .(class, tissue_id)][order(tissue_id, -N)]
other_classes[, new.class := rep(2:1, times = 4)]
class_ref <- rbind(top_class, other_classes[, .(tissue_id, class, new.class)])
class_ref[, ind := paste(tissue_id, class)]
mask_df[, new.class := class_ref[match(paste(mask_df$tissue_id, mask_df$class), ind)][["new.class"]]]

mask_df[new.class == 1, uncertainty.cluster := Mclust(uncertainty, G = 2, modelNames = "E")$classification, by = tissue_id]
mask_df[uncertainty.cluster == 2 & new.class == 1, new.class := 2]
mask_df[, include := new.class == 2]
mask_df <- mask_df[, .(x, y, tissue_id, new.class, include)]

fwrite(data.table(mask_df, smlip[, -(1:8), with = FALSE]), "reproducibility/fig3_maldi/derived/smlip_PC/smlip_with_mask.csv")
