rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

library(data.table)

source("reproducibility/fig3_maldi/scripts/mask_helpers.R")
source("reproducibility/fig3_maldi/scripts/fig3_config.R")

dir_create("reproducibility", "fig3_maldi", "derived", "Glc")

glycans <- fread("pbp/glycans_pbp.csv")
glycogen <- fread("pbp/glycogen_pbp.csv")
dat <- cbind(glycans[, -(1:8), with = FALSE], glycogen[, -(1:8), with = FALSE])
meta <- data.table(glycogen[, c("x", "y", "tissue_id"), with = FALSE])

plot_tissue_for_mask <- function(tis) {
  dat_sub <- log10(as.matrix(dat[meta$tissue_id == tis]) + 1)
  dat_sub <- dat_sub[, which(colSums(dat_sub == 0) / nrow(dat_sub) < .01), drop = FALSE]
  dat_sub[] <- scale(dat_sub)
  meta_sub <- meta[tissue_id == tis]
  pc <- prcomp(dat_sub)$x[, 1:3]
  meta_sub[, m := rowSums(dat_sub)]
  pc[, "PC1"] <- sign(cor.test(meta_sub$m, pc[, "PC1"])$estimate) * pc[, "PC1"]
  data.table(meta_sub, pc)
}

result_list <- list()
for (tis in unique(glycogen_mask_params$id)) {
  tissue_df <- plot_tissue_for_mask(tis)
  cfg <- glycogen_mask_params[id == tis]
  result_list[[tis]] <- with(cfg, create_vessel_mask_simple(tissue_df, seed_percentile = seed, mask_percentile = 70, min_density = .1, min_component_size = 10, neg.mask = TRUE))
}

saveRDS(result_list, "reproducibility/fig3_maldi/derived/Glc/macroscopic_mask.rds")
