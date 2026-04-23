rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

library(data.table)

source("reproducibility/fig3_maldi/scripts/mask_helpers.R")
source("reproducibility/fig3_maldi/scripts/fig3_config.R")

dir_create("reproducibility", "fig3_maldi", "derived", "smlip_PC")
dir_create("reproducibility", "fig3_maldi", "derived", "smlip_PC", "qc")

smlip <- fread("pbp/smlip_pbp.csv")
meta <- data.table(smlip[, c("x", "y", "tissue_id"), with = FALSE])

plot_tissue_for_mask <- function(tis) {
  dat_sub <- log10(as.matrix(smlip[tissue_id == tis, -(1:8), with = FALSE]) + 1)
  dat_sub <- dat_sub[, which(colSums(dat_sub == 0) / nrow(dat_sub) < .01), drop = FALSE]
  dat_sub[] <- scale(dat_sub)
  meta_sub <- meta[tissue_id == tis]
  pc <- stats::prcomp(dat_sub)$x[, 1:3]
  pc[, "PC1"] <- dat_sub[, "Glucose.6.phosphate"]
  data.table(meta_sub, pc)
}

result_list <- list()
for (tis in unique(smlip_g6p_mask_params$id)) {
  tissue_df <- plot_tissue_for_mask(tis)
  pos_cfg <- smlip_g6p_mask_params[id == tis & mode == "pos"]
  neg_cfg <- smlip_g6p_mask_params[id == tis & mode == "neg"]

  result_pos <- with(pos_cfg, create_vessel_mask_simple(tissue_df, seed_percentile = seed, mask_percentile = mask, min_density = min.dens, min_component_size = min_size))
  result_neg <- with(neg_cfg, create_vessel_mask_simple(tissue_df, seed_percentile = seed, mask_percentile = mask, min_density = min.dens, min_component_size = min_size, neg.mask = TRUE))

  plot_vessel_mask_steps(result_pos, save_file = file.path("reproducibility", "fig3_maldi", "derived", "smlip_PC", "qc", paste0(tis, "_step1_pos.png")))
  plot_vessel_mask_steps(result_neg, neg = TRUE, save_file = file.path("reproducibility", "fig3_maldi", "derived", "smlip_PC", "qc", paste0(tis, "_step1_neg.png")))

  result_list[[tis]] <- list(pos = result_pos, neg = result_neg)
}

saveRDS(result_list, "reproducibility/fig3_maldi/derived/smlip_PC/macroscopic_mask.rds")
