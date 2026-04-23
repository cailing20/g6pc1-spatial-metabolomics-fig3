rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

scripts <- c(
  "reproducibility/fig3_maldi/scripts/00_build_smlip_macroscopic_mask_from_g6p.R",
  "reproducibility/fig3_maldi/scripts/01_build_smlip_pca_masked_matrix.R",
  "reproducibility/fig3_maldi/scripts/02_build_glycogen_macroscopic_mask.R",
  "reproducibility/fig3_maldi/scripts/03_render_fig3_smlip_matched.R",
  "reproducibility/fig3_maldi/scripts/04_render_fig3_glycogen_matched.R"
)

for (script in scripts) {
  sys.source(script, envir = globalenv())
}
