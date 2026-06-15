rm(list = ls())
gc()

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) == 0) stop("Could not determine script path from commandArgs().")
  normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/")
}

script_path <- get_script_path()
script_dir <- dirname(script_path)
bundle_dir <- dirname(script_dir)
root_dir <- dirname(dirname(bundle_dir))
setwd(root_dir)

source(file.path("reproducibility", "fig3_maldi", "scripts", "fig3_helpers.R"))

library(data.table)
library(openxlsx)
library(RColorBrewer)

dir_create("reproducibility", "fig3_maldi", "output", "smlip")

smlip_path <- pick_first_existing(c(
  "reproducibility/fig3_maldi/derived/smlip_PC/smlip_with_mask.csv",
  "work/smlip_PC/smlip_with_mask.csv"
))
mask_path <- pick_first_existing(c(
  "reproducibility/fig3_maldi/derived/smlip_PC/macroscopic_mask.rds",
  "work/smlip_PC/macroscopic_mask.rds"
))

smlip <- fread(smlip_path)
smlip_tic <- fread("pbp/smlip_tic.csv")
smlip <- smlip_tic[smlip, on = .(x, y)]
smlip[, tic.factor := tic.factor / mean(tic.factor)]
dat <- apply(as.matrix(smlip[, -(1:6), with = FALSE]), 2, function(x) x / smlip$tic.factor)
dat_scale <- scale(log10(dat + 1))
mask_list <- readRDS(mask_path)
meta <- smlip[, 1:6, with = FALSE]

mask_tissue <- function(tis) {
  dat_sub <- dat_scale[which(meta$tissue_id == tis), , drop = FALSE]
  meta_sub <- data.table(meta[tissue_id == tis], G6P = dat_sub[, "Glucose.6.phosphate"])
  meta_sub[paste(x, y) %in% with(mask_list[[tis]]$neg$vessel_mask_df[which(vessel_mask)], paste(x, y)), include := FALSE]
  meta_sub
}

plot_meta <- rbindlist(lapply(unique(smlip$tissue_id), mask_tissue))
smlip[, (colnames(dat_scale)) := as.data.table(dat_scale)]
nice_names <- clean_names(colnames(smlip)[-(1:6)])
setnames(smlip, old = colnames(smlip)[-(1:6)], new = nice_names)

tiles <- make_candidate_tiles(data.table(plot_meta[, .(x, y, tissue_id, include)]))
tiles[, tissue_id := gsub("_set2", "", tissue_id)]
smlip[, tissue_id := gsub("_set2", "", tissue_id)]
plot_meta[, tissue_id := gsub("_set2", "", tissue_id)]

smlip <- assign_tiles(smlip, tiles)
smlip_m <- smlip[!is.na(tile_key), lapply(.SD, median), by = .(tissue_id, tile_key), .SDcols = match(nice_names, colnames(smlip))]
pca <- prcomp(smlip_m[, -(1:2), with = FALSE], center = TRUE, scale. = TRUE)
pca_df <- data.table(smlip_m[, 1:2], pca$x[, 1:4])

set.seed(28)
sample_tiles <- smlip_m[, sample(tile_key, 10, replace = FALSE), by = tissue_id]
pca_df[, sampled := tile_key %in% sample_tiles$V1]

smlip_m_sampled <- smlip_m[tile_key %in% sample_tiles$V1]
smlip_sample <- smlip_m_sampled[, .(tissue_id, tile_key)]
heatmap_mat <- as.matrix(smlip_m_sampled[, -(1:2), with = FALSE])
heatmap_mat[] <- apply(heatmap_mat, 2, scale)
smlip_sample[, tile_key := factor(tile_key, levels = smlip_sample[order(rowSums(heatmap_mat))][["tile_key"]])]
new_order <- with(smlip_sample, order(tissue_id, tile_key))

heatmap_tiles <- data.table(
  heatmap_order = seq_len(length(new_order)),
  smlip_sample[new_order]
)
heatmap_tiles <- cbind(heatmap_tiles, as.data.table(heatmap_mat[new_order, , drop = FALSE]))

feature_annotation <- as.data.table(flag_lipids(colnames(heatmap_mat)))
setnames(feature_annotation, c("feature", "is_lipid"))
feature_annotation[, feature_group := ifelse(is_lipid, "lipid", "small molecule")]
feature_annotation[, highlighted_in_heatmap := feature == "Glucose-6-phosphate"]

tile_matrix_for_pca <- copy(smlip_m)
tile_matrix_for_pca[, sampled_for_heatmap := tile_key %in% sample_tiles$V1]

sampled_tile_metadata <- merge(
  sample_tiles[, .(tissue_id, tile_key = V1)],
  tiles[, .(tissue_id, tile_key, xmin, xmax, ymin, ymax)],
  by = c("tissue_id", "tile_key"),
  all.x = TRUE
)
sampled_tile_metadata[, heatmap_order := match(tile_key, heatmap_tiles$tile_key)]
setcolorder(sampled_tile_metadata, c("tissue_id", "tile_key", "heatmap_order", "xmin", "xmax", "ymin", "ymax"))

readme_sheet <- data.table(
  item = c(
    "Workbook purpose",
    "Source script",
    "Processed input matrix",
    "TIC normalization",
    "Pixel transform before tiling",
    "Tile summary used for PCA",
    "PCA input sheet",
    "PCA scores sheet",
    "Heatmap sheet",
    "Sampled tiles per tissue"
  ),
  value = c(
    "Supplemental MALDI-ToF small-molecule data used to generate the Fig. 3 PCA and heatmap panels.",
    "reproducibility/fig3_maldi/scripts/03_render_fig3_smlip_matched.R",
    smlip_path,
    "pbp/smlip_tic.csv merged by x and y; tic.factor centered to mean 1; feature intensities divided by tic.factor.",
    "Pixel-level values transformed as scale(log10(TIC-normalized intensity + 1)).",
    "Median of transformed pixel values within each retained 500 x 500 tile.",
    "TileMatrix_PCA contains the tile-level matrix used for PCA, before prcomp centering/scaling.",
    "PCA_Scores contains PC1-PC4 and flags the tiles sampled for the heatmap.",
    "HeatmapTiles_Scaled contains the sampled tiles after per-feature scaling used in the heatmap panel.",
    "10 sampled tiles per tissue, matching the manuscript-style heatmap workflow."
  )
)

wb <- createWorkbook()
addWorksheet(wb, "README")
writeData(wb, "README", readme_sheet)

addWorksheet(wb, "TileMatrix_PCA")
writeData(wb, "TileMatrix_PCA", tile_matrix_for_pca)

addWorksheet(wb, "PCA_Scores")
writeData(wb, "PCA_Scores", pca_df)

addWorksheet(wb, "SampledTiles")
writeData(wb, "SampledTiles", sampled_tile_metadata)

addWorksheet(wb, "HeatmapTiles_Scaled")
writeData(wb, "HeatmapTiles_Scaled", heatmap_tiles)

addWorksheet(wb, "FeatureAnnotation")
writeData(wb, "FeatureAnnotation", feature_annotation)

freezePane(wb, "TileMatrix_PCA", firstRow = TRUE, firstCol = TRUE)
freezePane(wb, "PCA_Scores", firstRow = TRUE, firstCol = TRUE)
freezePane(wb, "SampledTiles", firstRow = TRUE, firstCol = TRUE)
freezePane(wb, "HeatmapTiles_Scaled", firstRow = TRUE, firstCol = TRUE)
freezePane(wb, "FeatureAnnotation", firstRow = TRUE, firstCol = TRUE)

setColWidths(wb, "README", cols = 1:2, widths = c(28, 120))
setColWidths(wb, "SampledTiles", cols = 1:7, widths = "auto")
setColWidths(wb, "PCA_Scores", cols = 1:8, widths = "auto")

out_xlsx <- file.path("reproducibility", "fig3_maldi", "output", "smlip", "Fig3_small_molecule_PCA_heatmap_supplement.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

fwrite(tile_matrix_for_pca, file.path("reproducibility", "fig3_maldi", "output", "smlip", "Fig3_small_molecule_tile_matrix_for_pca.csv"))
fwrite(pca_df, file.path("reproducibility", "fig3_maldi", "output", "smlip", "Fig3_small_molecule_pca_scores.csv"))
fwrite(heatmap_tiles, file.path("reproducibility", "fig3_maldi", "output", "smlip", "Fig3_small_molecule_heatmap_tiles_scaled.csv"))
