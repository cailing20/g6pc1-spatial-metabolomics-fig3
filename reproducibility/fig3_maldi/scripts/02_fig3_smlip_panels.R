rm(list = ls())
gc()

root_dir <- normalizePath(file.path(getwd(), "reproducibility", "fig3_maldi", "..", ".."), winslash = "/")
setwd(root_dir)

library(data.table)
library(ComplexHeatmap)
library(ggplot2)
library(RColorBrewer)

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")

smlip <- fread("work/smlip_PC/smlip_with_mask.csv")
smlip_tic <- fread("pbp/smlip_tic.csv")
mask_list <- readRDS("work/smlip_PC/macroscopic_mask.rds")

smlip <- smlip_tic[smlip, on = .(x, y)]
smlip[, tic.factor := tic.factor / mean(tic.factor)]

raw_mat <- as.matrix(smlip[, -(1:6), with = FALSE])
tic_normalized <- apply(raw_mat, 2, function(x) x / smlip$tic.factor)
scaled_mat <- scale(log10(tic_normalized + 1))

meta <- smlip[, 1:6, with = FALSE]

build_g6p_meta <- function(tis) {
  scaled_sub <- scaled_mat[meta$tissue_id == tis, , drop = FALSE]
  meta_sub <- data.table(meta[tissue_id == tis], G6P = scaled_sub[, "Glucose.6.phosphate"])
  masked_xy <- with(mask_list[[tis]]$neg$vessel_mask_df[which(vessel_mask)], paste(x, y))
  meta_sub[paste(x, y) %in% masked_xy, include := FALSE]
  meta_sub
}

g6p_meta <- rbindlist(lapply(unique(smlip$tissue_id), build_g6p_meta))

smlip[, (colnames(scaled_mat)) := as.data.table(scaled_mat)]
clean_names_vec <- clean_names(colnames(smlip)[-(1:6)])
setnames(smlip, old = colnames(smlip)[-(1:6)], new = clean_names_vec)

grd_col <- rev(brewer.pal(9, "Spectral"))
tis_col <- structure(brewer.pal(4, "Set1"), names = sort(unique(gsub("_set2", "", smlip$tissue_id))))

plot_g6p <- function(quantile_trim = 0.01) {
  ggplot() +
    geom_point(
      data = g6p_meta[which(include)],
      mapping = aes(x = x, y = y, color = G6P),
      size = 0.1
    ) +
    geom_text(
      data = g6p_meta[, .(label_x = median(x), label_y = max(g6p_meta$y) * 1.05), by = tissue_id],
      mapping = aes(x = label_x, y = label_y, label = gsub("_set2", "", tissue_id)),
      inherit.aes = FALSE
    ) +
    theme_void() +
    scale_color_gradientn(
      colours = grd_col,
      limits = quantile(g6p_meta$G6P, c(quantile_trim, 1 - quantile_trim), na.rm = TRUE),
      oob = scales::squish
    ) +
    theme(legend.position = "none")
}

tile_meta <- copy(g6p_meta)
tile_meta[, tissue_id := gsub("_set2", "", tissue_id)]
smlip_tiled <- copy(smlip)
smlip_tiled[, tissue_id := gsub("_set2", "", tissue_id)]

cand_tiles <- make_candidate_tiles(tile_meta)
tile_meta <- assign_tiles(tile_meta, cand_tiles)
smlip_tiled <- assign_tiles(smlip_tiled, cand_tiles)

tile_summary <- smlip_tiled[!is.na(tile_key), lapply(.SD, median), by = .(tissue_id, tile_key), .SDcols = match(clean_names_vec, colnames(smlip_tiled))]

tile_pca <- prcomp(tile_summary[, -(1:2), with = FALSE], center = TRUE, scale. = TRUE)
tile_pca_df <- data.table(tile_summary[, 1:2], tile_pca$x[, 1:4])

set.seed(28)
sample_tiles <- tile_summary[, sample(tile_key, 10, replace = FALSE), by = tissue_id]
tile_pca_df[, sampled := tile_key %in% sample_tiles$V1]

tile_heatmap_df <- tile_summary[tile_key %in% sample_tiles$V1]
tile_annot <- tile_heatmap_df[, .(tissue_id, tile_key)]
tile_heatmap_mat <- as.matrix(tile_heatmap_df[, -(1:2), with = FALSE])
tile_heatmap_mat[] <- apply(tile_heatmap_mat, 2, scale)
tile_annot[, tile_key := factor(tile_key, levels = tile_annot[order(rowSums(tile_heatmap_mat)), tile_key])]
new_order <- with(tile_annot, order(tissue_id, tile_key))

dir.create("reproducibility/fig3_maldi/output", showWarnings = FALSE, recursive = TRUE)

pdf("reproducibility/fig3_maldi/output/fig3_g6p_spatial.pdf", width = 8, height = 3)
print(plot_g6p(0.01))
dev.off()

pdf("reproducibility/fig3_maldi/output/fig3_smlip_tile_pca.pdf", width = 4, height = 2.8)
print(
  ggplot(tile_pca_df, aes(x = PC1, y = PC2, color = tissue_id, alpha = sampled)) +
    geom_point() +
    theme_bw() +
    scale_color_manual(values = tis_col)
)
dev.off()

pdf("reproducibility/fig3_maldi/output/fig3_smlip_tile_heatmap.pdf", width = 3.4, height = 11.3)
draw(
  Heatmap(
    t(tile_heatmap_mat[new_order, , drop = FALSE]),
    top_annotation = HeatmapAnnotation(
      which = "column",
      df = tile_annot[new_order, 1, with = FALSE],
      col = list(tissue_id = tis_col),
      show_legend = FALSE
    ),
    name = "z",
    cluster_columns = FALSE,
    row_split = factor(
      ifelse(flag_lipids(colnames(tile_heatmap_mat))[, "is_lipid"], "lipid", "small molecule"),
      levels = c("small molecule", "lipid")
    )
  )
)
dev.off()
