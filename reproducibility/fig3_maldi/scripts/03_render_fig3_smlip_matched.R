rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

library(data.table)
library(ComplexHeatmap)
library(ggplot2)
library(RColorBrewer)
library(grid)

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
grd_col <- rev(brewer.pal(9, "Spectral"))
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
tis_col <- structure(brewer.pal(4, "Set1"), names = sort(unique(pca_df$tissue_id)))

pdf("reproducibility/fig3_maldi/output/smlip/smlip_tile_PCA_tile_level_PC1PC2_small.pdf", width = 2.6, height = 2.2)
print(
  ggplot(pca_df, aes(x = PC1, y = PC2, color = tissue_id, alpha = sampled, size = sampled)) +
    geom_point() +
    theme_bw() +
    scale_color_manual(values = tis_col) +
    scale_size_manual(values = c("TRUE" = 1, "FALSE" = .4)) +
    theme(legend.position = "none") +
    ggtitle("small molecule/lipid PCA")
)
dev.off()

open_png_device("reproducibility/fig3_maldi/output/smlip/G6P_spatial_signal_masked.png", width = diff(range(plot_meta$x)) / 1E4 * 2, height = diff(range(plot_meta$y)) / 1E4 * 2, res = 300, unit = "in")
print(
  ggplot() +
    geom_point(data = plot_meta[which(include)], aes(x = x, y = y, color = G6P), size = .1) +
    geom_text(data = plot_meta[, median(x), by = tissue_id], aes(x = V1, y = max(plot_meta$y) * 1.05, label = tissue_id), inherit.aes = FALSE) +
    theme_void() +
    scale_color_gradientn(colours = grd_col, limits = quantile(plot_meta$G6P, c(.01, .99), na.rm = TRUE), oob = scales::squish) +
    theme(legend.position = "none")
)
dev.off()

pdf("reproducibility/fig3_maldi/output/smlip/G6P_with_grids2_0.01.pdf", width = 8, height = 3)
print(
  ggplot() +
    geom_point(data = plot_meta[which(include)], aes(x = x, y = y, color = G6P), size = .1) +
    geom_text(data = plot_meta[, median(x), by = tissue_id], aes(x = V1, y = max(plot_meta$y) * 1.05, label = tissue_id), inherit.aes = FALSE) +
    geom_rect(data = tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "black", linewidth = .1, inherit.aes = FALSE) +
    geom_rect(data = tiles[tile_key %in% sample_tiles$V1], aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "red", linewidth = .5, inherit.aes = FALSE) +
    theme_void() +
    scale_color_gradientn(colours = grd_col, limits = quantile(plot_meta$G6P, c(.01, .99), na.rm = TRUE), oob = scales::squish) +
    theme(legend.position = "none") +
    ggtitle("Glucose-6-phosphate")
)
dev.off()

open_png_device("reproducibility/fig3_maldi/output/smlip/G6P_with_grids2_0.01_preview.png", width = 8, height = 3, res = 300, unit = "in")
print(
  ggplot() +
    geom_point(data = plot_meta[which(include)], aes(x = x, y = y, color = G6P), size = .1) +
    geom_text(data = plot_meta[, median(x), by = tissue_id], aes(x = V1, y = max(plot_meta$y) * 1.05, label = tissue_id), inherit.aes = FALSE) +
    geom_rect(data = tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "black", linewidth = .1, inherit.aes = FALSE) +
    geom_rect(data = tiles[tile_key %in% sample_tiles$V1], aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "red", linewidth = .5, inherit.aes = FALSE) +
    theme_void() +
    scale_color_gradientn(colours = grd_col, limits = quantile(plot_meta$G6P, c(.01, .99), na.rm = TRUE), oob = scales::squish) +
    theme(legend.position = "none") +
    ggtitle("Glucose-6-phosphate")
)
dev.off()

smlip_m_sampled <- smlip_m[tile_key %in% sample_tiles$V1]
smlip_sample <- smlip_m_sampled[, .(tissue_id, tile_key)]
smlip_m_sampled <- as.matrix(smlip_m_sampled[, -(1:2), with = FALSE])
smlip_m_sampled[] <- apply(smlip_m_sampled, 2, scale)
smlip_sample[, tile_key := factor(tile_key, levels = smlip_sample[order(rowSums(smlip_m_sampled))][["tile_key"]])]
new_order <- with(smlip_sample, order(tissue_id, tile_key))

rn <- rownames(t(smlip_m_sampled[new_order, , drop = FALSE]))
row_fontsize <- ifelse(rn == "Glucose-6-phosphate", 10, 5)
row_fontface <- ifelse(rn == "Glucose-6-phosphate", "bold", "plain")
row_color <- ifelse(rn == "Glucose-6-phosphate", "red", "black")

pdf("reproducibility/fig3_maldi/output/smlip/tile_full_hm_long.pdf", width = 3.4, height = 11.3)
draw(
  Heatmap(
    t(smlip_m_sampled[new_order, , drop = FALSE]),
    top_annotation = HeatmapAnnotation(which = "column", df = smlip_sample[new_order, 1, with = FALSE], col = list(tissue_id = tis_col), show_legend = FALSE),
    column_names_gp = gpar(fontsize = 7),
    row_names_gp = gpar(fontsize = row_fontsize, fontface = row_fontface, col = row_color),
    name = "z",
    cluster_columns = FALSE,
    show_heatmap_legend = FALSE,
    row_split = factor(ifelse(flag_lipids(colnames(smlip_m_sampled))[["is_lipid"]], "lipid", "small molecule"), levels = c("small molecule", "lipid"))
  ),
  padding = unit(c(2, 2, 2, 5), "mm")
)
dev.off()
