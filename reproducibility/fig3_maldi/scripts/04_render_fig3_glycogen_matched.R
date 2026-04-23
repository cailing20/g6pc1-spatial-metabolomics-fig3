rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

library(data.table)
library(ComplexHeatmap)
library(ggplot2)
library(RColorBrewer)
library(patchwork)
library(grid)

dir_create("reproducibility", "fig3_maldi", "output", "glycogen_glycans")

mask_path <- pick_first_existing(c(
  "reproducibility/fig3_maldi/derived/Glc/macroscopic_mask.rds",
  "work/Glc/macroscopic_mask.rds"
))

glc <- fread("pbp/glycogen_pbp.csv")
mask_list <- readRDS(mask_path)
select_set2 <- grep("set2_1", names(mask_list), value = TRUE)
mask_list <- mask_list[select_set2]
glc <- glc[tissue_id %in% select_set2]

glc_names <- colnames(glc)
new_names <- gsub("^X", "", gsub("_1$", "", glc_names))
name_ref <- data.table(original = glc_names, new = new_names)
name_ref[new %in% name_ref[, .N, by = new][N == 2][["new"]], new := original]
setnames(glc, name_ref$original, name_ref$new)

names(mask_list) <- gsub("_set2_1|_Ctr", "", names(mask_list))
glc[, tissue_id := gsub("_set2_1|_Ctr", "", tissue_id)]

mask_df <- rbindlist(lapply(mask_list, function(x) x$vessel_mask_df[, c("x", "y", "tissue_id", "vessel_mask")]))
mask_df[, tissue_id := gsub("_set2_1|_Ctr", "", tissue_id)]
meta <- glc[, .(x, y, tissue_id)]
meta <- mask_df[meta, on = .(x, y, tissue_id)]
meta[, include := !vessel_mask]

grd_col <- rev(brewer.pal(9, "Spectral"))
tis_col <- structure(brewer.pal(4, "Set1"), names = sort(unique(meta$tissue_id)))
dat <- as.matrix(glc[, -(1:8), with = FALSE])
dat_scale <- log10(dat[which(!meta$vessel_mask), , drop = FALSE] + 1)

tiles <- make_candidate_tiles(data.table(meta[, .(x, y, tissue_id, include)]))
glc <- assign_tiles(glc, tiles)
glc <- data.table(include = meta$include, glc)

glc_m <- glc[!is.na(tile_key), lapply(.SD, function(x) mean(log2(x + 1))), by = .(tissue_id, tile_key), .SDcols = match(colnames(dat_scale), colnames(glc))]
input_mat <- as.matrix(glc_m[, -(1:2), with = FALSE])
input_mat <- input_mat[, which(colSums(input_mat == 0) < nrow(input_mat) / 2), drop = FALSE]
pca <- prcomp(input_mat, center = TRUE, scale. = TRUE)
pca_df <- data.table(glc_m[, 1:2], pca$x[, 1:4])
glc_m <- glc_m[, c(1:2, match(colnames(input_mat), colnames(glc_m))), with = FALSE]

set.seed(1)
sample_tiles <- glc_m[, sample(tile_key, 10, replace = FALSE), by = tissue_id]
pca_df[, sampled := tile_key %in% sample_tiles$V1]

pdf("reproducibility/fig3_maldi/output/glycogen_glycans/glycogen_tile_level_PC1PC2_small.pdf", width = 2, height = 2.2)
print(
  ggplot(pca_df, aes(x = PC1, y = PC2, color = tissue_id, alpha = sampled, size = sampled)) +
    geom_point() +
    theme_bw() +
    scale_color_manual(values = tis_col) +
    scale_size_manual(values = c("TRUE" = 1, "FALSE" = .4)) +
    theme(legend.position = "none") +
    ggtitle("Glycogen PCA")
)
dev.off()

pdf("reproducibility/fig3_maldi/output/glycogen_glycans/select_glycogen_with_grids2.pdf", width = 8, height = 3)
print(
  ggplot() +
    geom_point(data = data.table(meta[which(!vessel_mask)], feature_value = dat_scale[, "1175"]), aes(x = x, y = y, color = feature_value), size = .1) +
    geom_rect(data = tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "black", linewidth = .1, inherit.aes = FALSE) +
    geom_rect(data = tiles[tile_key %in% sample_tiles$V1], aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "red", linewidth = .5, inherit.aes = FALSE) +
    geom_text(data = meta[which(!vessel_mask), median(x), by = tissue_id], aes(x = V1, y = max(meta$y) * 1.1, label = tissue_id), inherit.aes = FALSE) +
    scale_color_gradientn(colours = grd_col, limits = quantile(dat_scale[, "1175"], c(.01, .99), na.rm = TRUE), oob = scales::squish) +
    theme_void() +
    theme(legend.position = "none") +
    ggtitle("1175 (Glycogen)")
)
dev.off()

open_png_device("reproducibility/fig3_maldi/output/glycogen_glycans/select_glycogen_with_grids2_preview.png", width = 8, height = 3, res = 300, unit = "in")
print(
  ggplot() +
    geom_point(data = data.table(meta[which(!vessel_mask)], feature_value = dat_scale[, "1175"]), aes(x = x, y = y, color = feature_value), size = .1) +
    geom_rect(data = tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "black", linewidth = .1, inherit.aes = FALSE) +
    geom_rect(data = tiles[tile_key %in% sample_tiles$V1], aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, color = "red", linewidth = .5, inherit.aes = FALSE) +
    geom_text(data = meta[which(!vessel_mask), median(x), by = tissue_id], aes(x = V1, y = max(meta$y) * 1.1, label = tissue_id), inherit.aes = FALSE) +
    scale_color_gradientn(colours = grd_col, limits = quantile(dat_scale[, "1175"], c(.01, .99), na.rm = TRUE), oob = scales::squish) +
    theme_void() +
    theme(legend.position = "none") +
    ggtitle("1175 (Glycogen)")
)
dev.off()

if (requireNamespace("cowplot", quietly = TRUE)) {
  pdf("reproducibility/fig3_maldi/output/glycogen_glycans/genotype_legend.pdf", width = 6, height = 1)
  legend_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = tissue_id, alpha = sampled)) +
    geom_point() +
    scale_color_manual(values = tis_col) +
    theme_bw() +
    theme(legend.position = "top") +
    guides(colour = guide_legend(override.aes = list(size = 3)))
  grid::grid.newpage()
  grid::grid.draw(cowplot::get_legend(legend_plot))
  dev.off()
}

glc_m_sampled <- glc_m[tile_key %in% sample_tiles$V1]
glc_sample <- glc_m_sampled[, .(tissue_id, tile_key)]
glc_m_sampled <- as.matrix(glc_m_sampled[, -(1:2), with = FALSE])
glc_m_sampled[] <- apply(glc_m_sampled, 2, scale)
glc_sample[, tile_key := factor(tile_key, levels = glc_sample[order(rowSums(glc_m_sampled))][["tile_key"]])]
new_order <- with(glc_sample, order(tissue_id))
glc_m_sampled <- glc_m_sampled[new_order, colnames(input_mat), drop = FALSE]

rn <- rownames(t(glc_m_sampled))
row_fontsize <- ifelse(rn == "1175", 14, 8)
row_fontface <- ifelse(rn == "1175", "bold", "plain")
row_color <- ifelse(rn == "1175", "red", "black")

pdf("reproducibility/fig3_maldi/output/glycogen_glycans/glycogen_hm_highlight.pdf", width = 2.8, height = 3.4)
draw(
  Heatmap(
    t(glc_m_sampled),
    top_annotation = HeatmapAnnotation(which = "column", df = glc_sample[new_order, 1, with = FALSE], col = list(tissue_id = tis_col), show_legend = FALSE),
    name = "z",
    cluster_columns = FALSE,
    row_names_gp = gpar(fontsize = row_fontsize, fontface = row_fontface, col = row_color)
  ),
  padding = unit(c(5, 2, 2, 2), "mm")
)
dev.off()
