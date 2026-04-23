rm(list = ls())
gc()

root_dir <- normalizePath(file.path(getwd(), "reproducibility", "fig3_maldi", "..", ".."), winslash = "/")
setwd(root_dir)

library(data.table)
library(ComplexHeatmap)
library(ggplot2)
library(RColorBrewer)

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")

glycogen <- fread("pbp/glycogen_pbp.csv")
mask_list <- readRDS("work/Glc/macroscopic_mask.rds")

# The manuscript glycogen figure script used only the set2_1 sections.
selected_ids <- grep("set2_1", names(mask_list), value = TRUE)
mask_list <- mask_list[selected_ids]
glycogen <- glycogen[tissue_id %in% selected_ids]

glycogen_names <- colnames(glycogen)
clean_glycogen_names <- gsub("^X", "", gsub("_1$", "", glycogen_names))
name_ref <- data.table(original = glycogen_names, cleaned = clean_glycogen_names)
dups <- name_ref[, .N, by = cleaned][N == 2, cleaned]
name_ref[cleaned %in% dups, cleaned := original]
setnames(glycogen, name_ref$original, name_ref$cleaned)

names(mask_list) <- gsub("_set2_1|_Ctr", "", names(mask_list))
glycogen[, tissue_id := gsub("_set2_1|_Ctr", "", tissue_id)]

mask_df <- rbindlist(lapply(mask_list, function(x) x$vessel_mask_df[, c("x", "y", "tissue_id", "vessel_mask")]))
mask_df[, tissue_id := gsub("_set2_1|_Ctr", "", tissue_id)]

meta <- glycogen[, .(x, y, tissue_id)]
meta <- mask_df[meta, on = .(x, y, tissue_id)]
meta[, include := !vessel_mask]

grd_col <- rev(brewer.pal(9, "Spectral"))
tis_col <- structure(brewer.pal(4, "Set1"), names = sort(unique(meta$tissue_id)))

intensity_mat <- as.matrix(glycogen[, -(1:8), with = FALSE])
glycogen_log10 <- log10(intensity_mat[meta$include, , drop = FALSE] + 1)

plot_glycogen_1175 <- function(quantile_trim = 0.01) {
  feature <- "1175"
  plot_df <- data.table(meta[include == TRUE], value = glycogen_log10[, feature])
  ggplot(plot_df, aes(x = x, y = y, color = value)) +
    geom_point(size = 0.1) +
    geom_text(
      data = plot_df[, .(label_x = median(x), label_y = max(y) * 1.1), by = tissue_id],
      aes(x = label_x, y = label_y, label = tissue_id),
      inherit.aes = FALSE
    ) +
    theme_void() +
    scale_color_gradientn(
      colours = grd_col,
      limits = quantile(plot_df$value, c(quantile_trim, 1 - quantile_trim), na.rm = TRUE),
      oob = scales::squish
    ) +
    theme(legend.position = "none")
}

# Tile-level pseudobulk analysis
tile_meta <- copy(meta)
cand_tiles <- make_candidate_tiles(tile_meta)
tile_meta <- assign_tiles(tile_meta, cand_tiles)
glycogen <- copy(glycogen)
glycogen[, tissue_id := gsub("_set2_1|_Ctr", "", tissue_id)]
glycogen <- assign_tiles(glycogen, cand_tiles)
glycogen <- data.table(include = tile_meta$include, glycogen)

tile_summary <- glycogen[!is.na(tile_key), lapply(.SD, function(x) mean(log2(x + 1))), by = .(tissue_id, tile_key), .SDcols = match(colnames(glycogen_log10), colnames(glycogen))]
input_mat <- as.matrix(tile_summary[, -(1:2), with = FALSE])
input_mat <- input_mat[, colSums(input_mat == 0) < nrow(input_mat), drop = FALSE]

tile_pca <- prcomp(input_mat, center = TRUE, scale. = TRUE)
tile_pca_df <- data.table(tile_summary[, 1:2], tile_pca$x[, 1:4])

set.seed(1)
sample_tiles <- tile_summary[, sample(tile_key, 10, replace = FALSE), by = tissue_id]
tile_pca_df[, sampled := tile_key %in% sample_tiles$V1]

tile_heatmap_df <- tile_summary[tile_key %in% sample_tiles$V1, c(1:2, match(colnames(input_mat), colnames(tile_summary))), with = FALSE]
tile_annot <- tile_heatmap_df[, .(tissue_id, tile_key)]
tile_heatmap_mat <- as.matrix(tile_heatmap_df[, -(1:2), with = FALSE])
tile_heatmap_mat[] <- apply(tile_heatmap_mat, 2, scale)
tile_annot[, tile_key := factor(tile_key, levels = tile_annot[order(rowSums(tile_heatmap_mat)), tile_key])]
new_order <- with(tile_annot, order(tissue_id))
tile_heatmap_mat <- tile_heatmap_mat[new_order, , drop = FALSE]

dir.create("reproducibility/fig3_maldi/output", showWarnings = FALSE, recursive = TRUE)

pdf("reproducibility/fig3_maldi/output/fig3_glycogen_1175.pdf", width = 8, height = 3)
print(plot_glycogen_1175(0.01))
dev.off()

pdf("reproducibility/fig3_maldi/output/fig3_glycogen_tile_pca.pdf", width = 4, height = 2.8)
print(
  ggplot(tile_pca_df, aes(x = PC1, y = PC2, color = tissue_id, alpha = sampled)) +
    geom_point() +
    theme_bw() +
    scale_color_manual(values = tis_col)
)
dev.off()

pdf("reproducibility/fig3_maldi/output/fig3_glycogen_tile_heatmap.pdf", width = 4.5, height = 3.8)
draw(
  Heatmap(
    t(tile_heatmap_mat),
    top_annotation = HeatmapAnnotation(
      which = "column",
      df = tile_annot[new_order, 1, with = FALSE],
      col = list(tissue_id = tis_col),
      show_legend = FALSE
    ),
    name = "z",
    cluster_columns = FALSE
  )
)
dev.off()
