rm(list = ls())
gc()

source("reproducibility/fig3_maldi/scripts/fig3_helpers.R")
setwd(project_root())

library(data.table)
library(ggplot2)

dir_create("reproducibility", "fig3_maldi", "output", "glycogen_glycans")

mask_path <- pick_first_existing(c(
  "reproducibility/fig3_maldi/derived/Glc/macroscopic_mask.rds",
  "work/Glc/macroscopic_mask.rds"
))

prepare_glycogen_tiles <- function(use_tic_normalization = FALSE) {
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

  feature_cols <- colnames(glc)[-(1:8)]
  raw_mat <- as.matrix(glc[, ..feature_cols])

  if (use_tic_normalization) {
    glycogen_tic <- fread("pbp/glycogen_tic.csv")
    glc <- glycogen_tic[glc, on = .(x, y)]
    if (anyNA(glc$tic.factor)) {
      stop("Missing glycogen TIC factors after merge.")
    }
    glc[, tic.factor := tic.factor / mean(tic.factor)]
    norm_mat <- sweep(as.matrix(glc[, ..feature_cols]), 1, glc$tic.factor, "/")
  } else {
    norm_mat <- raw_mat
  }

  norm_dt <- as.data.table(norm_mat)
  setnames(norm_dt, feature_cols)
  glc[, (feature_cols) := norm_dt]

  tiles <- make_candidate_tiles(data.table(meta[, .(x, y, tissue_id, include)]))
  glc <- assign_tiles(glc, tiles)

  glc[
    !is.na(tile_key),
    lapply(.SD, function(x) mean(log2(x + 1))),
    by = .(tissue_id, tile_key),
    .SDcols = feature_cols
  ]
}

hedges_g <- function(x, y) {
  n1 <- length(x)
  n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(NA_real_)
  s1 <- stats::sd(x)
  s2 <- stats::sd(y)
  pooled_sd <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
  if (!is.finite(pooled_sd) || pooled_sd == 0) return(NA_real_)
  d <- (mean(y) - mean(x)) / pooled_sd
  j <- 1 - 3 / (4 * (n1 + n2) - 9)
  j * d
}

compute_effects <- function(tile_dt, normalization_label) {
  input_mat <- as.matrix(tile_dt[, -(1:2), with = FALSE])
  keep_cols <- which(colSums(input_mat == 0) < nrow(input_mat) / 2)
  tile_dt <- tile_dt[, c(1:2, keep_cols + 2), with = FALSE]

  cmp <- tile_dt[tissue_id %in% c("AlbCre", "Z1")]
  feature_names <- colnames(cmp)[-(1:2)]

  effect_dt <- rbindlist(lapply(feature_names, function(feature) {
    alb <- cmp[tissue_id == "AlbCre"][[feature]]
    z1 <- cmp[tissue_id == "Z1"][[feature]]

    test_res <- tryCatch(
      wilcox.test(z1, alb, exact = FALSE),
      error = function(e) NULL
    )

    data.table(
      feature = feature,
      normalization = normalization_label,
      n_albcre_tiles = length(alb),
      n_z1_tiles = length(z1),
      mean_albcre = mean(alb),
      mean_z1 = mean(z1),
      median_albcre = median(alb),
      median_z1 = median(z1),
      mean_difference = mean(z1) - mean(alb),
      median_difference = median(z1) - median(alb),
      hedges_g = hedges_g(alb, z1),
      wilcox_p = if (is.null(test_res)) NA_real_ else test_res$p.value
    )
  }))

  effect_dt[, feature_type := ifelse(grepl("Hex", feature), "Glycan", "Glycogen")]
  effect_dt[, abs_hedges_g := abs(hedges_g)]
  effect_dt[, abs_mean_difference := abs(mean_difference)]
  setorder(effect_dt, -abs_hedges_g, -abs_mean_difference)
  effect_dt
}

raw_tiles <- prepare_glycogen_tiles(use_tic_normalization = FALSE)
tic_tiles <- prepare_glycogen_tiles(use_tic_normalization = TRUE)

raw_effects <- compute_effects(raw_tiles, "raw")
tic_effects <- compute_effects(tic_tiles, "tic_normalized")

comparison_dt <- merge(
  raw_effects[, .(feature, feature_type, mean_difference_raw = mean_difference, median_difference_raw = median_difference, hedges_g_raw = hedges_g, wilcox_p_raw = wilcox_p)],
  tic_effects[, .(feature, feature_type, mean_difference_tic = mean_difference, median_difference_tic = median_difference, hedges_g_tic = hedges_g, wilcox_p_tic = wilcox_p)],
  by = c("feature", "feature_type"),
  all = TRUE
)
comparison_dt[, delta_hedges_g := hedges_g_tic - hedges_g_raw]
comparison_dt[, delta_mean_difference := mean_difference_tic - mean_difference_raw]
comparison_dt[, abs_hedges_g_raw := abs(hedges_g_raw)]
comparison_dt[, abs_hedges_g_tic := abs(hedges_g_tic)]
setorder(comparison_dt, -abs_hedges_g_raw)

fwrite(
  raw_effects,
  "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_glycogen_feature_effect_sizes_raw.csv"
)
fwrite(
  tic_effects,
  "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_glycogen_feature_effect_sizes_tic_normalized.csv"
)
fwrite(
  comparison_dt,
  "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_glycogen_feature_effect_size_comparison.csv"
)

all_effects <- rbindlist(list(raw_effects, tic_effects), use.names = TRUE)
all_effects[, normalization := factor(normalization, levels = c("raw", "tic_normalized"))]

dist_plot <- ggplot(all_effects[is.finite(hedges_g)], aes(x = hedges_g, color = normalization, fill = normalization)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20, alpha = 0.18, position = "identity") +
  geom_density(linewidth = 0.9, adjust = 1.1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("raw" = "#D55E00", "tic_normalized" = "#0072B2")) +
  scale_fill_manual(values = c("raw" = "#D55E00", "tic_normalized" = "#0072B2")) +
  labs(
    title = "Z1 vs AlbCre glycogen-feature effect sizes",
    subtitle = "Raw vs glycogen TIC-normalized pseudobulk tiles",
    x = "Hedges' g (Z1 - AlbCre)",
    y = "Density"
  ) +
  theme_bw() +
  theme(legend.title = element_blank())

ggsave(
  filename = "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_effect_size_distribution_raw_vs_tic.png",
  plot = dist_plot,
  width = 6.8,
  height = 4.4,
  dpi = 300
)

ggsave(
  filename = "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_effect_size_distribution_raw_vs_tic.pdf",
  plot = dist_plot,
  width = 6.8,
  height = 4.4
)

scatter_plot <- ggplot(
  comparison_dt[is.finite(hedges_g_raw) & is.finite(hedges_g_tic)],
  aes(x = hedges_g_raw, y = hedges_g_tic, color = feature_type)
) +
  geom_point(alpha = 0.8) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("Glycogen-like" = "#E69F00", "Glycan-like" = "#56B4E9")) +
  labs(
    title = "Effect sizes before and after glycogen TIC normalization",
    x = "Raw Hedges' g",
    y = "TIC-normalized Hedges' g"
  ) +
  theme_bw() +
  theme(legend.title = element_blank())

ggsave(
  filename = "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_effect_size_scatter_raw_vs_tic.png",
  plot = scatter_plot,
  width = 5.4,
  height = 5.1,
  dpi = 300
)

ggsave(
  filename = "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_effect_size_scatter_raw_vs_tic.pdf",
  plot = scatter_plot,
  width = 5.4,
  height = 5.1
)

comparison_long <- melt(
  comparison_dt[, .(feature, feature_type, hedges_g_raw, hedges_g_tic)],
  id.vars = c("feature", "feature_type"),
  variable.name = "normalization",
  value.name = "hedges_g"
)
comparison_long[, normalization := factor(
  fifelse(normalization == "hedges_g_raw", "raw", "tic_normalized"),
  levels = c("raw", "tic_normalized")
)]

top_features <- unique(c(
  raw_effects[order(-abs_hedges_g)][1:10][["feature"]],
  tic_effects[order(-abs_hedges_g)][1:10][["feature"]]
))

top_plot <- ggplot(
  comparison_long[feature %in% top_features],
  aes(x = reorder(feature, hedges_g), y = hedges_g, fill = normalization)
) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  coord_flip() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = c("raw" = "#D55E00", "tic_normalized" = "#0072B2")) +
  labs(
    title = "Top glycogen-feature effect sizes",
    subtitle = "Raw vs glycogen TIC-normalized",
    x = NULL,
    y = "Hedges' g (Z1 - AlbCre)"
  ) +
  theme_bw() +
  theme(legend.title = element_blank())

ggsave(
  filename = "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_top_feature_effect_sizes_raw_vs_tic.png",
  plot = top_plot,
  width = 7.2,
  height = 5.6,
  dpi = 300
)

ggsave(
  filename = "reproducibility/fig3_maldi/output/glycogen_glycans/Z1_vs_AlbCre_top_feature_effect_sizes_raw_vs_tic.pdf",
  plot = top_plot,
  width = 7.2,
  height = 5.6
)
