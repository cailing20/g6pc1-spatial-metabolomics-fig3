library(reshape2)
library(imager)
library(dplyr)

manual_convolution <- function(binary_matrix, kernel_size) {
  nrows <- nrow(binary_matrix)
  ncols <- ncol(binary_matrix)
  result <- matrix(0, nrows, ncols)
  half_kernel <- floor(kernel_size / 2)
  for (i in seq_len(nrows)) {
    for (j in seq_len(ncols)) {
      i_start <- max(1, i - half_kernel)
      i_end <- min(nrows, i + half_kernel)
      j_start <- max(1, j - half_kernel)
      j_end <- min(ncols, j + half_kernel)
      neighborhood <- binary_matrix[i_start:i_end, j_start:j_end]
      neighborhood_size <- (i_end - i_start + 1) * (j_end - j_start + 1)
      result[i, j] <- sum(neighborhood) / neighborhood_size
    }
  }
  result
}

clean_components <- function(binary_matrix, min_size) {
  binary_cimg <- as.cimg(binary_matrix * 1)
  if (sum(binary_matrix) == 0) return(binary_matrix)
  labeled_cimg <- label(binary_cimg > 0.5)
  labeled_array <- as.array(labeled_cimg)[, , 1, 1]
  component_labels <- unique(labeled_array[labeled_array > 0])
  if (length(component_labels) == 0) {
    return(matrix(FALSE, nrow(binary_matrix), ncol(binary_matrix)))
  }
  component_sizes <- sapply(component_labels, function(label) sum(labeled_array == label))
  large_labels <- component_labels[component_sizes >= min_size]
  if (length(large_labels) > 0) {
    apply(labeled_array, 2, function(x) x %in% large_labels)
  } else {
    matrix(FALSE, nrow(binary_matrix), ncol(binary_matrix))
  }
}

dilate_manual <- function(binary_matrix, size = 1) {
  nrows <- nrow(binary_matrix)
  ncols <- ncol(binary_matrix)
  result <- binary_matrix
  for (i in seq_len(nrows)) {
    for (j in seq_len(ncols)) {
      if (binary_matrix[i, j]) {
        i_start <- max(1, i - size)
        i_end <- min(nrows, i + size)
        j_start <- max(1, j - size)
        j_end <- min(ncols, j + size)
        result[i_start:i_end, j_start:j_end] <- TRUE
      }
    }
  }
  result
}

pad_na_near_tissue <- function(pc, radius = 5, fill_q = 0.02) {
  stopifnot(is.matrix(pc))
  valid <- !is.na(pc)
  if (!any(valid)) stop("No non-NA pixels in 'pc'.")
  ring <- is.na(pc) & dilate_manual(valid, size = 1)
  if (radius > 1) {
    for (i in 2:radius) {
      ring <- dilate_manual(ring, size = 4)
    }
  }
  fill_val <- as.numeric(quantile(pc[valid], probs = fill_q, na.rm = TRUE))
  pc2 <- pc
  pc2[ring] <- fill_val
  list(padded = pc2, pad_mask = ring, fill_value = fill_val)
}

create_vessel_mask_simple <- function(df,
                                      seed_percentile = 99.5,
                                      mask_percentile = 92,
                                      neighborhood_size = 10,
                                      min_density = 0.35,
                                      min_component_size = 25,
                                      neg.mask = FALSE) {
  pc1_matrix <- acast(df, x ~ y, value.var = "PC1")
  pc1_matrix <- pc1_matrix[order(as.numeric(rownames(pc1_matrix))), order(as.numeric(colnames(pc1_matrix)))]
  dir <- ifelse(neg.mask, -1, 1)
  p_seed <- quantile(pc1_matrix * dir, seed_percentile / 100, na.rm = TRUE)
  p_mask <- quantile(pc1_matrix * dir, mask_percentile / 100, na.rm = TRUE)
  if (neg.mask) {
    pad <- pad_na_near_tissue(pc1_matrix, radius = 3, fill_q = 0.01)
    pc_for_thr <- -pad$padded
    pc_for_msk <- -pad$padded
  } else {
    pc_for_thr <- pc1_matrix
    pc_for_msk <- pc1_matrix
  }
  marker_raw <- (pc_for_thr >= p_seed)
  marker_raw[is.na(marker_raw)] <- FALSE
  mask_permissive <- (pc_for_msk >= p_mask)
  mask_permissive[is.na(mask_permissive)] <- FALSE
  mask_permissive <- mask_permissive | marker_raw
  density_array <- manual_convolution(marker_raw * 1, neighborhood_size)
  high_density_seeds <- (density_array >= min_density) & marker_raw
  if (neg.mask) {
    marker_clean <- high_density_seeds
  } else {
    marker_clean <- clean_components(high_density_seeds, min_component_size)
  }
  if (sum(marker_clean) > 0 && sum(mask_permissive) > 0) {
    vessel_mask <- marker_clean
    for (iter in 1:5) {
      dilated <- dilate_manual(vessel_mask, size = 1)
      vessel_mask <- dilated & mask_permissive
      if (sum(vessel_mask) == sum(dilated & mask_permissive)) break
    }
  } else {
    vessel_mask <- matrix(FALSE, nrow(marker_clean), ncol(marker_clean))
  }
  if (neg.mask) {
    vessel_mask_final <- vessel_mask
  } else {
    vessel_mask_final <- clean_components(vessel_mask, min_component_size)
  }
  x_coords <- as.numeric(rownames(pc1_matrix))
  y_coords <- as.numeric(colnames(pc1_matrix))
  coord_grid <- expand.grid(x = x_coords, y = y_coords)
  coord_grid$vessel_mask <- as.vector(vessel_mask_final)
  vessel_mask_df <- df %>%
    left_join(coord_grid, by = c("x", "y")) %>%
    mutate(vessel_mask = ifelse(is.na(vessel_mask), FALSE, vessel_mask))
  total_tissue <- sum(!is.na(pc1_matrix))
  vessel_pixels <- sum(vessel_mask_final)
  vessel_percentage <- (vessel_pixels / total_tissue) * 100
  list(
    vessel_mask_2d = vessel_mask_final,
    vessel_mask_df = vessel_mask_df,
    parameters = list(
      seed_percentile = seed_percentile,
      mask_percentile = mask_percentile,
      seed_threshold = p_seed,
      mask_threshold = p_mask,
      neighborhood_size = neighborhood_size,
      min_density = min_density,
      min_component_size = min_component_size,
      vessel_pixels = vessel_pixels,
      vessel_percentage = vessel_percentage
    ),
    intermediate_results = list(
      pc1_matrix = pc1_matrix,
      marker_raw = marker_raw,
      marker_clean = marker_clean,
      mask_permissive = mask_permissive,
      density_map = density_array
    )
  )
}

plot_vessel_mask_steps <- function(result, neg = FALSE, save_file = NULL) {
  pc1_matrix <- result$intermediate_results$pc1_matrix
  marker_raw <- result$intermediate_results$marker_raw
  marker_clean <- result$intermediate_results$marker_clean
  mask_permissive <- result$intermediate_results$mask_permissive
  vessel_mask <- result$vessel_mask_2d
  density_map <- result$intermediate_results$density_map
  if (!is.null(save_file)) {
    png(save_file, width = 16, height = 12, units = "in", res = 200)
  }
  par(mfrow = c(2, 3), mar = c(3, 3, 3, 1))
  d <- max(abs(quantile(pc1_matrix, c(.02, .98), na.rm = TRUE)))
  z <- pmax(pmin(pc1_matrix / d, 1), -1)
  zz <- (z + 1) / 2
  image(zz, col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(256), useRaster = TRUE, axes = FALSE, main = "PC1 (symmetric, 2% clip)")
  image(marker_raw * 1, main = sprintf("Raw Seeds (%d pixels)", sum(marker_raw)), col = c("white", "red"), axes = FALSE)
  image(mask_permissive * 1, main = sprintf("Permissive Mask (%d pixels)", sum(mask_permissive)), col = c("white", "orange"), axes = FALSE)
  image(density_map, main = "Neighborhood Density", col = heat.colors(256), axes = FALSE)
  image(marker_clean * 1, main = sprintf("Clean Seeds (%d pixels)", sum(marker_clean)), col = c("white", "seagreen"), axes = FALSE)
  image(vessel_mask * 1, main = sprintf("Final Mask (%d pixels)", sum(vessel_mask)), col = c("white", ifelse(neg, "#2166AC", "#B2182B")), axes = FALSE)
  if (!is.null(save_file)) dev.off()
}
