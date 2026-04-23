clean_names <- function(x, make_unique = TRUE) {
  clean_small <- function(v) {
    v2 <- v
    v2 <- gsub("_1$", "", v2)
    v2 <- gsub("Uridine.5..monophosphate", "Uridine-5'-monophosphate", v2)
    v2 <- gsub("Uridine.5..diphosphate", "Uridine-5'-diphosphate", v2)
    v2 <- gsub("^X([0-9]+)\\.", "\\1-", v2)
    v2 <- gsub("^([LDNASldnas])\\.", "\\1-", v2)
    v2 <- gsub("([0-9])_([0-9])", "\\1,\\2", v2)
    v2 <- gsub("\\.([0-9][0-9,]*)\\.", "-\\1-", v2)
    v2 <- gsub("\\.([0-9][0-9,]*)$", "-\\1", v2)
    v2 <- gsub("\\.", " ", v2)
    v2 <- gsub("^(cis|trans|myo|allo|epi|iso|sec|tert|neo|p) ", "\\1-", v2)
    v2 <- gsub("^O ", "O-", v2)
    v2 <- gsub("N-Acetyl Leu", "N-Acetyl-Leu", v2)
    v2 <- gsub("Cyclic ADP ribose", "Cyclic ADP-ribose", v2)
    v2 <- gsub("\\s+", " ", v2)
    trimws(v2)
  }

  parse_lipid <- function(s) {
    s_no_id <- gsub("_1$", "", s)
    tokens <- strsplit(s_no_id, "\\.")[[1]]
    head <- tokens[1]

    if (length(tokens) >= 2 && tokens[2] == "P") {
      head_display <- paste0(head, "-P")
      rest_tokens <- tokens[-c(1, 2)]
    } else {
      head_display <- head
      rest_tokens <- tokens[-1]
    }

    nums <- suppressWarnings(as.numeric(rest_tokens))
    nums <- nums[!is.na(nums)]

    pos_matches <- regmatches(s_no_id, gregexpr("[0-9]+Z(?:_[0-9]+Z)*", s_no_id))[[1]]
    pos_info <- if (length(pos_matches) > 0) paste(pos_matches, collapse = ";") else ""

    if (grepl("^(Lyso|LPA|LPE|LPI|LPG|LPC|LPS|LPIP)", head)) {
      if (length(nums) >= 4 && nums[1] == 0 && nums[2] == 0) {
        comp <- sprintf("%d:%d", nums[3], nums[4])
      } else if (length(nums) >= 2) {
        comp <- sprintf("%d:%d", nums[1], nums[2])
      } else if (length(nums) == 1) {
        comp <- sprintf("%d:0", nums[1])
      } else {
        comp <- ""
      }
    } else if (length(nums) >= 4) {
      comp <- sprintf("%d:%d/%d:%d", nums[1], nums[2], nums[3], nums[4])
    } else if (length(nums) >= 2) {
      comp <- sprintf("%d:%d", nums[1], nums[2])
    } else {
      comp <- ""
    }

    base_name <- if (comp == "") head_display else paste(head_display, comp)
    list(base = base_name, pos = pos_info)
  }

  clean_lipids <- function(v) {
    v_noid <- gsub("_1$", "", v)
    parsed <- lapply(v, parse_lipid)
    base <- vapply(parsed, `[[`, character(1), "base")
    pos <- vapply(parsed, `[[`, character(1), "pos")

    df <- data.frame(
      original = v,
      original_noid = v_noid,
      base = base,
      pos = pos,
      stringsAsFactors = FALSE
    )
    df$label <- df$base

    pretty_pos <- function(p) {
      if (p == "") return("")
      chains <- strsplit(p, ";")[[1]]
      chain_nums <- lapply(chains, function(ch) {
        ns <- unlist(regmatches(ch, gregexpr("[0-9]+", ch)))
        paste(ns, collapse = ",")
      })
      paste(chain_nums, collapse = ";")
    }

    for (b in unique(df$base)) {
      idx <- which(df$base == b)
      if (length(idx) == 1) next

      orig_noid_unique <- unique(df$original_noid[idx])
      if (length(orig_noid_unique) == 1) next

      if (any(df$pos[idx] != "")) {
        for (j in idx) {
          if (df$pos[j] != "") {
            df$label[j] <- paste0(df$base[j], " (", pretty_pos(df$pos[j]), ")")
          } else {
            df$label[j] <- df$base[j]
          }
        }
      } else {
        df$label[idx] <- paste0(df$base[idx], " (variant", seq_along(idx), ")")
      }
    }

    df$label
  }

  lipid_heads <- c(
    "PA", "PE", "PI", "PS", "PG", "PC", "PIP", "LPIP",
    "LPA", "LPE", "LPI", "LPG", "LPC", "LPS",
    "LysoPA", "LysoPE", "LysoPI", "LysoPG", "LysoPC", "LysoPS"
  )

  is_lipid <- grepl(paste0("^(", paste(lipid_heads, collapse = "|"), ")"), x)
  out <- character(length(x))
  out[is_lipid] <- clean_lipids(x[is_lipid])
  out[!is_lipid] <- clean_small(x[!is_lipid])

  if (make_unique) out <- make.unique(out, sep = "_")
  out
}

flag_lipids <- function(names) {
  lipid_heads <- c(
    "PA", "PE", "PI", "PS", "PG", "PC", "PIP", "LPIP",
    "LPA", "LPE", "LPI", "LPG", "LPC", "LPS",
    "LysoPA", "LysoPE", "LysoPI", "LysoPG", "LysoPC", "LysoPS"
  )

  head_regex <- paste0("^(", paste(lipid_heads, collapse = "|"), ")([\\.\\s-]|$)")
  is_lipid <- grepl(head_regex, names, perl = TRUE)
  data.frame(name = names, is_lipid = is_lipid, stringsAsFactors = FALSE)
}

make_candidate_tiles <- function(df, tile_size = 500, pad = 50, mask_thresh = 0.05, min_pts = 50) {
  tiles <- df[, {
    x0 <- min(x) + pad
    x1 <- max(x) - pad
    y0 <- min(y) + pad
    y1 <- max(y) - pad
    d <- .SD[x >= x0 & x < x1 & y >= y0 & y < y1]

    if (!nrow(d)) {
      data.table::data.table()
    } else {
      d[, `:=`(
        ix = floor((x - x0) / tile_size),
        iy = floor((y - y0) / tile_size)
      )]
      d[, .(
        n = .N,
        n_included = sum(include),
        frac_included = mean(include),
        xmin = x0 + ix * tile_size,
        xmax = x0 + (ix + 1) * tile_size,
        ymin = y0 + iy * tile_size,
        ymax = y0 + (iy + 1) * tile_size
      ), by = .(ix, iy)]
    }
  }, by = tissue_id]

  cand_tiles <- tiles[n >= min_pts & 1 - frac_included <= mask_thresh]
  data.table::setorder(cand_tiles, tissue_id, iy, ix)
  cand_tiles[, tile_id := seq_len(.N), by = tissue_id]
  cand_tiles[, tile_key := sprintf("%s_%d_%d", tissue_id, ix, iy)]
  cand_tiles
}

assign_tiles <- function(df, cand_tiles) {
  out <- data.table::copy(df)
  out[cand_tiles, on = .(tissue_id, x >= xmin, x < xmax, y >= ymin, y < ymax), `:=`(
    tile_id = i.tile_id,
    tile_key = i.tile_key
  )]
  out
}

project_root <- function() {
  normalizePath(file.path(getwd(), "reproducibility", "fig3_maldi", "..", ".."), winslash = "/")
}

dir_create <- function(...) {
  dir.create(file.path(...), showWarnings = FALSE, recursive = TRUE)
}

pick_first_existing <- function(paths) {
  hit <- paths[file.exists(paths)][1]
  if (is.na(hit)) stop("None of the candidate paths exists: ", paste(paths, collapse = ", "))
  hit
}

geom_point_safe <- function(size = 0.1, raster.dpi = 75) {
  if (requireNamespace("ggrastr", quietly = TRUE)) {
    ggrastr::geom_point_rast(size = size, raster.dpi = raster.dpi)
  } else {
    ggplot2::geom_point(size = size)
  }
}

open_png_device <- function(filename, width, height, res = 300, unit = "in") {
  if (requireNamespace("Cairo", quietly = TRUE)) {
    Cairo::CairoPNG(filename, w = width, h = height, res = res, unit = unit)
  } else {
    grDevices::png(filename, width = width, height = height, units = unit, res = res)
  }
}
