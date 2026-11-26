tad_like_storage <- function(module_dir) {
  list(data = "data", results = "results/insertion/hic")
}

read_square_matrix <- function(path) {
  mat <- as.matrix(read.table(path, header = FALSE))
  storage.mode(mat) <- "numeric"
  mat
}

matrix_correlation <- function(first, second, complete = TRUE) {
  first <- as.vector(first)
  second <- as.vector(second)
  if (!complete) return(cor(first, second))
  if (length(first) != length(second) || sum(complete.cases(first, second)) < 3L) return(NA_real_)
  if (sd(first, na.rm = TRUE) == 0 || sd(second, na.rm = TRUE) == 0) return(NA_real_)
  cor(first, second, method = "pearson", use = "complete.obs")
}

calculate_flanks <- function(wild, mutant, bin_up, bin_down, window_bins,
                             up_n, down_n, shift = 0L, complete = TRUE) {
  # All matrix elements, including the diagonal and both triangles, are retained.
  rows <- list()
  for (side in c("upstream", "downstream")) {
    maximum <- if (side == "upstream") up_n else down_n
    for (i in 0:maximum) {
      if (side == "upstream") {
        wt <- (bin_up - window_bins - i):(bin_up - 1L - i)
        mt <- wt
        location <- -(i + 1L)
      } else {
        wt <- (bin_up + 1L + i):(bin_up + window_bins + i)
        mt <- (bin_down + shift + 1L + i):(bin_down + shift + window_bins + i)
        location <- i + 1L
      }
      if (min(wt) < 1L || max(wt) > nrow(wild) || min(mt) < 1L || max(mt) > nrow(mutant)) next
      rows[[length(rows) + 1L]] <- data.frame(
        location = location, location_kb = location * 2,
        direction = side, down_shift = shift, bin_loc_down_used = bin_down + shift,
        corr = matrix_correlation(wild[wt, wt, drop = FALSE], mutant[mt, mt, drop = FALSE], complete))
    }
  }
  result <- do.call(rbind, rows)
  result[order(result$location), ]
}

run_hic_samples <- function(module_dir, sensitivity = FALSE, legacy = FALSE) {
  paths <- tad_like_storage(module_dir)
  config <- data.frame(
    sample = c("mCh-Chr4-2k", "BC-Chr4-10k", "mCh-Chr9-2k", "GL-Chr2-35k", "GL-Chr5-35k"),
    chrom = c("chr4", "chr4", "chr9", "chr2", "chr5"),
    bin_up = c(107L, 107L, 123L, 247L, 235L),
    bin_down = c(108L, 112L, 124L, 265L, 253L),
    up_n = c(87L, 87L, 55L, 127L, 158L),
    down_n = c(119L, 119L, 55L, 127L, 34L),
    legacy_window_bins = c(5L, 20L, 5L, 20L, 20L),
    stringsAsFactors = FALSE
  )
  config$wild_matrix <- file.path("insertion/dense_matrices/BY4741", paste0(config$chrom, ".matrix"))
  config$mutant_matrix <- file.path("insertion/dense_matrices", config$sample, paste0(config$chrom, ".matrix"))
  all_rows <- list()
  for (i in seq_len(nrow(config))) {
    cfg <- config[i, ]
    wild <- read_square_matrix(file.path(paths$data, cfg$wild_matrix))
    mutant <- read_square_matrix(file.path(paths$data, cfg$mutant_matrix))
    width <- if (legacy) cfg$legacy_window_bins else 15L
    for (shift in if (sensitivity) -2:2 else 0L) {
      part <- calculate_flanks(wild, mutant, cfg$bin_up, cfg$bin_down, width,
                               cfg$up_n, cfg$down_n, shift, complete = !legacy)
      part$sample <- cfg$sample
      part$window_size <- width
      part$bin_loc_up <- cfg$bin_up
      part$bin_loc_down_original <- cfg$bin_down
      all_rows[[length(all_rows) + 1L]] <- part
    }
  }
  result <- do.call(rbind, all_rows)
  result$sample <- factor(result$sample, levels = config$sample)
  result$direction <- factor(result$direction, levels = c("upstream", "downstream"))
  dir.create(paths$results, recursive = TRUE, showWarnings = FALSE)
  list(data = result, paths = paths, config = config)
}
