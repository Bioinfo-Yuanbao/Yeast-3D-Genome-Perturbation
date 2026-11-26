library(ggplot2)
module_dir <- "05_insertion_sliding_windows"
source(file.path(module_dir, "shared", "hic_windows.R"))
analysis <- run_hic_samples(module_dir, sensitivity = TRUE)
all_result <- analysis$data
write.table(all_result, file.path(analysis$paths$results, "hic_window_shift_correlations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
safe_mean <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_median <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
groups <- split(all_result, list(all_result$sample, all_result$down_shift), drop = TRUE)
summary <- do.call(rbind, lapply(groups, function(df) {
  up <- df$corr[df$direction == "upstream"]
  down <- df$corr[df$direction == "downstream"]
  data.frame(sample = df$sample[1], window_size = 15L, down_shift = df$down_shift[1],
             mean_up = safe_mean(up), mean_down = safe_mean(down),
             median_up = safe_median(up), median_down = safe_median(down),
             n_up = sum(!is.na(up)), n_down = sum(!is.na(down)),
             delta_down_minus_up = safe_mean(down) - safe_mean(up))
}))
write.table(summary, file.path(analysis$paths$results, "hic_shift_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
robust <- do.call(rbind, lapply(split(summary, summary$sample), function(df) {
  delta <- df$delta_down_minus_up
  valid <- delta[!is.na(delta)]
  data.frame(sample = df$sample[1], window_size = 15L, n_shift = length(valid),
             n_down_lower = sum(valid < 0), all_shift_down_lower = length(valid) > 0L && all(valid < 0),
             delta_min = if (length(valid)) min(valid) else NA_real_,
             delta_max = if (length(valid)) max(valid) else NA_real_,
             mean_n_up = mean(df$n_up), mean_n_down = mean(df$n_down))
}))
write.table(robust, file.path(analysis$paths$results, "hic_shift_robustness.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
plot_data <- all_result[all_result$down_shift == 0L | all_result$direction == "downstream", ]
plot_data$shift <- factor(plot_data$down_shift, levels = -2:2)
p <- ggplot2::ggplot(plot_data, ggplot2::aes(location_kb, corr, color = shift)) +
  ggplot2::geom_point(size = .35, alpha = .4) +
  ggplot2::geom_smooth(method = "loess", span = .5, se = FALSE) +
  ggplot2::geom_vline(xintercept = 0, color = "grey35") +
  ggplot2::facet_wrap(~sample, nrow = 1, scales = "free_x") +
  ggplot2::scale_color_manual(values = c("#B8B8B8", "#8F8F8F", "#1F2A44", "#6F8FAF", "#A9BCD0")) +
  ggplot2::scale_y_continuous(limits = c(.5, 1)) +
  ggplot2::labs(x = "Distance from insertion site (kb)", y = "Local matrix correlation", color = "Downstream bin shift") +
  ggplot2::theme_bw()
ggplot2::ggsave(file.path(analysis$paths$results, "hic_shift_sensitivity.pdf"), p, width = 13, height = 3.2)
