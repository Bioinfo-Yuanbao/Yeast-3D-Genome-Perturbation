library(ggplot2)
module_dir <- "05_insertion_sliding_windows"
source(file.path(module_dir, "shared", "hic_windows.R"))
legacy <- "--legacy-windows" %in% commandArgs(trailingOnly = TRUE)
analysis <- run_hic_samples(module_dir, legacy = legacy)
suffix <- if (legacy) "legacy" else "w15"
write.table(analysis$data, file.path(analysis$paths$results, paste0("hic_window_correlations_", suffix, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
for (sample in analysis$config$sample) {
  df <- analysis$data[analysis$data$sample == sample, ]
  p <- ggplot2::ggplot(df, ggplot2::aes(location, corr)) +
    ggplot2::geom_point(size = .4, alpha = .7, color = "steelblue") +
    ggplot2::geom_smooth(method = "loess", span = .5, color = "blue", se = TRUE) +
    ggplot2::ylim(.5, 1) + ggplot2::labs(title = sample, x = "Location", y = "Correlation") +
    ggplot2::theme_bw()
  ggplot2::ggsave(file.path(analysis$paths$results, paste0(sample, "_", suffix, ".pdf")), p, width = 2.5, height = 2.5)
}
