# Sample-sheet columns: sample, resolution, matrix, bins (tab-separated).
source("workflow_helpers/paths.R")
library(GENOVA)
library(bedtoolsr)
library(reshape2)
tad_like_load_dps()
args <- commandArgs(trailingOnly = TRUE)
manifest <- args[[1]]
samples <- read.delim(manifest, check.names = FALSE)
for (n in seq_len(nrow(samples))) {
  item <- samples[n, ]
  contacts <- load_contacts(signal_path = tad_like_input(item$matrix), indices_path = tad_like_input(item$bins),
                            sample_name = item$sample, colour = "black")
  calls <- call_domains(paste0("chr", 1:16), contacts, infer_cut = 1, ig_cutoff = 0, bin_num = 10)
  prefix <- paste0("dps/", item$sample, "/", item$resolution, "/")
  write.table(calls[[1]], tad_like_output(paste0(prefix, "domains.bed")), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  bins <- read.table(tad_like_input(item$bins))
  bins <- bins[!bins$V1 %in% c("chrM", "chrMT"), ]
  bins$ratio <- calls[[2]]$ratio
  write.table(bins, tad_like_output(paste0(prefix, "dps.bed")), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  boundaries <- calls[[1]][, 1:3]
  boundaries[, 3] <- boundaries[, 2] + item$resolution
  boundaries <- boundaries[boundaries[, 2] != 0, ]
  overlap <- bt.intersect(a = boundaries, b = bins, wo = TRUE)
  write.table(overlap[, c(1, 2, 3, 8)], tad_like_output(paste0(prefix, "boundaries.bed")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
