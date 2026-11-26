source("workflow_helpers/paths.R")
library(bedtoolsr)
library(openxlsx)
resolution <- as.integer(Sys.getenv("TF_RESOLUTION", "2000"))
bins <- read.table(tad_like_input(paste0("hic/matrices/BY4741/", resolution, "/bins.bed")))
bins <- bins[!bins$V1 %in% c("chrM", "chrMT"), ]
annotation <- read.xlsx(tad_like_input("annotations/tf_gene_annotations.xlsx"))
reverse <- !is.na(annotation[[5]]) & annotation[[5]] == "-"
promoters <- data.frame(chr=annotation[[1]],
                        start=ifelse(reverse, annotation[[11]], annotation[[10]]),
                        end=ifelse(reverse, annotation[[10]], annotation[[11]]),
                        strand=annotation[[5]], gene_id=annotation[[6]],
                        tf_count=annotation[[18]])
promoters$tf_count[is.na(promoters$tf_count)] <- 0
overlap <- bt.intersect(a=bins, b=promoters, wo=TRUE)
counts <- numeric(nrow(bins))
if (nrow(overlap)) {
  totals <- aggregate(overlap[[ncol(overlap)-1]], by=list(overlap[[4]]), FUN=sum)
  hit <- match(bins$V4, totals[[1]])
  counts <- totals[[2]][hit]
  counts[is.na(counts)] <- 0
}
result <- data.frame(chr=bins$V1, start=bins$V2, end=bins$V3,
                     bin_id=bins$V4, tf_count=counts)
write.table(result, tad_like_output(paste0("tf/tf_counts_", resolution, ".tsv")),
            sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)
