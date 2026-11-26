source("workflow_helpers/paths.R")
library(GENOVA)
library(bedtoolsr)
library(reshape2)
tad_like_load_dps()
source("03_TF_weighting_and_classification/lib/tf_weighted_dps.R")
for (resolution in c(1000, 2000)) {
  tf_file <- tad_like_output(paste0("tf/tf_counts_", resolution, ".tsv"))
  tf <- read.table(tf_file, header = TRUE)
  names(tf) <- c("chr", "start", "end", "bin_id", "tf_count")
  tf$tf_count <- as.numeric(tf$tf_count)
  reference_bins <- read.table(tad_like_input(paste0("hic/matrices/BY4741/", resolution, "/bins.bed")))
  reference_bins <- reference_bins[!reference_bins$V1 %in% c("chrM", "chrMT"), ]
  tf <- align_tf_bins(tf, reference_bins)
  contacts <- load_contacts(signal_path = tad_like_input(paste0("hic/matrices/BY4741/", resolution, "/contacts.matrix")),
                            indices_path = tad_like_input(paste0("hic/matrices/BY4741/", resolution, "/bins.bed")),
                            balancing = TRUE, sample_name = "BY4741", colour = "black")
  raw <- call_domains(paste0("chr", 1:16), contacts, 1, 0, 10)
  for (upper in seq(2, 40, by = 2)) {
    weighted <- tf
    span <- range(tf$tf_count)
    if (all(tf$tf_count == 0)) weighted$tf_count <- 1 else {
      weighted$tf_count <- 1 + (tf$tf_count - span[1]) * (upper - 1) / diff(span)
    }
    weighted$bin_id <- raw[[2]]$a
    calls <- call_weighted_domains(paste0("chr",1:16), contacts, 1, 0, 10, weighted)
    prefix <- paste0("tf/weights/",resolution,"/")
    tag <- paste0(resolution/1000,"k_1_to_",upper,".bed")
    write.table(calls[[1]],tad_like_output(paste0(prefix,"domains/CID_",resolution/1000,"kb_1_to_",upper,".bed")),
                sep="\t", quote=FALSE,row.names=FALSE)
    bins <- read.table(tad_like_input(paste0("hic/matrices/BY4741/",resolution,"/bins.bed")))
    bins <- bins[bins$V1 != "chrM", ]
    bins$ratio <- calls[[2]]$ratio
    boundary <- calls[[1]][,1:3]
    boundary[,3] <- boundary[,2] + resolution
    boundary <- boundary[boundary[,2] != 0, ]
    overlap <- bt.intersect(a=boundary,b=bins,wo=TRUE)
    write.table(overlap[,c(1,2,3,8)],tad_like_output(paste0(prefix,"boundaries/boundary_",tag)),
                sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
  }
}
