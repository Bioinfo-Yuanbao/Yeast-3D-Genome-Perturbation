source("workflow_helpers/paths.R")
library(bedtoolsr)
library(openxlsx)
library(ggplot2)
library(gridExtra)

annotation <- read.xlsx(tad_like_input("annotations/tf_gene_annotations.xlsx"))
reverse <- annotation[[5]] == "-"
annotation[reverse, c(2,3)] <- annotation[reverse, c(3,2)]
genes <- annotation[, c(1,2,3,5,6,7)]
high_genes <- genes[genes$TPM > quantile(genes$TPM, .5), ]
top_boundaries <- function(boundaries) {
  boundaries$V4 <- abs(boundaries$V4)
  boundaries[boundaries$V4 >= quantile(boundaries$V4, .5), ]
}
overlapping <- function(features, boundaries) unique(bt.intersect(a=features, b=boundaries, wa=TRUE))

for (resolution in c(1000, 2000)) {
  baseline <- read.table(tad_like_output(paste0("dps/BY4741/", resolution, "/boundaries.bed")))
  old <- top_boundaries(baseline)
  old_high_count <- nrow(overlapping(high_genes, old))
  old_expression <- mean(overlapping(genes, old)$V6)
  insulation <- na.omit(read.table(tad_like_input(paste0("tf/insulation_", resolution, ".bed"))))
  old_insulation <- mean(overlapping(insulation, old)$V5)
  folder <- tad_like_output(paste0("tf/weights/", resolution, "/boundaries/"))
  files <- list.files(folder, pattern="\\.bed$", full.names=TRUE)
  upper <- as.numeric(sub(".*1_to_(\\d+)\\.bed$", "\\1", files))
  files <- files[order(upper)]
  metrics <- do.call(rbind, lapply(files, function(file) {
    weighted <- read.table(file)
    selected <- top_boundaries(weighted)
    data.frame(RangeValue=as.numeric(sub(".*1_to_(\\d+)\\.bed$", "\\1", file)),
               PCC=cor(baseline$V4, weighted$V4),
               HEG_num=nrow(overlapping(high_genes, selected)) - old_high_count,
               log2FoldChange=log2(mean(overlapping(genes, selected)$V6) / old_expression),
               IS_change=mean(overlapping(insulation, selected)$V5) - old_insulation)
  }))
  plots <- list()
  fits <- list()
  for (metric in names(metrics)[-1]) {
    values <- data.frame(RangeValue=metrics$RangeValue, value=metrics[[metric]])
    model <- summary(lm(value ~ RangeValue, data=values))
    fits[[metric]] <- data.frame(metric=metric, R_squared=model$r.squared, p=model$coefficients[2,4])
    plots[[metric]] <- ggplot(values, aes(RangeValue, value)) +
      geom_point(size=2) + geom_smooth(method="lm", se=TRUE, color="#0072B2") +
      labs(x="TF weight upper bound", y=metric) + theme_classic() +
      annotate("text", x=Inf, y=Inf, hjust=1, vjust=1,
               label=sprintf("R^2 = %.3f\np = %.3e", model$r.squared, model$coefficients[2,4]))
  }
  prefix <- paste0("tf/weight_selection/", resolution, "_")
  write.table(metrics, tad_like_output(paste0(prefix, "metrics.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
  write.table(do.call(rbind, fits), tad_like_output(paste0(prefix, "regression.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
  ggsave(tad_like_output(paste0(prefix, "weight_selection.pdf")),
         arrangeGrob(grobs=plots, ncol=2), width=10, height=8)
}
