source("workflow_helpers/paths.R")
library(GENOVA)
library(bedtoolsr)
library(reshape2)
tad_like_load_dps()
for (resolution in seq(500,10000,by=500)) {
  prefix <- paste0("hic/matrices/BY4741/",resolution,"/")
  contacts <- load_contacts(signal_path=tad_like_input(paste0(prefix,"contacts.matrix")),
                            indices_path=tad_like_input(paste0(prefix,"bins.bed")),
                            sample_name="BY4741",colour="black")
  calls <- call_domains(paste0("chr",1:16),contacts,1,0,10)
  bins <- read.table(tad_like_input(paste0(prefix,"bins.bed")))
  bins <- bins[!grepl("chrM",bins$V1),]
  bins$V5 <- calls[[2]]$ratio
  write.table(bins,tad_like_output(paste0("robustness/resolution/scores/resolution_",resolution,".bed")),
              sep="\t",quote=FALSE,col.names=FALSE,row.names=FALSE)
}
