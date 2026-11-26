source("workflow_helpers/paths.R")
raw <- read.table(tad_like_input("hic/matrices/BY4741/2000/contacts.matrix"))
names(raw) <- c("bin1", "bin2", "count")
ranges <- list(offset_0p2=seq(.01,.2,.01), offset_3=seq(.15,3,.15), offset_6=seq(0,6,.3),
               offset_20=seq(0,20,1), offset_100=seq(0,100,5), offset_1000=seq(0,1000,50))
for (name in names(ranges)) for (offset in ranges[[name]]) {
  changed <- raw
  changed$count <- changed$count + offset
  write.table(changed, tad_like_output(paste0("robustness/intensity/",name,"/intensity_",offset,".matrix")),
              sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
}
