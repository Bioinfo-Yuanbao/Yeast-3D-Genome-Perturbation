source("workflow_helpers/paths.R")
library(GENOVA)
library(bedtoolsr)
library(reshape2)
library(ggplot2)
tad_like_load_dps()
baseline <- load_contacts(signal_path=tad_like_input("hic/BY4741.hic"),resolution=2000,
                          balancing=TRUE,sample_name="BY4741",colour="black")
reference <- call_domains(paste0("chr",1:16),baseline,1,0,10)[[2]]
reference <- reference[reference$chr != "chr12",]
rows <- lapply(seq(10,90,10),function(retained) {
  path <- tad_like_output(paste0("robustness/downsampling/hic/retained_",retained,"/contacts.hic"))
  contacts <- load_contacts(signal_path=path,resolution=2000,balancing=TRUE,
                            sample_name=paste0("retained_",retained),colour="black")
  score <- call_domains(paste0("chr",1:16),contacts,1,0,10)[[2]]
  joined <- merge(reference[,c("chr","name","ratio")],score[,c("chr","name","ratio")],
                  by=c("chr","name"),suffixes=c("_full","_sampled"))
  data.frame(retained_percent=retained,correlation=cor(joined$ratio_full,joined$ratio_sampled))
})
metrics <- do.call(rbind,rows)
write.table(metrics,tad_like_output("robustness/downsampling/metrics.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
p <- ggplot(metrics,aes(factor(retained_percent),correlation))+geom_col()+theme_classic()+
  labs(x="Retained reads (%)",y="DPS correlation")
ggsave(tad_like_output("robustness/downsampling/downsampling_stability.pdf"),p,width=5.1,height=5.9)
