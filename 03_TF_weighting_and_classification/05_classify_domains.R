source("workflow_helpers/paths.R")
library(bedtoolsr)

boundary_Enriched <- read.table(tad_like_output("tf/classes/boundaries/TF-Enriched.bed"))
boundary_Neutral <- read.table(tad_like_output("tf/classes/boundaries/TF-Neutral.bed"))
boundary_Depleted <- read.table(tad_like_output("tf/classes/boundaries/TF-Depleted.bed"))
CID <- read.table(tad_like_output("dps/BY4741/2000/domains.bed"))
CID_Enriched <- bt.intersect(a=CID,b=boundary_Enriched,wa=T)
CID_Enriched$label <- "TF_Enriched"
CID_Neutral <- bt.intersect(a=CID,b=boundary_Neutral,wa=T)
CID_Neutral$label <- "TF_Neutral"
CID_Depleted <- bt.intersect(a=CID,b=boundary_Depleted,wa=T)
CID_Depleted$label <- "TF_Depleted"
write.table(CID_Enriched,tad_like_output("tf/classes/domains/CID_TF_Enriched.bed"),
            sep = "\t",quote = F,col.names = F,row.names = F)
write.table(CID_Neutral,tad_like_output("tf/classes/domains/CID_TF_Neutral.bed"),
            sep = "\t",quote = F,col.names = F,row.names = F)
write.table(CID_Depleted,tad_like_output("tf/classes/domains/CID_TF_Depleted.bed"),
            sep = "\t",quote = F,col.names = F,row.names = F)
