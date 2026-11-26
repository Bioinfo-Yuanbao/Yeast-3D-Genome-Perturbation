source("workflow_helpers/paths.R")
library(bedtoolsr)
library(ggplot2)
library(ggpubr)
library(ggthemes)

boundary <- read.table(tad_like_output("tf/weights/2000/boundaries/boundary_2k_1_to_12.bed"))
tf_file <- tad_like_output("tf/tf_counts_2000.tsv")
tf_data <- read.table(tf_file,header = T)
overlap <- bt.intersect(a=boundary,tf_data,wo=T)
overlap <- overlap[,c(1,2,3,4,9)]
data <- overlap
data$V4 <- abs(data$V4)
data_q1 <- data[data$V4 <= quantile(data$V4,0.333),]
data_q1$Type <- "TF-Depleted"
data_q2 <- data[data$V4 > quantile(data$V4,0.333) & data$V4 <= quantile(data$V4,0.666),]
data_q2$Type <- "TF-Neutral"
data_q3 <- data[data$V4 > quantile(data$V4,0.666),]
data_q3$Type <- "TF-Enriched"
write.table(data_q1,file = tad_like_output("tf/classes/boundaries/TF-Depleted.bed"),
            sep = "\t",quote = F,col.names = F,row.names = F)
write.table(data_q2,file = tad_like_output("tf/classes/boundaries/TF-Neutral.bed"),
            sep = "\t",quote = F,col.names = F,row.names = F)
write.table(data_q3,file = tad_like_output("tf/classes/boundaries/TF-Enriched.bed"),
            sep = "\t",quote = F,col.names = F,row.names = F)
dat <- rbind(data_q1,data_q2,data_q3)
dat$Type <- factor(dat$Type,levels = c("TF-Enriched","TF-Neutral","TF-Depleted"))
q1<-ggplot(dat,aes(Type,V9,fill=Type))+
  stat_boxplot(geom ='errorbar', width = 0.1)+
  geom_boxplot(width = 0.5,outlier.shape = NA)+
  stat_compare_means(
    label = "p.signif",
    method = "wilcox.test",
    comparisons = list(c("TF-Enriched","TF-Depleted"),
                       c("TF-Enriched","TF-Neutral"),
                       c("TF-Neutral","TF-Depleted")),
    size = 4
  ) +
  labs(x="Boundary",y="TF_number",title ="")+
  theme_few()+
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))
ggsave(tad_like_output("tf/classes/class3_tf_num.pdf"),
       q1,width = 3,height = 5 )
