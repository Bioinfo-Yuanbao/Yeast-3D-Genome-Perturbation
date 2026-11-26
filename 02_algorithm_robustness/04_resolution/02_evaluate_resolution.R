source("workflow_helpers/paths.R")
library(bedtoolsr)
library(gtools)
res <- seq(1000,10000,by=500)
cor_all <- c()
mse_all <- c()
for (i in res){
  data1 <- read.table(tad_like_output("robustness/resolution/scores/resolution_1000.bed"))
  data1$label <- paste0("res_1000_",c(1:nrow(data1)))
  data2 <- read.table(paste0(tad_like_output("robustness/resolution/scores/resolution_"),i,".bed"))
  data2$label <- paste0("res_i_",c(1:nrow(data2)))
  overlap <- bt.intersect(a=data1,b=data2,wo=T)
  data <- aggregate(overlap$V5,by=list(overlap$V12),mean)
  data_sort <- data[mixedorder(data$Group.1),]
  cor_noise <- cor(data2$V5, data_sort$x, method = "pearson")
  mse_noise <- mean((data2$V5 - data_sort$x)^2)
  cor_all <- append(cor_all,cor_noise)
  mse_all <- append(mse_all,mse_noise)
}
noise_levels <- seq(1000,10000,by=500)
df <- data.frame(
  Noise = noise_levels,
  Correlation = cor_all,
  mse = mse_all
)
library(ggplot2)
p1 <- ggplot(df, aes(x = Noise)) +
  geom_line(aes(y = Correlation, color = "Correlation"), linewidth = 1) +
  geom_point(aes(y = Correlation, color = "Correlation"), size = 1, shape = 21, fill = "white", stroke = 1.2) +
  geom_line(aes(y = mse, color = "MSE"), linewidth = 1) +
  geom_point(aes(y = mse, color = "MSE"), size = 1, shape = 21, fill = "white", stroke = 1.2) +
  scale_color_manual(values = c("Correlation" = "#1B9E77", "MSE" = "#D95F02")) +
  scale_x_continuous(breaks = seq(0.1, 1, 0.1)) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    aspect.ratio = 0.6,
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    legend.position = "top",
    legend.title = element_blank()
  )
ggsave(tad_like_output("robustness/resolution/resolution_stability.pdf"),p1)

write.table(df,tad_like_output("robustness/resolution/metrics.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
