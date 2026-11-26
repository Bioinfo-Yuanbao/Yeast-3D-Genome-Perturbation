source("workflow_helpers/paths.R")
library(GENOVA)
library(reshape2)
library(bedtoolsr)
tad_like_load_dps()
raw_matrix <- read.table(tad_like_input("hic/matrices/BY4741/2000/contacts.matrix"))
set.seed(123)
noise_levels <- seq(0.01, 0.2, by = 0.01)
hic_sparse <- raw_matrix
colnames(hic_sparse) <- c("bin1","bin2","count")
for (noise_sd in noise_levels) {
  hic_sparse$count <- hic_sparse$count + rnorm(
    n = nrow(hic_sparse),
    mean = 0,
    sd = noise_sd * mean(hic_sparse$count)
  )
  hic_sparse$count[hic_sparse$count < 0] <- 0
  write.table(
    hic_sparse,
    file = paste0(tad_like_output("robustness/noise/matrices/noise_"),noise_sd,"_2kb_iced.matrix"),
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE,
    quote = F
  )
}
h5_1k<-load_contacts(signal_path = tad_like_input("hic/matrices/BY4741/2000/contacts.matrix"),
                     indices_path = tad_like_input("hic/matrices/BY4741/2000/bins.bed"),
                     balancing =T,
                     sample_name = "H5",
                     colour = "black")
glouble_h5_1<-call_domains(paste("chr",1:16,sep = ""),h5_1k,infer_cut = 1,ig_cutoff = 0,10)
direction_raw<-glouble_h5_1[[2]]
cor_all <- c()
mse_all <- c()
for (i in noise_levels){
  noise<-load_contacts(signal_path = paste0(tad_like_output("robustness/noise/matrices/noise_"),i,"_2kb_iced.matrix"),
                       indices_path = tad_like_input("hic/matrices/BY4741/2000/bins.bed"),
                       balancing =T,
                       sample_name = "H5",
                       colour = "black")
  glouble_h5_noise<-call_domains(paste("chr",1:16,sep = ""),noise,infer_cut = 1,ig_cutoff = 0,10)
  direction_noise<-glouble_h5_noise[[2]]
  cor_noise <- cor(direction_raw$ratio, direction_noise$ratio, method = "pearson")
  mse_noise <- mean((direction_raw$ratio - direction_noise$ratio)^2)
  cor_all <- append(cor_all,cor_noise)
  mse_all <- append(mse_all,mse_noise)
}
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
ggsave(tad_like_output("robustness/noise/noise_stability.pdf"),p1)

write.table(df,tad_like_output("robustness/noise/metrics.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
