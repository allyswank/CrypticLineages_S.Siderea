# heterozygosity
library(plyr)
library(dplyr)
library(tidyverse)
library(vegan)
library(plotly)
library(stringr)
library(ggplot2)
library(viridis)
library(tidyr)
library(ape)

setwd("/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/no-clones")

i2p_noLD <- read.csv("i2p_nodups.csv", header = TRUE)
head(i2p_noLD)
i2p_noLD = i2p_noLD %>%
  unite("id_site_lin",c('SampleID',"Site","lineage"), sep = "_", na.rm = FALSE, remove = FALSE) 

glf <- read.table(file = 'het.beagle.gz', header=TRUE)[,-c(1:3)]
glf <- array(c(t(as.matrix(glf))), c(3, ncol(glf)/3, nrow(glf)))
EMstep <- function (sfs, GL) rowMeans(prop.table(sfs * GL, 2))

SFS <- matrix(1/3,3,dim(glf)[2])

maxiter <- 500
tol <- 1e-8

for(sample in 1:dim(glf)[2])
{
  for (iter in 1:maxiter)
  {
    upd <- EMstep (SFS[,sample], glf[,sample,])
    if (sqrt(sum((upd - SFS[,sample])^2)) < tol)
      break;
    SFS[,sample] <- upd
  }
  if (iter == maxiter) warning("increase maximum number of iterations")
}

library(foreach)
library(doParallel)

# Use the number of cores allocated by your SCC job
cores <- as.integer(Sys.getenv("NSLOTS", 6)) 
cl <- makeCluster(cores)
registerDoParallel(cl)

# Export the EMstep function and necessary data to the workers
clusterExport(cl, c("EMstep", "glf", "maxiter", "tol"))

results <- foreach(sample = 1:dim(glf)[2], .combine = 'cbind') %dopar% {
  sfs_vec <- SFS[, sample]
  for (iter in 1:maxiter) {
    upd <- EMstep(sfs_vec, glf[, sample, ])
    if (sqrt(sum((upd - sfs_vec)^2)) < tol) break
    sfs_vec <- upd
  }
  sfs_vec # Return the final vector for this sample
}

stopCluster(cl)
SFS <- results



colnames(SFS) <- i2p_noLD$id_site_lin
head(SFS)

saveRDS(SFS, "het_SFS.rds")
SFS <- readRDS("het_SFS.rds")


# Create data frames for each lineage
lineage_numbers <- sapply(colnames(SFS), function(x) {
  parts <- unlist(strsplit(x, "_"))
  as.numeric(parts[3])  # third part is the lineage number
})

# L1
lineage1_cols <- which(lineage_numbers == 1)
print(c('L1', round(summary(SFS[2, lineage1_cols]), 4)), quote = FALSE)
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#L1  0.0293  0.0383  0.0417  0.0415  0.0449  0.0594 

sfs <- SFS[2, lineage1_cols]
lineage <- replicate(length(lineage1_cols), "1")
L1_df <- data.frame(sfs, lineage)


# L2
lineage2_cols <- which(lineage_numbers == 2)
print(c('L2', round(summary(SFS[2, lineage2_cols]), 4)), quote = FALSE)
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#L2  0.0292  0.0367  0.0396  0.0397  0.0431  0.0509 

sfs <- SFS[2, lineage2_cols]
lineage <- replicate(length(lineage2_cols), "2")
L2_df <- data.frame(sfs, lineage)

# L3
lineage3_cols <- which(lineage_numbers == 3)
print(c('L3', round(summary(SFS[2, lineage3_cols]), 4)), quote = FALSE)
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#L3  0.0366  0.0411  0.0459  0.0457  0.0481  0.0631 

sfs <- SFS[2, lineage3_cols]
lineage <- replicate(length(lineage3_cols), "3")
L3_df <- data.frame(sfs, lineage)

# Combine all data frames into one
All=rbind(L1_df,L2_df,L3_df)
write.csv(All, file = "heterozygosity.csv")

# Heterozygosity violin plot
data_summary <- function(x) {
  m <- mean(x)
  med <- median(x)
  ymin <- m-sd(x)
  ymax <- m+sd(x)
  return(c(y=m,med=med,ymin=ymin,ymax=ymax))
}
data_summary

cols_lineages <- c("#00798C", "#D1495B", "#EDAE49")

p <- ggplot(All, aes(x=lineage, y=sfs,fill=lineage)) + 
  geom_boxplot(alpha = 0.8)+
  scale_fill_manual(values=cols_lineages)+
  theme_bw(base_size = 22)+
  ylab(label = "Expected Het")+xlab(label="")+
  theme(axis.text.x= element_text(color = "black"),  # Setting x-axis labels at the top
        axis.text.y = element_text(color = "black"),
        panel.grid.major = element_blank())
p#+stat_summary(fun.y=mean,size=2, 
               #geom="point", color="black")

t.test(L1_df$sfs,L2_df$sfs)
#Welch Two Sample t-test
#t = 2.5551, df = 165.23, p-value = 0.01152
#95 percent confidence interval:
#  0.000406115 0.003167866
#sample estimates:
#  mean of x  mean of y 
#0.04151467 0.03972768 
t.test(L1_df$sfs,L3_df$sfs)
#Welch Two Sample t-test
#t = -3.2847, df = 33.936, p-value = 0.002375
#95 percent confidence interval:
#  -0.006739787 -0.001587358
#sample estimates:
#  mean of x  mean of y 
#0.04151467 0.04567824
t.test(L2_df$sfs,L3_df$sfs)
#Welch Two Sample t-test
#t = -4.8431, df = 30.215, p-value = 3.569e-05
#95 percent confidence interval:
#  -0.008459108 -0.003442016
#sample estimates:
#  mean of x  mean of y 
#0.03972768 0.04567824 
