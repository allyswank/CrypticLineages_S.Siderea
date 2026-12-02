setwd("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids/Admix")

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


# assembling the input table
dir="~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids/Admix" # path to input files
inName="myresult.noLD_k3.qopt" # name of the input file to plot, output of ngsAdmix or ADMIXTURE run
#pops="inds2pops" # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.

#------------

npops=as.numeric(sub(".+(\\d+)\\..+","\\1",inName))
tbl=read.table("myresult.noLD_k3.qopt")
i2p=read.table("i2p_nodups.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.

i2p = i2p[c('bam','Site','Project')]
head(i2p)
row.names(i2p)=i2p[,1]

names(i2p)=c("ind","pop","Project")
tbl=cbind(tbl,i2p)
row.names(tbl)=tbl$ind
head(tbl)
# putting populaitons in desired order (edit pop names as needed or skip to plot them alphabetically)
tbl$pop=factor(tbl$pop,levels=c("Cristobal Island","Hospital Point","Punta Donato","STRI point"))

# re-name levels of factor to two letter site code
levels(tbl$pop) <- c("CI","HP","PD","SP")

#cols_lineages_k2 <- c("#EDAE49","#00798C")
cols_lineages_k3 <- c("#00798C","#D1495B","#EDAE49")

#Download below from https://github.com/z0on/2bRAD_denovo/blob/master/plot_admixture_v5_function.R
source("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids/Admix/plot_admixture_v5_function.R")
ords=plotAdmixture(data=tbl,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)

# recording cluster affiliations
cluster.admix=apply(tbl[,1:npops],1,function(x) {return(paste(which(x>0.25),collapse=".")) })
#save(cluster.admix,file=paste(inName,"_clusters.RData",sep=""))

cluster.admix.df = as.data.frame(cluster.admix)
link<-cbind(i2p, cluster.admix.df)

head(tbl)


#Plot only CI
tbl_CI <- tbl %>% filter(pop == "Cristobal Island")
head(tbl_CI)
ords_CI=plotAdmixture(data=tbl_CI,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)

pdf("CI_admix.pdf", width = 2, height = 2)
ords_CI=plotAdmixture(data=tbl_CI,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)
dev.off()

#Plot only HP
tbl_HP <- tbl %>% filter(pop == "HP")
head(tbl_HP)
ords_HP=plotAdmixture(data=tbl_HP,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)

pdf("HP_Admix.pdf", width = 2, height = 2)
ords_HP=plotAdmixture(data=tbl_HP,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)
dev.off()

#Plot only PD
tbl_PD <- tbl %>% filter(pop == "Punta Donato")
head(tbl_PD)
ords_PD=plotAdmixture(data=tbl_PD,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)

pdf("PD_Admix.pdf", width = 2, height = 2)
ords_PD=plotAdmixture(data=tbl_PD,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)
dev.off()


#Plot only SP
tbl_SP <- tbl %>% filter(pop == "STRI point")
head(tbl_SP)
ords_SP=plotAdmixture(data=tbl_SP,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)

pdf("SP_Admix.pdf", width = 2, height = 2)
ords_SP=plotAdmixture(data=tbl_SP,npops=3,grouping.method="distance",vshift=0.1,colors=cols_lineages_k3)
dev.off()
