#############################################################################
########################### Siderastrea Siderea #############################
########################## 2b-RAD data analysis #############################
#############################################################################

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
library(NatParksPalettes)
library(lme4)

setwd("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids")

#plate1=read.table("all_SSID_bams_lineages_removalinfo.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.
#head(plate1)
#plate2=read.table("Aden_2bRAD_Plate1.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.
#head(plate2)
#missing_bam_rows <- is.na(plate1$bam)
#bam_map <- setNames(plate2$bam, plate2$SampleID)
#plate1$bam[missing_bam_rows] <- bam_map[as.character(plate1$SampleID[missing_bam_rows])]
#head(plate1)
#remove rows where column 1 is NA (bams do not exist)
#plate1 <- plate1[!is.na(plate1$bam), ]
#write.csv(plate1, "bams.csv", row.names = FALSE) 

#add alignment rates to new files
#alignrate = data.frame(read.table("alignmentRates_SSIDgenome", header=TRUE, sep=" "))
#plate1 <- plate1 %>%
#  mutate(key = str_replace(bam, "\\.bam$", ""))  # remove .bam extension
#alignrate <- alignrate %>%
#  mutate(key = str_replace(bam, "\\.sam$", ""))  # remove .sam extension

#plate1 <- plate1 %>%
#  left_join(alignrate %>% select(key, alignment_rate_new = alignment_rate), by = "key") %>%
#  mutate(alignment_rate = ifelse(is.na(alignment_rate), alignment_rate_new, alignment_rate)) %>%
#  select(-alignment_rate_new, -key)


#bams=data.frame(read.table("bams", header=FALSE)) # list of bam files
#colnames(bams)<- "bam"
#head(bams)

#filter plate 1 to only include samples from bams
#i2p = plate1 %>%
#  filter(bam %in% bams$bam)
#sort i2p to be in the same order as bams
#i2p = i2p[match(bams$bam, i2p$bam), ]

# loading individual to population correspondences
#i2p=read.table("all_SSID_bams_lineages_removalinfo.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.
#head(i2p)
#write_csv(i2p, "final_bams_lineage_removal.csv") # save as csv

#################
#load in files
bams=data.frame(read.table("bams", header=FALSE)) # list of bam files
colnames(bams)<- "bam"
head(bams)

i2p=read.table("final_bams_lineage_removal_alignment2.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.
head(i2p)
# final_bams_lineage_removal2 : only panama samples from plates one, two, and hannah
# final_bams_lineage_removal : all SSID samples (panama, curacao, and belize)

#creating a column summarizing important characteristics (id, site, depth)
i2p = i2p %>%
  unite("id_site_depth",c('SampleID',"Site","Actual_depth"), sep = "_", na.rm = FALSE, remove = FALSE) 


# sort i2p in the same order as bams
i2p = i2p[match(bams$bam, i2p$bam), ]


#count total number of sequenced samples across projects/years
Ch1 <- i2p[i2p$Project != "Hannah known lineages", ]
Ch1_notechreps = Ch1[Ch1$techrep_to_remove != "y" | is.na(Ch1$techrep_to_remove), ]
Ch1_CI = Ch1_notechreps[Ch1_notechreps$Site == "Cristobal Island", ]
Ch1_PD = Ch1_notechreps[Ch1_notechreps$Site == "Punta Donato", ]
Ch1_SP = Ch1_notechreps[Ch1_notechreps$Site == "STRI point", ]
Ch1_HP = Ch1_notechreps[Ch1_notechreps$Site == "Hospital Point", ]

Ch1_plate1 = Ch1[Ch1$lane == "1", ]
Ch1_plate1_notechreps = Ch1_plate1[Ch1_plate1$techrep_to_remove != "y" | is.na(Ch1_plate1$techrep_to_remove), ]
Ch1_plate2 = Ch1[Ch1$lane != "1", ]
Ch1_plate2_notechreps = Ch1_plate2[Ch1_plate2$techrep_to_remove != "y" | is.na(Ch1_plate2$techrep_to_remove), ]

Hannah <- i2p[i2p$Project == "Hannah known lineages", ]
Hannah_plate1 = Hannah[Hannah$lane == "1", ]
Hannah_oldpaper = Hannah[Hannah$lane != "1", ]
Hannah_techreps = Hannah_oldpaper[Hannah_oldpaper$techrep_to_remove == "y", ]
p2022 <- i2p[i2p$Project == "Panama 2022", ]
p2022_plate1 = p2022[p2022$lane == "1", ]
p2022_plate1_notechreps = p2022_plate1[p2022_plate1$techrep_to_remove != "y" | is.na(p2022_plate1$techrep_to_remove), ]
p2022_plate2 = p2022[p2022$lane != "1", ]
p2022_plate2_notechreps = p2022_plate2[p2022_plate2$techrep_to_remove != "y" | is.na(p2022_plate2$techrep_to_remove), ]

check = intersect(p2022_plate1$SampleID, p2022_plate2$SampleID) #make sure there are no samples that are the same in both plates

p2023 <- i2p[i2p$Project == "Panama 2023", ]
p2023_plate1 = p2023[p2023$lane == "1", ]
p2023_plate2 = p2023[p2023$lane != "1", ]
p2023_plate2_notechreps = p2023_plate2[p2023_plate2$techrep_to_remove != "y" | is.na(p2023_plate2$techrep_to_remove), ]

p2024 <- i2p[i2p$Project == "Panama 2024", ]


###############################################################################
# find depth metadata
# filter for Panama samples
i2p_meta = i2p %>%
  filter(region == "Panama") %>%
  filter(!is.na(Actual_depth)) # remove samples with no depth info

# convert depth to meters
i2p_meta$Actual_depth_m = i2p_meta$Actual_depth * 0.3048 

# find the depth range for each site
SP_stats <- i2p_meta %>%
  filter(Site == "STRI point") %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))
PD_stats <- i2p_meta %>%
  filter(Site == "Punta Donato") %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))
CI_stats <- i2p_meta %>%
  filter(Site == "Cristobal Island") %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))
HP_stats <- i2p_meta %>%
  filter(Site == "Hospital Point") %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))

L1_stats <- i2p_meta %>%
  filter(lineage == 1) %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            median_depth = median(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))
L2_stats <- i2p_meta %>%
  filter(lineage == 2) %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            median_depth = median(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))
L3_stats <- i2p_meta %>%
  filter(lineage == 3) %>%
  summarise(mean_depth = mean(Actual_depth_m, na.rm = TRUE),
            median_depth = median(Actual_depth_m, na.rm = TRUE),
            min_depth = min(Actual_depth_m, na.rm = TRUE),
            max_depth = max(Actual_depth_m, na.rm = TRUE))

#Create a supp table of sample sizes of total N for lineages at each site and number of clones
summarized_table <- i2p_meta %>%
  group_by(Site, lineage) %>%
  summarise(total_samples = n(),
            clones = sum(!is.na(Clones)))


###############################################################################
#### cluster dendrograms ####

## make first cluster dendrograms with all samples to figure out clones
ma = as.matrix(read.table("myresult.ibsMat")) 
colnames(ma)=i2p$id_site_depth
rownames(ma)=i2p$id_site_depth
head(ma)

which(is.na(ma), arr.ind = TRUE)

hc=hclust(as.dist(ma),"ave")
plot(hc,cex=0.5)  # this shows how similar clones are
abline(h=0.15, col='grey', lwd=1.5, lty=2)


###############################################################################
ma2 = as.matrix(read.table("myresult2.ibsMat")) 
colnames(ma2)=i2p$id_site_depth
rownames(ma2)=i2p$id_site_depth
head(ma2)

which(is.na(ma2), arr.ind = TRUE)

ids_to_remove <- unique(c(rownames(ma2)[which(is.na(ma2), arr.ind = TRUE)[,1]], colnames(ma2)[which(is.na(ma2), arr.ind = TRUE)[,2]]))
ids_to_remove # remove all of these from main metadata file too by putting "y" in the remove_lowquality column

i2p$remove_lowquality[i2p$id_site_depth %in% ids_to_remove] <- "y"


ma2_nona = ma2[!rownames(ma2) %in% ids_to_remove, !colnames(ma2) %in% ids_to_remove]

hc2=hclust(as.dist(ma2_nona),"ave")
plot(hc2,cex=0.5)  # this shows how similar clones are
abline(h=0.15, col='red', lwd=1.5, lty=2)

#list the samples below 0.15
clones <- rownames(ma2_nona)[hc2$height < 0.15]
clones

###############################################################################
###############################################################################
#make a bams list with tech reps removed that have lower mapping rates
# Keep only rows where remove_lowquality is not "y"
i2p <- i2p[
    (is.na(i2p$remove_lowquality)    | i2p$remove_lowquality != "y"),
]

# Keep only rows where techrep_to_remove is not "y"
notechreps <- i2p$bam[i2p$techrep_to_remove != "y" | is.na(i2p$techrep_to_remove)]
print(notechreps)
#write.table(notechreps, file = "bams_notechreps", quote = FALSE, row.names = FALSE, col.names = FALSE)

# counting the number of samples successfully sequenced from Panama 2022/2023
#count_notechreps <- subset(i2p, i2p$Project != "Hannah known lineages")
#count_total <- count_notechreps$bam[count_notechreps$techrep_to_remove != "y" | is.na(count_notechreps$techrep_to_remove)]

# now no clones
noclones <- i2p$bam[
  (is.na(i2p$techrep_to_remove) | i2p$techrep_to_remove != "y") &
    (is.na(i2p$clone_to_remove)   | i2p$clone_to_remove != "y")
]
print(noclones)
#write.table(noclones, file = "bams_noclones", quote = FALSE, row.names = FALSE, col.names = FALSE)

###############################################################################
###############################################################################
###############################################################################
## now make hclust without duplicates and with low coverage samples removed

ma_notechreps = as.matrix(read.table("myresult.notechreps.ibsMat")) 
#filter i2p to remove tech reps
i2p_notechreps <- i2p[is.na(i2p$techrep_to_remove) | i2p$techrep_to_remove != "y", ]
i2p_notechreps <- i2p_notechreps[is.na(i2p_notechreps$remove_lowquality) | i2p_notechreps$remove_lowquality != "y", ]

colnames(ma_notechreps)=i2p_notechreps$id_site_depth
rownames(ma_notechreps)=i2p_notechreps$id_site_depth

which(is.na(ma_notechreps), arr.ind = TRUE)

ids_to_remove <- unique(c(rownames(ma_notechreps)[which(is.na(ma_notechreps), arr.ind = TRUE)[,1]], colnames(ma_notechreps)[which(is.na(ma_notechreps), arr.ind = TRUE)[,2]]))
ids_to_remove

ma_notechreps = ma_notechreps[!rownames(ma_notechreps) %in% ids_to_remove, !colnames(ma_notechreps) %in% ids_to_remove]

hc_notechreps=hclust(as.dist(ma_notechreps),"ave")
plot(hc_notechreps,cex=0.5)  
abline(h=0.15, col='grey', lwd=1.5, lty=2)
# export this dendrogram as a pdf 

# count number of clones in each lineage
clones_L1 <- i2p_notechreps[i2p_notechreps$lineage == 1,]
sum(!is.na(clones_L1$Clones))
                    
clones_L2 <- i2p_notechreps[i2p_notechreps$lineage == 2,]
sum(!is.na(clones_L2$Clones))

clones_L3 <- i2p_notechreps[i2p_notechreps$lineage == 3,]
sum(!is.na(clones_L3$Clones))

###############################################################################

ma_nodups = as.matrix(read.table("myresult.noclones.ibsMat")) 
i2p_nodups <- i2p_notechreps[is.na(i2p_notechreps$clone_to_remove) | i2p_notechreps$clone_to_remove != "y", ]
i2p_nodups <- i2p_nodups[is.na(i2p_nodups$remove_lowquality) | i2p_nodups$remove_lowquality != "y", ]
#write.table(i2p_nodups$bam, file = "bams_noclones", quote = FALSE, row.names = FALSE, col.names = FALSE)
#write.csv(i2p_nodups, "i2p_nodups.csv", row.names = FALSE)

colnames(ma_nodups)=i2p_nodups$id_site_depth
rownames(ma_nodups)=i2p_nodups$id_site_depth
which(is.na(ma_nodups), arr.ind = TRUE)

ids_to_remove <- unique(c(rownames(ma_nodups)[which(is.na(ma_nodups), arr.ind = TRUE)[,1]], colnames(ma_nodups)[which(is.na(ma_nodups), arr.ind = TRUE)[,2]]))
ids_to_remove

ma_nodups = ma_nodups[!rownames(ma_nodups) %in% ids_to_remove, !colnames(ma_nodups) %in% ids_to_remove]

hc_nodups=hclust(as.dist(ma_nodups),"ave")
plot(hc_nodups,cex=0.5)  

#manually fill in excel file with lineage information

ma_noLD = as.matrix(read.table("myresult.noLD.ibsMat")) 
i2p_nodups <- i2p_notechreps[is.na(i2p_notechreps$clone_to_remove) | i2p_notechreps$clone_to_remove != "y", ]
i2p_nodups <- i2p_nodups[is.na(i2p_nodups$remove_lowquality) | i2p_nodups$remove_lowquality != "y", ]
#write.table(i2p_nodups$bam, file = "bams_noclones", quote = FALSE, row.names = FALSE, col.names = FALSE)
#write.csv(i2p_nodups, "i2p_nodups.csv", row.names = FALSE)

colnames(ma_noLD)=i2p_nodups$id_site_depth
rownames(ma_noLD)=i2p_nodups$id_site_depth
which(is.na(ma_noLD), arr.ind = TRUE)

ids_to_remove <- unique(c(rownames(ma_noLD)[which(is.na(ma_noLD), arr.ind = TRUE)[,1]], colnames(ma_noLD)[which(is.na(ma_noLD), arr.ind = TRUE)[,2]]))
ids_to_remove

ma_noLD = ma_noLD[!rownames(ma_noLD) %in% ids_to_remove, !colnames(ma_noLD) %in% ids_to_remove]

hc_nodups=hclust(as.dist(ma_noLD),"ave")
plot(hc_nodups,cex=0.5)  
abline(h=0.28, col='red', lwd=1.5, lty=2)


#### Make bam lists for lineages ####
i2p_nodups_L1 <- i2p_nodups[i2p_nodups$lineage == 1, ]
#write.table(i2p_nodups_L1$bam, file = "bams_L1", quote = FALSE, row.names = FALSE, col.names = FALSE)

i2p_nodups_L2 <- i2p_nodups[i2p_nodups$lineage == 2, ]
#write.table(i2p_nodups_L2$bam, file = "bams_L2", quote = FALSE, row.names = FALSE, col.names = FALSE)

i2p_nodups_L3 <- i2p_nodups[i2p_nodups$lineage == 3, ]
#write.table(i2p_nodups_L3$bam, file = "bams_L3", quote = FALSE, row.names = FALSE, col.names = FALSE)

#### Check mapping rates across lineages ####
i2p_nodups$alignment_rate = as.numeric(i2p_nodups$alignment_rate)
i2p_nodups$lineage = as.factor(i2p_nodups$lineage)

#check overall average alignment rate and file size
mean(i2p_nodups$alignment_rate, na.rm = TRUE) #86.91887
median(i2p_nodups$alignment_rate, na.rm = TRUE) #89.84
mean(i2p_nodups$file_size, na.rm = TRUE) #718092
median(i2p_nodups$file_size, na.rm = TRUE) #594094

ggplot(i2p_nodups, aes(x = lineage, y = alignment_rate, fill = lineage)) +
  geom_boxplot() +
  geom_jitter(width = 0.2) +
  labs(title = "mapping rate",
       x = "Lineage",
       y = "Alignment Rate (%)") +
  theme_minimal() +
  scale_fill_viridis_d() #+
  #ylim(40,100)

#also check file size
ggplot(i2p_nodups, aes(x = lineage, y = file_size, fill = lineage)) +
  geom_boxplot() +
  geom_jitter(width = 0.2) +
  labs(title = "file size",
       x = "Lineage",
       y = "File Size (# of reads)") +
  theme_minimal() +
  scale_fill_viridis_d()

# ANOVA to test for differences in mapping rates and file size across lineages
anova_result <- aov(alignment_rate ~ lineage, data = i2p_nodups)
summary(anova_result)
TukeyHSD(anova_result)

anova_result2 <- aov(file_size ~ lineage, data = i2p_nodups)
summary(anova_result2)


## Check missingness in RAxML input file
phy = read.table("raxml.noLD.min4.phy", header=FALSE)
phy = phy[-1, ]

colnames(phy) = c("bam", "sequence")

# calculate percentage of each sequence that is not ATCG
phy$missingness = sapply(phy$sequence, function(x) {
  seq_length = nchar(x)
  num_ATCG = sum(str_count(x, "[ATCG]"))
  missing_percentage = (seq_length - num_ATCG) / seq_length * 100
  return(missing_percentage)
})

#merge i2p_nodups with phy to get lineage information for each sample
phy_lineage = merge(phy, i2p_nodups[, c("bam", "lineage")], by.x = "bam", by.y = "bam", all.x = TRUE)

ggplot(phy_lineage, aes(x = lineage, y = missingness, fill = lineage)) +
  geom_boxplot() +
  geom_jitter(width = 0.2) +
  labs(title = "missingness in RAxML input file",
       x = "Lineage",
       y = "Missingness (%)") +
  theme_minimal() +
  scale_fill_viridis_d() +
  ylim(0,100)

#find specific sites within phy$sequence with high missingness
missingness_by_site <- sapply(1:nchar(phy$sequence[1]), function(i) {
  site_sequences <- substr(phy$sequence, i, i)
  num_ATCG <- sum(str_count(site_sequences, "[ATCG]"))
  missing_percentage <- (length(site_sequences) - num_ATCG) / length(site_sequences) * 100
  return(missing_percentage)
})
missingness_by_site


###############################################################################
###############################################################################
###############################################################################
#----- PCoA based on IBS with no linkage (retain sites >1kb distance and R^2<0.15)
ma_noLD = as.matrix(read.table("myresult.noLD.ibsMat"))
colnames(ma_noLD)=i2p_nodups$id_site_depth
rownames(ma_noLD)=i2p_nodups$id_site_depth

# all clones and tech reps removed
conds = data.frame(cbind(i2p_nodups$SampleID, i2p_nodups$Actual_depth, i2p_nodups$Site, i2p_nodups$lineage, i2p_nodups$region, i2p_nodups$alignment_rate, i2p_nodups$file_size, i2p_nodups$Project, i2p_nodups$PolypDens))
colnames(conds) = c("SampleID","Depth","Site","lineage","region","alignment_rate","file_size","Project","PolypDens")
conds$Site = as.factor(conds$Site)
conds$Depth = as.numeric(conds$Depth)
conds$lineage = as.factor(conds$lineage)
conds$Depth_m = conds$Depth * 0.3048 # add a column to convert depth from feet to meters
conds$region = as.factor(conds$region)
conds$PolypDens = as.numeric(conds$PolypDens)

#count number of samples in Hannah's project vs Panama 2022/2023
Hannah <- conds[conds$Project == "Hannah known lineages", ]

#save metadata as csv
#write.csv(conds, "Site_Lineage_Depth.csv")


pp0 = capscale(ma_noLD~1) #This is unconstrained dbRDA (equivalent to a PCoA)
plot(pp0$CA$eig) #eigenvectors

# find % variance explained - eigenvector for MDS1 / sum of remaining eigenvectors
eigs = as.data.frame(pp0$CA$eig)
head(eigs)
# % variance explained by MDS1 = 25.2% variance
eigs[1,1]/sum(eigs) # 0.2520832
# % variance explained by MDS2 = 3.4% variance explained
eigs[2,1]/sum(eigs) # 0.0335615

axes2plot=c(1,2)  # select pc 1 and 2
pca_l <- as.data.frame(pp0$CA$u[,axes2plot])

#save a dataframe with PC axes 1-5
pca_l_all <- as.data.frame(pp0$CA$u[,1:5])
#write.csv(pca_l_all, "PCA_axes_noLD.csv", row.names = TRUE)


cols_site <- c("#A2FAA3", "#9AE2AA", "#92C9B1", "#719FA6", 
              "#4F759B", "#5D5179", "#571F4E")

cols_lineages <- c("#00798C", "#D1495B", "#EDAE49")


#colored by site
MDS1_2_site = ggplot(pca_l, aes(MDS1, MDS2)) +
  theme_bw() +
  geom_point(aes(colour=conds$Site), size = 3, alpha = 0.85)  +
  scale_color_manual(values=cols_site) + 
  labs(color="Site",shape="Lineage") +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black")) + 
  xlab("MDS1 (25.2% explained variance)") +
  ylab("MDS2 (3.4% explained variance)") 
MDS1_2_site

#colored by lineage
MDS1_2_lineage = ggplot(pca_l, aes(MDS1, MDS2)) +
  theme_bw(base_size = 20) +
  geom_point(aes(colour = conds$lineage), size = 1.5, alpha = 0.85, shape = 16, stroke = 0)  +
  scale_color_manual(values=cols_lineages) + 
  labs(color="Lineage") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),  
        axis.text = element_text(size = 5, colour = "black"),
        axis.title = element_text(size = 6, colour = "black"),
        legend.position = "NONE",
        panel.border = element_rect(colour = "black", linewidth = 0.25),
        axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        axis.ticks.length = unit(1, "pt")) + 
  xlab("MDS1 (25.2% explained variance)") +
  ylab("MDS2 (3.4% explained variance)") 
MDS1_2_lineage
ggsave("PCoA_Lineage.pdf", plot = MDS1_2_lineage, width = 2.6, height = 2, units = "in", dpi = 300)

# % variance explained by MDS2 = 3.4% variance
eigs[2,1]/sum(eigs) # 0.0335615
# % variance explained by MDS3 = 1.7% variance explained
eigs[3,1]/sum(eigs) # 0.01677083

axes2plot=c(2,3)
pca_23 <- as.data.frame(pp0$CA$u[,axes2plot])

MDS2_3_lineage = ggplot(pca_23, aes(MDS2, MDS3)) +
  theme_bw(base_size = 20) +
  geom_point(aes(colour=conds$lineage), size = 3, alpha = 0.85)  +
  scale_color_manual(values=cols_lineages) + 
  labs(color="Lineage") +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 18, colour = "black")) + 
  xlab("MDS1 (3.4% explained variance)") +
  ylab("MDS2 (1.7% explained variance)") 
MDS2_3_lineage


###############################################################################
# dbRDAs do not work on full dataset due to missing data for previous projects
# ----- now dbRDA with Site
pp_site = capscale(ma_noLD~Site,conds) #dbRDA constrained by site
plot(pp_site$CA$eig) #eigenvectors

# find % variance explained - eigenvector for MDS1 / sum of remaining eigenvectors
eigs = as.data.frame(pp_site$CA$eig)
head(eigs)
# % variance explained by MDS1 = 16.1% variance
eigs[1,1]/sum(eigs) # 0.1614811
# % variance explained by MDS2 = 3.6% variance explained
eigs[2,1]/sum(eigs) # 0.0361202

axes2plot=c(1,2)  
pca_s <- as.data.frame(pp_site$CA$u[,axes2plot])

MDS1_2_site = ggplot(pca_s, aes(MDS1, MDS2)) +
  theme_bw() +
  geom_point(aes(colour=conds$Site, shape=conds$lineage), size = 3, alpha = 0.8)  +
  scale_color_manual(values=cols_site) + 
  labs(color="Site",shape="Lineage") +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black")) +
  stat_ellipse(type = "t",
               aes(color = conds$Site), show.legend = NA, lwd = 0.75) +
  xlab("MDS1 (16.1% explained variance)") +
  ylab("MDS2 (3.6% explained variance)") 
MDS1_2_site


# % variance explained by MDS2 = 3.6% variance
eigs[2,1]/sum(eigs) # 0.0361202
# % variance explained by MDS3 = 1.9% variance explained
eigs[3,1]/sum(eigs) # 0.01910151

axes2plot=c(2,3)
pca_s2 <- as.data.frame(pp_site$CA$u[,axes2plot])
MDS2_3_site = ggplot(pca_s2, aes(MDS2, MDS3)) +
  theme_bw() +
  geom_point(aes(colour=conds$Site, shape=conds$lineage), size = 3, alpha = 0.8)  +
  scale_color_manual(values=cols_site) + 
  labs(color="Site",shape="Lineage") +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black")) +
  stat_ellipse(type = "t",
               aes(color = conds$Site), show.legend = NA, lwd = 0.75) +
  xlab("MDS2 (3.6% explained variance)") +
  ylab("MDS3 (1.9% explained variance)") 
MDS2_3_site

###############################################################################
################################### Stats #####################################
###############################################################################

# PERMANOVA
adonis2(ma_noLD ~ lineage * Site, conds, permutations = 999, method = "euclidean", by = "terms")


###############################################################################
################################ Fst Table ##################################
###############################################################################
library(reshape2)

# first, get bams lists for each lineage from i2p_nodups
i2p_L1 <- i2p_nodups %>%
  filter(lineage == "1")
bams_L1 <- i2p_L1$bam
#write.table(bams_L1, file = "bams_L1", quote = FALSE, row.names = FALSE, col.names = FALSE)

i2p_L2 <- i2p_nodups %>%
  filter(lineage == "2")
bams_L2 <- i2p_L2$bam
#write.table(bams_L2, file = "bams_L2", quote = FALSE, row.names = FALSE, col.names = FALSE)

i2p_L3 <- i2p_nodups %>%
  filter(lineage == "3")
bams_L3 <- i2p_L3$bam
#write.table(bams_L3, file = "bams_L3", quote = FALSE, row.names = FALSE, col.names = FALSE)

# Define Fst values from 2bRAD workflow
fst_values <- c(0.185092, 0.158246, 0.100004)

fst_matrix <- matrix(0, nrow = 3, ncol = 3)

# Assign Fst values to the lower triangular part of the matrix
fst_matrix[2, 1] <- fst_values[1] # L2 to L1
fst_matrix[3, 1] <- fst_values[2] # L3 to L1
fst_matrix[3, 2] <- fst_values[3] # L3 to L2

# Define row and column names
rownames(fst_matrix) <- colnames(fst_matrix) <- c("L1", "L2", "L3")

# Melt the matrix to a long format data frame
fst_df_long <- melt(fst_matrix, varnames = c("Var1", "Var2"), value.name = "Fst")
fst_df_long <- fst_df_long %>% 
  filter(!row_number() %in% c(4, 7, 8))

# Create the heatmap
ggplot(data = fst_df_long, aes(x = Var2, y = Var1, fill = Fst)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#92C9B1", high = "#719FA6") +
  geom_text(aes(label = round(Fst, 2)), vjust = 0.75, size = 7, color = "black") +  # Increase text size in tiles
  theme_minimal(base_size = 30) +  # Increase base size of all text
  labs(x = "", y = "") +
  theme(axis.text.x= element_text(color = "black"),  # Setting x-axis labels at the top
        axis.text.y = element_text(color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

###############################################################################
############################## Outlier Loci ###################################
###############################################################################

annotated12 <- (read.csv("annotated12.csv"))
annotated13 <- (read.csv("annotated13.csv"))
annotated23 <- (read.csv("annotated23.csv"))

genes12 <- annotated12 %>%
  filter(!is.na(gene), gene != "") %>%
  pull(gene) %>%
  unique()

genes13 <- annotated13 %>%
  filter(!is.na(gene), gene != "") %>%
  pull(gene) %>%
  unique()

genes23 <- annotated23 %>%
  filter(!is.na(gene), gene != "") %>%
  pull(gene) %>%
  unique()

# find the unique genes across all three comparisons
unique_genes <- unique(c(genes12, genes13, genes23))

# Find overlapping genes
shared_outliers <- Reduce(intersect, list(genes12, genes13, genes23))
print(shared_outliers)

shared_12_13 <- intersect(genes12, genes13)
shared_12_23 <- intersect(genes12, genes23)
shared_13_23 <- intersect(genes13, genes23)

list(
  shared_outliers = shared_outliers,
  shared_12_13 = shared_12_13,
  shared_12_23 = shared_12_23,
  shared_13_23 = shared_13_23
)

#make this a table and save as csv
overlap_table <- data.frame(
  Lineage = c("L1", "L2", "L3"),
  Genes = c(paste(shared_12_13, collapse = ", "), 
                   paste(shared_12_23, collapse = ", "), 
                   paste(shared_13_23, collapse = ", "))
)
#write.csv(overlap_table, "outliers.csv", row.names = FALSE)


#################################################################################
############################# Sliding window Fst ################################
#################################################################################
# sliding window Fst from command line 
# Load required package
library(qqman)

# L1 vs L2
fst12 <- read.table("p12.fst.window", header = FALSE, fill = TRUE, skip = 1)
colnames(fst12) <- c("region", "chr", "midPos", "Nsites", "meanFst")
fst12$midPos <- as.numeric(fst12$midPos)
#remove chromosomes with "CAX" in their name
fst12 <- fst12[!grepl("CAX", fst12$chr), ]
# Convert chromosome to character, then to factor
fst12$chr <- as.character(fst12$chr)
fst12$chr <- factor(fst12$chr, levels = unique(fst12$chr))
# Remove rows with NAs in critical columns
fst12 <- fst12[!is.na(fst12$chr) & !is.na(fst12$midPos) & !is.na(fst12$meanFst), ]
# Create numeric chromosome codes
fst12$chr_numeric <- as.numeric(fst12$chr)
# Add SNP IDs
fst12$SNP <- paste0("SNP", seq_len(nrow(fst12)))
# Plot using numeric chromosome column
# make points with Fst > 0.5 green and add labels for those points
manhattan(fst12,
          chr = "chr_numeric",
          bp = "midPos",
          p = "meanFst",
          snp = "SNP",
          logp = FALSE,
          ylab = "Fst",
          highlight = fst12$SNP[fst12$meanFst > 0.5],
          annotatePval = 0.5,
          annotateTop = TRUE)
# extract rows where meanFst > 0.5 and keep all column data
fst12_cool_SNPs<- fst12[fst12$meanFst > 0.5, ]


# L1 vs L3
fst13 <- read.table("p13.fst.window", header = FALSE, fill = TRUE, skip = 1)
colnames(fst13) <- c("region", "chr", "midPos", "Nsites", "meanFst")
fst13$midPos <- as.numeric(fst13$midPos)
#remove chromosomes with "CAX" in their name
fst13 <- fst13[!grepl("CAX", fst13$chr), ]
# Convert chromosome to character, then to factor
fst13$chr <- as.character(fst13$chr)
fst13$chr <- factor(fst13$chr, levels = unique(fst13$chr))
# Remove rows with NAs in critical columns
fst13 <- fst13[!is.na(fst13$chr) & !is.na(fst13$midPos) & !is.na(fst13$meanFst), ]
# Create numeric chromosome codes
fst13$chr_numeric <- as.numeric(fst13$chr)
# Add SNP IDs
fst13$SNP <- paste0("SNP", seq_len(nrow(fst13)))
# Plot using numeric chromosome column
# make points with Fst > 0.5 green and add labels for those points
manhattan(fst13,
          chr = "chr_numeric",
          bp = "midPos",
          p = "meanFst",
          snp = "SNP",
          logp = FALSE,
          ylab = "Fst",
          highlight = fst13$SNP[fst13$meanFst > 0.5],
          annotatePval = 0.5,
          annotateTop = TRUE)
# extract rows where meanFst > 0.5 and keep all column data
fst13_cool_SNPs<- fst13[fst13$meanFst > 0.5, ]


# L2 vs L3
fst23 <- read.table("p23.fst.window", header = FALSE, fill = TRUE, skip = 1)
colnames(fst23) <- c("region", "chr", "midPos", "Nsites", "meanFst")
fst23$midPos <- as.numeric(fst23$midPos)
#remove chromosomes with "CAX" in their name
fst23 <- fst23[!grepl("CAX", fst23$chr), ]
# Convert chromosome to character, then to factor
fst23$chr <- as.character(fst23$chr)
fst23$chr <- factor(fst23$chr, levels = unique(fst23$chr))
# Remove rows with NAs in critical columns
fst23 <- fst23[!is.na(fst23$chr) & !is.na(fst23$midPos) & !is.na(fst23$meanFst), ]
# Create numeric chromosome codes
fst23$chr_numeric <- as.numeric(fst23$chr)
# Add SNP IDs
fst23$SNP <- paste0("SNP", seq_len(nrow(fst23)))
# Plot using numeric chromosome column
# make points with Fst > 0.5 green and add labels for those points
manhattan(fst23,
          chr = "chr_numeric",
          bp = "midPos",
          p = "meanFst",
          snp = "SNP",
          logp = FALSE,
          ylab = "Fst",
          highlight = fst23$SNP[fst23$meanFst > 0.5],
          annotatePval = 0.5,
          annotateTop = TRUE)
# extract rows where meanFst > 0.5 and keep all column data
fst23_cool_SNPs<- fst23[fst23$meanFst > 0.5, ]

################################################################################
################### Find annotations for outlier Fst Windows ###################
################################################################################

gff <- read_tsv("SiderastreaSiderea.gff",
                comment = "##",
                col_names = c("seqid", "source", "type", "start", "end",
                              "score", "strand", "phase", "attributes"))

# Split the attributes column into key-value pairs
gff_parsed <- gff %>%
  mutate(attributes = str_split(attributes, ";")) %>%
  unnest(attributes) %>%
  separate(attributes, into = c("key", "value"), sep = "=", fill = "right") %>%
  pivot_wider(names_from = key, values_from = value)
#write_csv(gff_parsed, "parsed_gff.csv")

fst12_cool_SNPs <- fst12_cool_SNPs %>%
  mutate(chr_clean = sub("^.*\\|", "", chr))  # keeps last field after last '|' to match seqid in annotation file
fst12_cool_SNPs$midPos <- as.numeric(fst12_cool_SNPs$midPos)

fst13_cool_SNPs <- fst13_cool_SNPs %>%
  mutate(chr_clean = sub("^.*\\|", "", chr))  # keeps last field after last '|' to match seqid in annotation file
fst13_cool_SNPs$midPos <- as.numeric(fst13_cool_SNPs$midPos)

fst23_cool_SNPs <- fst23_cool_SNPs %>%
  mutate(chr_clean = sub("^.*\\|", "", chr))  # keeps last field after last '|' to match seqid in annotation file
fst23_cool_SNPs$midPos <- as.numeric(fst23_cool_SNPs$midPos)

# Filter only annotated mRNA or gene entries
annotated_genes <- gff_parsed %>%
  filter(type %in% c("gene", "mRNA")) %>%
  filter(!is.na(em_desc) & em_desc != "") %>%
  mutate(chr_clean = str_replace(seqid, ".*\\|", ""))  # Clean up if needed to match SNP chr names
annotated_genes$start <- as.numeric(annotated_genes$start)
annotated_genes$end <- as.numeric(annotated_genes$end)

# join SNPs with annotated genes based on chromosome and position overlap
fst12_annotated_snps <- fst12_cool_SNPs %>%
  inner_join(annotated_genes, by = c("chr_clean" = "chr_clean")) %>%
  filter(midPos >= start & midPos <= end)
fst12_annotated_snps %>%
  select(SNP, chr_clean, midPos, ID, em_desc, em_target, em_PFAMs)

fst13_annotated_snps <- fst13_cool_SNPs %>%
  inner_join(annotated_genes, by = c("chr_clean" = "chr_clean")) %>%
  filter(midPos >= start & midPos <= end)
fst13_annotated_snps %>%
  select(SNP, chr_clean, midPos, ID, em_desc, em_target, em_PFAMs)

fst23_annotated_snps <- fst23_cool_SNPs %>%
  inner_join(annotated_genes, by = c("chr_clean" = "chr_clean")) %>%
  filter(midPos >= start & midPos <= end)
fst23_annotated_snps %>%
  select(SNP, chr_clean, midPos, ID, em_desc, em_target, em_PFAMs)


###############################################################################
############################### Theta Stats ###################################
###############################################################################
# Calculating nucleotide diversity (π) and effective population size (Ne)

library(data.table)

# Read the windowed theta files
L1 <- fread("L1.thetasWindow.gz.pestPG")
L2 <- fread("L2.thetasWindow.gz.pestPG")
L3 <- fread("L3.thetasWindow.gz.pestPG")

L1$lineage <- "L1"
L2$lineage <- "L2"
L3$lineage <- "L3"

thetaAll <- bind_rows(L1, L2, L3)

# calculate per-site nucleotide diversity per window
thetaAll <- thetaAll %>%
  mutate(pi_per_site = tP / nSites)
head(thetaAll)

# Average per-site nucleotide diversity per chromosome and lineage
piChrom <- thetaAll[, .(
  mean_pi = mean(pi_per_site, na.rm = TRUE),
  median_pi = median(pi_per_site, na.rm = TRUE),
  n_windows = .N
), by = .(lineage, Chr)]

mu <- 2e-8  # mutation rate for acropora estimated by (Matz et al. 2018; Rippe et al. 2021)

# estimate Ne per chromosome using Ne=θ/4μ
piChrom <- piChrom %>%
  mutate(Ne = mean_pi / (4 * mu))

# make a summary table: mean genome-wide Ne per population
Summary <- piChrom[, .(
  NucDiv_mean   = mean(mean_pi, na.rm = TRUE),
  NucDiv_sd     = sd(mean_pi, na.rm = TRUE),
  Ne_mean       = mean(Ne, na.rm = TRUE),
  Ne_sd         = sd(Ne, na.rm = TRUE),
  n_chromosomes = .N
), by = .(lineage)]

piChrom      # per-chromosome pi and Ne
Summary      # genome-wide average Ne and pi per population

summaryTable <- piChrom[, .(
  meanπ = mean(mean_pi, na.rm = TRUE),
  meanNe = mean(Ne, na.rm = TRUE)
), by = lineage]
summaryTable

cols_lineages <- c("L1" = "#00798C", "L2" = "#D1495B", "L3" = "#EDAE49")
ggplot(piChrom, aes(x = lineage, y = median_pi, fill = lineage, color = lineage)) +
  geom_boxplot(alpha = 0.7) + 
  geom_jitter(width = 0.2, size = 2, alpha = 0.8) + 
  labs(
    x = "Lineage",
    y = bquote("Median nucleotide diversity ("*pi*") per chromosome")
  ) +
  scale_fill_manual(values = cols_lineages) +
  scale_color_manual(values = cols_lineages) +
  theme_bw() +
  theme_bw() +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black"))

# statistical differences across Lineages?
library(dunn.test)
kruskal.test(pi_per_site ~ lineage, thetaAll) #yeehaw
dunn.test(thetaAll$pi_per_site, thetaAll$lineage, method = "bonferroni")
#genome wide nuc div is significantly different across lineages

###############################################################################
########################### Relatedness Analysis ##############################
###############################################################################
#L1
relatednessL1 <- read.table("L1relate.noLD_newres_names", header = TRUE)
head(relatednessL1)

ggplot(relatednessL1, aes(x = R0, y = R1, color = theta)) +
  geom_point() +
  scale_color_viridis_c(limits = c(0, 0.1), oob = scales::squish) +
  theme_minimal() +
  labs(title="L1", color="Theta") +
  xlim(0,1) +
  ylim(0.15,1)

plot(relatednessL1$R1, relatednessL1$KING, pch=20)
plot(relatednessL1$R0, relatednessL1$J1, pch=20)

#L2
relatednessL2 <- read.table("L2relate.noLD_newres_names", header = TRUE)
head(relatednessL2)

ggplot(relatednessL2, aes(x = R0, y = R1, color = theta)) +
  geom_point() +
  scale_color_viridis_c(limits = c(0, 0.1), oob = scales::squish) +
  theme_minimal() +
  labs(title="L2", color="Theta") +
  xlim(0,1) +
  ylim(0.15,1)

plot(relatednessL2$R1, relatednessL2$KING, pch=20)
plot(relatednessL2$R0, relatednessL2$J1, pch=20)

#L3
relatednessL3 <- read.table("L3relate.noLD_newres_names", header = TRUE)
head(relatednessL3)

ggplot(relatednessL3, aes(x = R0, y = R1, color = theta)) +
  geom_point() +
  scale_color_viridis_c(limits = c(0, 0.1), oob = scales::squish) +
  theme_minimal() +
  labs(title="L3", color="Theta") +
  xlim(0,1) +
  ylim(0.15,1)

plot(relatednessL3$R1, relatednessL3$KING, pch=20)
plot(relatednessL3$R0, relatednessL3$J1, pch=20)

# Combine all lineages for statistical testing
relatednessL1$Lineage <- '1'
relatednessL2$Lineage <- '2'
relatednessL3$Lineage <- '3'

df <- rbind(relatednessL1, relatednessL2, relatednessL3)
head(df)

# plot pairwise relatedness (rab) across lineages, with lines showing relatedness cutoffs
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
ggplot(df, aes(x = Lineage, y = rab, fill = Lineage, color = Lineage)) +
  geom_boxplot(alpha = 0.8) + 
  scale_fill_manual(values = cols_lineages) +
  scale_color_manual(values = cols_lineages) +
  theme_bw() +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black"),
        legend.position = "NONE") +
  geom_hline(yintercept = 0.37, linetype="dashed", color = "black") +
  geom_hline(yintercept = 0.1875, linetype="dashed", color = "black") +
  geom_hline(yintercept = 0.09375, linetype="dashed", color = "black") +
  labs(x = "Lineage", y = expression(R[ab]), fill = "Lineage", color = "Lineage")
ggsave("Related.pdf", width = 3, height = 3)


# statistical differences across Lineages?
kruskal.test(rab ~ Lineage, df) #yeehaw
dunn.test::dunn.test(df$rab, df$Lineage, method = "bonferroni")

anova <- aov(rab ~ Lineage, df) #yeehaw
summary(anova)
TukeyHSD(anova)

#summarize relationships
### FUNCTION TO CLASSIFY RELATIONSHIPS
# first-degree relatives (siblings, parents) > 0.37, second-degree relatives (cousins, grandparents) = 0.1875-0.375, and third-degree relatives (second cousins, great-grandparents) = 0.09375-0.1875.
classify_rel <- function(df) {
  with(df, ifelse(rab > 0.37, "First-degree",
                  ifelse(rab > 0.1875 & rab <= 0.37, "Second-degree",
                         ifelse(rab > 0.09375 & rab <= 0.1875, "Third-degree",
                                "Unrelated"))))
}


### FUNCTION TO SUMMARIZE FOR ONE DATA SET
summarize_Lineage <- function(df, Lineage_name) {
  df$class <- classify_rel(df)
  data.frame(
    Lineage = Lineage_name,
    first = sum(df$class == "First-degree"),
    second = sum(df$class == "Second-degree"),
    third = sum(df$class == "Third-degree"),
    unrelated = sum(df$class == "Unrelated"),
    total_pairs = nrow(df)
  )
}

### APPLY TO YOUR THREE DATA FRAMES
tab_L1 <- summarize_Lineage(relatednessL1, "L1")
tab_L2 <- summarize_Lineage(relatednessL2, "L2")
tab_L3 <- summarize_Lineage(relatednessL3, "L3")

### COMBINE TABLES
relationship_summary <- rbind(tab_L1, tab_L2, tab_L3)
relationship_summary

# Find which samples are more related
L1_id_map <- i2p_L1 %>%
  select(bam, id_site_depth)
relate_L1_RAB_mapped <- relatednessL1 %>%
  left_join(L1_id_map, by = c("sample1" = "bam")) %>%
  rename(sample1_id = id_site_depth) %>%
  left_join(L1_id_map, by = c("sample2" = "bam")) %>%
  rename(sample2_id = id_site_depth) %>%
  select(sample1_id, sample2_id, rab)
mean(relate_L1_RAB_mapped$rab)
relate_L1_RAB_mapped$Lineage <- "1"

L2_id_map <- i2p_L2 %>%
  select(bam, id_site_depth)
relate_L2_RAB_mapped <- relatednessL2 %>%
  left_join(L2_id_map, by = c("sample1" = "bam")) %>%
  rename(sample1_id = id_site_depth) %>%
  left_join(L2_id_map, by = c("sample2" = "bam")) %>%
  rename(sample2_id = id_site_depth) %>%
  select(sample1_id, sample2_id, rab)
mean(relate_L2_RAB_mapped$rab)
relate_L2_RAB_mapped$Lineage <- "2"

L3_id_map <- i2p_L3 %>%
  select(bam, id_site_depth)
relate_L3_RAB_mapped <- relatednessL3 %>%
  left_join(L3_id_map, by = c("sample1" = "bam")) %>%
  rename(sample1_id = id_site_depth) %>%
  left_join(L3_id_map, by = c("sample2" = "bam")) %>%
  rename(sample2_id = id_site_depth) %>%
  select(sample1_id, sample2_id, rab)
mean(relate_L3_RAB_mapped$rab)
relate_L3_RAB_mapped$Lineage <- "3"

# merge into one dataframe and save as csv
relatedness_mapped <- bind_rows(relate_L1_RAB_mapped, relate_L2_RAB_mapped, relate_L3_RAB_mapped)
#write_csv(relatedness_mapped, "relatedness_suppfile.csv")


#### Heterozygosity & Inbreeding from ngsRelate ####

# First isolate Fa and Fb with sample ID's
inbreedL1 <- relatednessL1 %>%
  left_join(L1_id_map, by = c("sample1" = "bam")) %>%
  rename(sample1_id = id_site_depth) %>%
  left_join(L1_id_map, by = c("sample2" = "bam")) %>%
  rename(sample2_id = id_site_depth) %>%
  select(sample1_id, sample2_id, Fa, Fb)
inbreedL2 <- relatednessL2 %>%
  left_join(L2_id_map, by = c("sample1" = "bam")) %>%
  rename(sample1_id = id_site_depth) %>%
  left_join(L2_id_map, by = c("sample2" = "bam")) %>%
  rename(sample2_id = id_site_depth) %>%
  select(sample1_id, sample2_id, Fa, Fb)
inbreedL3 <- relatednessL3 %>%
  left_join(L3_id_map, by = c("sample1" = "bam")) %>%
  rename(sample1_id = id_site_depth) %>%
  left_join(L3_id_map, by = c("sample2" = "bam")) %>%
  rename(sample2_id = id_site_depth) %>%
  select(sample1_id, sample2_id, Fa, Fb)

# function that will calculate mean Fa and Fb per sample from relatedness output
mean_inbreeding <- function(df) {
  df %>%
    # Pivot so each sample is in one column
    pivot_longer(cols = c(sample1_id, sample2_id), 
                 names_to = "sample_role", 
                 values_to = "sample") %>%
    # Compute mean of Fa and Fb for each row first
    mutate(F_mean = (Fa + Fb) / 2) %>%
    # Group by sample
    group_by(sample) %>%
    summarise(inbreeding = mean(F_mean), .groups = "drop")
}

mean_L1 <- mean_inbreeding(inbreedL1) %>% mutate(lineage = "1")
mean_L2 <- mean_inbreeding(inbreedL2) %>% mutate(lineage = "2")
mean_L3 <- mean_inbreeding(inbreedL3) %>% mutate(lineage = "3")

# Merge all three into one dataframe
all_inbreeding <- bind_rows(mean_L1, mean_L2, mean_L3)

# Define colors
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
ggplot(all_inbreeding, aes(x = lineage, y = inbreeding, fill = lineage, color = lineage)) +
  geom_boxplot(alpha = 0.8) + 
  scale_fill_manual(values = cols_lineages) +
  scale_color_manual(values = cols_lineages) +
  theme_bw() +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black")) +
  labs(x = "Lineage", y = "Inbreeding Coefficient", fill = "lineage", color = "lineage")

kruskal.test(inbreeding ~ lineage, all_inbreeding)
dunn.test::dunn.test(all_inbreeding$inbreeding, all_inbreeding$lineage, method = "bonferroni")

median(all_inbreeding$inbreeding[all_inbreeding$lineage == "1"])
median(all_inbreeding$inbreeding[all_inbreeding$lineage == "2"])
median(all_inbreeding$inbreeding[all_inbreeding$lineage == "3"])

###############################################################################
############################### Heterozygosity ################################
###############################################################################
# Had to run this on SCC for memory
# Heterozygosity.R in no-clones directory

i2p_noLD <- read.csv("i2p_noLD.csv", header = TRUE)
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

colnames(SFS) <- i2p_noLD$id_site_lin
head(SFS)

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

# Heterozygosity violin plot
data_summary <- function(x) {
  m <- mean(x)
  ymin <- m-sd(x)
  ymax <- m+sd(x)
  return(c(y=m,ymin=ymin,ymax=ymax))
}

cols_lineages <- c("#00798C", "#D1495B", "#EDAE49")

p <- ggplot(All, aes(x=lineage, y=sfs,fill=lineage)) + 
  geom_violin(alpha = 0.8)+
  scale_fill_manual(values=cols_lineages)+
  theme_bw(base_size = 22)+
  ylab(label = "Expected Het")+xlab(label="")+
  theme(axis.text.x= element_text(color = "black"),  # Setting x-axis labels at the top
        axis.text.y = element_text(color = "black"),
        panel.grid.major = element_blank())
p+stat_summary(fun.y=mean,size=2, 
               geom="point", color="black")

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

###############################################################################
############################ Morphological Shit ###############################
###############################################################################

#### depth density plot ####
conds = read.csv("Site_Lineage_Depth_PAR.csv", header = TRUE)
conds$Depth_m = as.numeric(conds$Depth * 0.3048) # add a column to convert depth from feet to meters

#filter conds to remove samples with no depth data
conds <- conds %>%
  filter(!is.na(Depth_m))
conds$lineage <- as.factor(conds$lineage)
cols_lineages <- c("#00798C", "#D1495B", "#EDAE49")
cols_site <- c("Hospital Point" = "#719FA6", "Cristobal Island" = "#4F759B", 
                         "Punta Donato" = "#5D5179", "STRI point" = "#571F4E")
p1 <- ggplot(data=conds, aes(x=Depth_m, group=lineage, fill=lineage)) +
  geom_density(adjust=1.5, alpha=.8, size = 0.2) +
  theme_bw() +
  scale_fill_manual(values=cols_lineages) +
  scale_colour_manual(values=cols_lineages) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 14), breaks = c(0, 5, 10, 13)) +
  theme(panel.border = element_rect(colour = "black", linewidth = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black", linewidth = 0.5),
        axis.ticks = element_line(colour = "black", linewidth = 0.3),
        axis.text = element_text(size = 6, colour = "black"),
        axis.title = element_text(size = 7, colour = "black"),
        legend.position = "NONE",
        strip.text.x = element_text(margin = margin(t = 1, b = 1))) +
  labs(x="Depth (m)", y="Density", fill="Lineage")
p1 <- p1 + facet_wrap(~Site)
p1

ggsave("depth_density.pdf", width = 6, height = 2)
ggsave("depth_density_plot.pdf", width = 2, height = 3)



# stats for lineage distribution across depth
library(emmeans)
depth <- lmer(Depth_m ~ lineage + (1|Site), data = conds)
summary(depth)
emmeans(depth, pairwise ~ lineage)
emmeans(depth, pairwise ~ lineage, adjust = "tukey")
#reorder lineage so that 2 is the ref
depth <- lmer(Depth_m ~ relevel(lineage, ref = "2") + (1|Site), data = conds)
summary(depth)

# compare lineage distributions for depth vs light models
library(performance)

# Fit both models
model_depth <- lmer(Depth_m ~ lineage + (1|Site), data = conds)
model_light <- lmer(PAR ~ lineage + (1|Site), data = conds)

# Check and compare variance explanation (Marginal and Conditional R2)
model_performance(model_depth)
model_performance(model_light)

# Add in polyp density data
#polyp_data <- read.csv("polyp_density_GROW.csv")
#conds <- read.csv("Site_Lineage_Depth.csv")

# add polyp data to conds by sampleID
#conds <- merge(conds, polyp_data, by = "SampleID", all.y = TRUE)
#remove rows with NAs
#conds <- conds[!is.na(conds$lineage), ]

#get mean polyp density from anna and maia
#head(conds)
#conds$polyp_dens <- rowMeans(conds[, c("Count1", "Count2")])
#conds$lineage <- as.factor(conds$lineage)

# plot polyp_dens across depth and color by lineage
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
p1 <- ggplot(data=conds, aes(x=PAR, y=PolypDens, color=lineage, shape = Site)) +
  geom_point(size = 1, alpha = 0.7) +
  theme_bw() +
  scale_color_manual(values=cols_lineages) +
  #facet_wrap(~Site.x) +
  #scale_x_continuous(expand = c(0, 0), limits = c(0, 12.5), breaks = c(0, 5, 10, 12)) +
  theme(panel.border = element_rect(colour = "black", linewidth = 0.4),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.3),
        axis.text = element_text(size = 6, colour = "black"),
        axis.title.y = element_text(size = 7, colour = "black"),
        axis.title.x = element_text(size = 8, colour = "black"),
        legend.position = "NONE") +
  labs(x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"), y="Polyp Density per 16mm Diameter", color="Lineage")
p1
ggsave("polyp_density_PAR.pdf", width = 3, height = 2)

conds$SampleID <- as.character(conds$SampleID)
conds$lineage <- as.factor(conds$lineage)
conds$Depth <- as.numeric(conds$Depth_m)
conds$polyp_dens <- as.integer(conds$PolypDens)
conds$Site <- as.factor(conds$Site)

aov <- aov(PolypDens ~ PAR + lineage + Site, data = conds)
summary(aov)

results <- glmer(PolypDens ~ PAR * lineage + (1|Site), family = "poisson", data = conds)
summary(results)

conds$lineage <- relevel(factor(conds$lineage), ref = "2")
results <- glmer(PolypDens ~  PAR * lineage + (1|Site), family = "poisson", data = conds)
summary(results)

  
# DON'T USE - Everything below hee is Angela's data that were weird

#Add corallite info and polyp density into one attributes file
corallite = read.csv("corallite-meas.csv")
polypdens = read.csv("polyp-dens.csv")

attributes = merge(corallite, polypdens, by = "coral_id", all = TRUE, no.dups = TRUE)
attributes = merge(attributes, conds, by.x = "coral_id", by.y = "SampleID", all = TRUE, no.dups = TRUE)

#Calculate the surface area (SA) of corallite 1 (SA = pi*minor_axis/2*major_axis/2)
attributes$SA = 3.14*(attributes$minor_axis/2)*(attributes$major_axis/2) #not sure what these units are
attributes = na.omit(attributes) #remove NAs

#remove extra variables from attributes file from photo analysis with imageJ
attributes$lineage = as.factor(attributes$lineage)
attributes$coral_id = as.factor(attributes$coral_id)

attributes_nodups = attributes[-c(2:8)]
attributes_nodups <- attributes_nodups[!duplicated(attributes_nodups), ]


#### Corallite density plot ####
library(ggplot2)
p1 <- ggplot(data=attributes_nodups, aes(x=lineage, y=corallite_density, group=lineage, fill=lineage)) +
  geom_boxplot(alpha = 0.9) +
  theme_bw() +
  scale_fill_manual(values=cols_lineages) +
  scale_colour_manual(values=cols_lineages) +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black"),
        legend.text = element_text(size = 15, colour = "black")) +
  labs(x="Lineage", y="Corallite Density", fill="Lineage")
p1 <- p1# + facet_wrap(~Site)
plot(p1)

#### Surface area density plot ####

p1 <- ggplot(data=attributes_nodups, aes(x=lineage, y=SA, group=lineage, fill=lineage)) +
  geom_boxplot(alpha = 0.9) +
  theme_bw() +
  scale_fill_manual(values=cols_lineages) +
  scale_colour_manual(values=cols_lineages) +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black"),
        legend.text = element_text(size = 15, colour = "black")) +
  labs(x="Lineage", y="Corallite Surface Area", fill="Lineage")
p1 <- p1# + facet_wrap(~Site)
plot(p1)


#### Correlations between morpho data and env data
library(nlme)
library(lme4)

results <- glmer(corallite_density ~ Depth + lineage + (1|coral_id), family = "poisson", data = attributes_nodups)
summary(results)
results <- glmer(corallite_density ~ Depth + relevel(lineage, ref = "2") + (1|coral_id), family = "poisson", data = attributes_nodups)
summary(results)

results <- glmer(SA ~ Depth + lineage + (1|coral_id), family = "poisson", data = attributes_nodups)
summary(results)
results <- glmer(SA ~ Depth + relevel(lineage, ref = "2") + (1|coral_id), family = "poisson", data = attributes_nodups)
summary(results)
