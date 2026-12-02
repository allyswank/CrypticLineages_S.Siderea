# This script analyzes the ITS2 data from Panama 2022
#### Load packages and read in data #####packages
library(tidyverse)
library(ggpubr)
library(dplyr)
library(viridis)
library(stringr)

setwd("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/SymPortal/its2_type_profiles")
its2_all = read.csv("its2_all.csv", skip=3, header=TRUE)
head(its2_all)

i2p=read.table("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids/Site_Lineage_Depth.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) 

i2p = i2p %>%
  select(SampleID, lineage, Site, Depth_m)
i2p$Actual_depth = as.numeric(i2p$Depth_m)
i2p$sample_name = as.character(i2p$SampleID)

#remove samples where site is NA
i2p = i2p %>%
  filter(!is.na(Site)) %>%
  filter(!is.na(lineage)) %>%
  filter(!is.na(Actual_depth))

#### Clean up input data ####
# Look for and remove DIVs with 0 reads 
colSums(its2_all[,-1])

its2_all3 = its2_all %>%
  mutate_if(is.integer,as.numeric)

# Look for individual samples with 0 reads:
rowSums(its2_all3[, 2:length(its2_all3)])

# remove individuals with 0 reads
its2_all4 <- its2_all3[1:(nrow(its2_all3) - 13), ]
rowSums(its2_all4[, 2:length(its2_all4)])

head(its2_all4)
str(its2_all4)

# keep this df for div analysis
its2_divs = its2_all4

# read in sample data
#Bind i2p to raw file based on common sample names, ignoring any samples in raw that are not in i2p
samdf=merge(i2p, its2_divs, by = 'sample_name', all = FALSE)
dim(samdf)
head(samdf)

samdf3 = samdf


str(samdf3)
samdf3$lineage = as.factor(samdf3$lineage)
samdf3$Site = as.factor(samdf3$Site)
rownames(samdf3) <- samdf3$sample_name

samdf_t0 = samdf3
rownames(samdf_t0) = samdf_t0$sample_name


its2_divs_t0 = its2_divs %>%
  dplyr::filter(sample_name %in% samdf3$sample_name) %>%
  column_to_rownames("sample_name") #rownames have to match between counts table & sample data table or else phyloseq will throw a fit

## making a taxa table for phyloseq - T0
taxa.t0 <- data.frame(colnames(its2_divs_t0)) #extract sym data

colnames(taxa.t0) <- c("DIV") #changing the column name
head(taxa.t0)
taxa.t0$majority_its2 <- sub("\\..*$", "", taxa.t0$DIV)
taxa.t0$majority_its2 <- gsub("C3aau", "C3", taxa.t0$majority_its2) # make C3aau and C3an just C3
taxa.t0$majority_its2 <- gsub("C3an", "C3", taxa.t0$majority_its2) # make C3aau and C3an just C3
taxa.t0$majority_its2 <- gsub("C1b", "C1", taxa.t0$majority_its2) # make C3af just C3
taxa.t0$genus = str_sub(taxa.t0$DIV, 1, 1)

str(taxa.t0)
taxa.t0$DIV = as.factor(taxa.t0$DIV)
taxa.t0$majority_its2 = as.factor(taxa.t0$majority_its2)
taxa.t0$genus = as.factor(taxa.t0$genus)

#rownmaes also have to match between the columns of the counts table & the taxa table or ps freaks out
rownames(taxa.t0) <- taxa.t0$DIV
taxa.t0.m <- as.matrix(taxa.t0) #also has to be a matrix

#BiocManager::install("phyloseq", force=TRUE, version = "3.19")
library(phyloseq)

ps.its2.t0 <- phyloseq(sample_data(samdf_t0),
         otu_table(its2_divs_t0,taxa_are_rows=FALSE),
         tax_table(taxa.t0.m))
ps.its2.t0
#phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 38 taxa and 135 samples ]
#sample_data() Sample Data:       [ 135 samples by 44 sample variables ]
#tax_table()   Taxonomy Table:    [ 38 taxa by 3 taxonomic ranks ]


#### Bar plot - raw table pre-processing ####
ps.rel.t0 <- transform_sample_counts(ps.its2.t0, function(OTU) OTU/sum(OTU))
plot_bar(ps.rel.t0, x="sample_name",fill="majority_its2")+
  theme_classic()

#keeps samples with summed counts greater than 0
ps.its2.t0.no0 <- prune_samples(sample_sums(ps.its2.t0)!=0, ps.its2.t0)
ps.its2.t0.no0 # shouldn't lose any bc we already did this

# Remove NA's to create ps object we will plot
ps.cleaner.t0 <- subset_samples(ps.its2.t0.no0,(!is.na(Site)))
ps.cleaner.t0 <- subset_samples(ps.cleaner.t0,(!is.na(lineage)))
dim(sample_data(ps.cleaner.t0)) # didn't lose any
ps.cleanest.rel.t0 <- transform_sample_counts(ps.cleaner.t0, function(OTU) OTU/sum(OTU))
dim(sample_data(ps.cleanest.rel.t0))

# save phyloseq object
saveRDS(ps.cleaner.t0, "ps.cleaner.t0.RDS")
saveRDS(ps.cleanest.rel.t0, "ps.cleanest.t0.rel.RDS")

# write this out as dataframe
seqtab.rel.t0 <- data.frame(ps.cleanest.rel.t0@otu_table)
write.csv(seqtab.rel.t0, file="ITS2.t0.seqtab.rel.csv")

sample.data.t0 = data.frame(sample_data(ps.cleanest.rel.t0))
write.csv(sample.data.t0, file="ITS2.t0.sample.data.rel.csv")

taxa.t0 <- data.frame(ps.cleanest.rel.t0@tax_table)
mtaxa.t0 <- as.matrix(taxa.t0)
write.csv(taxa.t0, file = "symportal_taxa.t0.csv")


#### PS Object Versions ####
ps.cleanest.t0 = readRDS("ps.its2.t0.RDS")
seqtab.t0 <- data.frame(ps.cleaner.t0@otu_table)
samdf.t0 <- data.frame(ps.cleaner.t0@sam_data)

ps.cleanest.t0.rel = readRDS("ps.its2.t0.rel.RDS")
seqtab.rel.t0 <- data.frame(ps.cleanest.t0.rel@otu_table)
samdf.rel.t0 <- data.frame(ps.cleanest.t0.rel@sam_data)

taxa.t0 = read.csv(file = "symportal_taxa.t0.csv", header = TRUE) %>%
  select(-X)
rownames(taxa.t0) <- as.factor(taxa.t0$DIV)
sum(taxa.t0$majority_its2 == "C1") # 13 div
sum(taxa.t0$majority_its2 == "C3") # 8 div
sum(taxa.t0$majority_its2 == "D1") # 5 div
sum(taxa.t0$majority_its2 == "B1") # 1 div
sum(taxa.t0$majority_its2 == "B5") # 4 div
sum(taxa.t0$majority_its2 == "B19") # 2 div
sum(taxa.t0$majority_its2 == "A3") # 4 div
sum(taxa.t0$majority_its2 == "A4z") # 1 div

mtaxa.t0 <- as.matrix(taxa.t0)


#### Bar plot ####
taxa.t0$majority_its2 <- factor(taxa.t0$majority_its2, levels = c("A3", "A4z", "B1", "B19", "B5", "C1", "C3", "D1"))
levels(taxa.t0$majority_its2)
its2_cols_greens = c("A3" = "#99d8c9", "A4z" =  "#2ca25f",
                     "B1" ="#ffeda0", "B19" = "#feb24c", "B5" = "#fd8d3c", 
                     "C1" = "#4eb3d3", "C3" = "#0868ac",  
                     "D1" ="#800026")

# bar plot of all individuals - T0
p.all = plot_bar(ps.rel.t0, fill="majority_its2", x = "sample_name") +
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw()
p.all
ggsave(p.all, filename = "syms_by_sample.pdf", width=11, height=4, units=c("in"), useDingbats=FALSE)

#make a barplot with DIV instead of majority its2
p.all.div = plot_bar(ps.rel.t0, fill="DIV", x = "sample_name") +
  geom_bar(stat = "identity") +
  theme_bw() +
  facet_wrap(~ lineage, scales = "free_x")
p.all.div

p.all.lineage <- plot_bar(ps.rel.t0, fill = "majority_its2", x = "sample_name") +
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  facet_wrap(~ lineage, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(#axis.text.x = element_blank(),
        axis.title.y = element_text(size =10),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "NONE", legend.text = element_text(size = 5))
p.all.lineage
ggsave(p.all.lineage, filename = "syms_by_lin.pdf", width=6, height=1.5, units=c("in"), useDingbats=FALSE)

# Create a new column in the dataset for depth labels with names for uniqueness
ps.rel.t0@sam_data$Depth_m <- round(ps.rel.t0@sam_data$Depth_m, 1) #bring depth to one decimal place
ps.rel.t0@sam_data$depth_label <- paste(ps.rel.t0@sam_data$Depth_m, ps.rel.t0@sam_data$sample_name, sep = "_")

ps.rel.t0@sam_data$depth <- as.numeric(ps.rel.t0@sam_data$Depth_m)
# Reorder the depth_label factor based on the depth values
ps.rel.t0@sam_data$depth_label <- factor(ps.rel.t0@sam_data$depth_label,
                                         levels = ps.rel.t0@sam_data$depth_label[order(ps.rel.t0@sam_data$depth)])
# now do site label
ps.rel.t0@sam_data$site_depth_label <- paste(ps.rel.t0@sam_data$Site, ps.cleaner.t0@sam_data$Depth_m, ps.rel.t0@sam_data$sample_name, sep = "_")
ps.rel.t0@sam_data$site_depth_label <- as.character(ps.rel.t0@sam_data$site_depth_label)
ps.rel.t0@sam_data$site_depth_label <- factor(ps.rel.t0@sam_data$site_depth_label,
                                         levels = ps.rel.t0@sam_data$site_depth_label[order(ps.rel.t0@sam_data$site_depth_label)])
head(ps.rel.t0@sam_data$site_depth_label)

#save sample list from ps.rel.t0
df <- as.data.frame(sample_data(ps.rel.t0))
write_csv(df, file = "samples_its2.csv")

# Load 16S metadata
meta16s <- read.csv("sample_16sdata.csv", header = TRUE)[,-1]

# Identify missing samples
ps_ids <- ps.rel.t0@sam_data$site_depth_label
ids_16s <- meta16s$site_depth_sampleID
missing_ids <- setdiff(ids_16s, ps_ids)

# create a matrix of NA values for the missing samples
na_matrix <- matrix("0", nrow = length(missing_ids), ncol = ncol(ps.rel.t0@otu_table))
colnames(na_matrix) <- colnames(ps.rel.t0@otu_table)
na_matrix <- apply(na_matrix, 2, as.numeric) #make 0s numeric
rownames(na_matrix) <- missing_ids

#add to ps.rel.t0
# convert NA matrix to a data frame and then to a phyloseq object
na_df <- as.data.frame(na_matrix)
#make the abundance data numeric
na_df[] <- lapply(na_df, as.numeric)
#assign each sample lineage from the metadata
samdf <- na_df
samdf$site_depth_label <- rownames(samdf)
samdf <- merge(samdf, meta16s, by.x = "site_depth_label", by.y = "site_depth_sampleID", all.x = TRUE)
samdf <- samdf %>%
  select(-contains(".y")) %>%
  rename_with(~ gsub("\\.x", "", .x)) 
rownames(samdf) = samdf$site_depth_label

na_ps <- phyloseq(sample_data(samdf), otu_table(na_df, taxa_are_rows = FALSE), tax_table(taxa.t0.m))
ps_full <- merge_phyloseq(ps.rel.t0, na_ps)

ps_full@sam_data$depth <- as.numeric(ps_full@sam_data$Depth_m)
ps_full@sam_data$depth_label <- factor(ps_full@sam_data$depth_label,
                                         levels = ps_full@sam_data$depth_label[order(ps_full@sam_data$depth)])
ps_full@sam_data$site_depth_label <- as.character(ps_full@sam_data$site_depth_label)
ps_full@sam_data$site_depth_label <- factor(ps_full@sam_data$site_depth_label,
                                              levels = ps_full@sam_data$site_depth_label[order(ps_full@sam_data$site_depth_label)])
ps_full@sam_data$site_depth_label


#faceted by lineage and depth sorted
p.all.depth <- plot_bar(ps_full, fill = "majority_its2", x = "site_depth_label") +
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  facet_wrap( ~ lineage, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank()) +
  theme(axis.text.x = element_blank(),
  axis.title.y = element_text(size =10),
  axis.ticks.x = element_blank(),
  axis.title.x = element_blank(),
  panel.grid = element_blank(),
  panel.border = element_rect(color = "black"),
  axis.text.y = element_text(color = "black", size = 7),
  axis.ticks = element_line(color = "black")) +
  theme(legend.position = "NONE", legend.text = element_text(size = 5))
p.all.depth

ggsave(p.all.depth, filename = "syms_by_lin_depthsorted.pdf", width=6, height=1, units=c("in"), useDingbats=FALSE)


#faceted by lineage and site
p.all.lineage.site <- plot_bar(ps.rel.t0, fill = "majority_its2", x = "depth_label") +
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  facet_wrap( ~ lineage + Site, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
  #theme(
  #  axis.text.x = element_text(angle = 45, hjust = 1),
  #  strip.background = element_rect(fill = colvec), # Assuming facet levels match lineage
  #  strip.text= element_text(color = "white") # Change text color as needed
  #)
p.all.lineage.site

ggsave(p.all.lineage.site, filename = "syms_by_lin_site_depthsorted.pdf", width=11, height=11, units=c("in"), useDingbats=FALSE)


# Site and lineage:
ps.lin.site <- transform_sample_counts(ps.cleanest.rel.t0, function(x) x / sum(x))
ps.lin.site <- psmelt(ps.lin.site)
ps.lin.site <- ps.lin.site %>%
  group_by(lineage, majority_its2, Site) %>%
  summarise(relative_abundance = sum(Abundance), .groups = 'drop')
p.lin = ggplot(ps.lin.site, aes(x = lineage, y = relative_abundance, fill = majority_its2)) +
  geom_bar(stat = "identity", position = "fill") +  # Use position="fill" for proportions
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("Relative Abundance by Lineage and Majority ITS2") 
p.lin
ggsave(p.lin, filename = "syms_lineage.pdf", width=8, height=4, units=c("in"), useDingbats=FALSE)

p.site = ggplot(ps.lin.site, aes(x = Site, y = relative_abundance, fill = majority_its2)) +
  geom_bar(stat = "identity", position = "fill") +  # Use position="fill" for proportions
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("Relative Abundance by Site and Majority ITS2") 
p.site
ggsave(p.site, filename = "syms_site.pdf", width=8, height=4, units=c("in"), useDingbats=FALSE)

p.lin.site = ggplot(ps.lin.site, aes(x = Site, y = relative_abundance, fill = majority_its2)) +
  geom_bar(stat = "identity", position = "fill") +  # Use position="fill" for proportions
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("Relative Abundance by Lineage and Majority ITS2") +
  facet_wrap(~ lineage, scales = "free_x")
p.lin.site
ggsave(p.lin.site, filename = "syms_lineage_site.pdf", width=8
       
# remove B1
ps.lin.site2 <- ps.lin.site %>%
  filter(majority_its2 != "B1") %>%
  filter(majority_its2 != "B19")
ps.lin.site2 = ggplot(ps.lin.site2, aes(x = lineage, y = relative_abundance, fill = majority_its2)) +
  geom_bar(stat = "identity", position = "fill") +  # Use position="fill" for proportions
  scale_fill_manual(name = "Majority ITS2", values = its2_cols_greens) +
  theme_bw() +
  ylab("Relative Abundance") 
ps.lin.site2
ggsave(ps.lin.site2, filename = "syms_lin_NoB1.pdf", width=4, height=5, units=c("in"), useDingbats=FALSE)


#### Look at all DIVs ####
# Get unique DIV values from taxonomy
div_values <- unique(as.character(tax_table(ps_full)[, "DIV"]))

# Function to generate gradient colors for a group
get_gradient_colors <- function(div_list, color_start, color_end) {
  n <- length(div_list)
  colors <- colorRampPalette(c(color_start, color_end))(n)
  setNames(colors, div_list)
}

# Split DIV values by first letter
div_by_group <- split(div_values, substr(div_values, 1, 1))

# For C group, split further into C1 and C3
c_divs <- div_by_group$C
c1_divs <- c_divs[grepl("^C1", c_divs)]
c3_divs <- c_divs[grepl("^C3", c_divs)]

# Define gradient colors for each group (customize as needed)
color_A <- get_gradient_colors(sort(div_by_group$A), "#87f4b5", "#5cb270")  # Light to Dark Red
color_B <- get_gradient_colors(sort(div_by_group$B), "#f4f269", "#ff930f")  # Light to Dark Green
color_C1 <- get_gradient_colors(sort(c1_divs), "#1dbde6", "#f1515e")
color_C3 <- get_gradient_colors(sort(c3_divs), "#392d69", "#8156AC")
color_D <- get_gradient_colors(sort(div_by_group$D), "#6B0504", "#A3320B")  # Light to Dark Purple

# Combine all colors into one named vector
all_colors <- c(color_A, color_B, color_C1, color_C3, color_D)

# Create plot with new color scheme
p.all.div <- plot_bar(ps_full, fill = "DIV", x = "site_depth_label") +
  geom_bar(stat = "identity") +
  theme_bw() +
  facet_wrap( ~ lineage, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank()) +
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size =10),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "NONE", legend.text = element_text(size = 5)) +
  scale_fill_manual(values = all_colors)

p.all.div

ggsave(p.all.div, filename = "allDIVs_by_lin_depthsorted.pdf", width=6, height=1, units=c("in"), useDingbats=FALSE)

#list all DIVS
div_list <- unique(as.character(tax_table(ps_full)[, "DIV"]))


#### collapsing DIVs down - selective collapse ####
collapse_div <- function(x, n = 3) {
  parts <- strsplit(x, "\\.")
  
  collapsed <- sapply(parts, function(p) {
    # if already short, keep as is
    if (length(p) <= n) {
      return(paste(p, collapse = "."))
    }
    
    # collapse to first n levels
    paste(p[1:n], collapse = ".")
  })
  
  return(collapsed)
}

# NEW FUNCTION: Collapse only A, B, D to first level; keep C full
collapse_selective <- function(x) {
  parts <- strsplit(x, "\\.")
  
  collapsed <- sapply(parts, function(p) {
    first_letter <- substr(p[1], 1, 1)
    
    # If A, B, or D: keep only first level
    if (first_letter %in% c("A", "B", "D")) {
      return(p[1])
    } else {
      # If C: collapse to first 3 levels
      if (length(p) <= 3) {
        return(paste(p, collapse = "."))
      }
      return(paste(p[1:3], collapse = "."))
    }
  })
  
  return(collapsed)
}

tax <- tax_table(ps_full)
tax_df <- as.data.frame(tax)

# USE THE NEW SELECTIVE FUNCTION
tax_df$DIV_collapsed <- collapse_selective(as.character(tax_df$DIV))

tax_table(ps_full) <- tax_table(as.matrix(tax_df))

ps_full@tax_table[, "DIV_collapsed"] <- collapse_selective(
  as.character(tax_table(ps_full)[, "DIV"])
)

div_values <- unique(ps_full@tax_table[, "DIV_collapsed"])

get_gradient_colors <- function(div_list, color_start, color_end) {
  n <- length(div_list)
  colors <- colorRampPalette(c(color_start, color_end))(n)
  setNames(colors, div_list)
}

tax_df <- as.data.frame(tax_table(ps_full))
div_values <- unique(as.character(tax_df$DIV_collapsed))
div_by_group <- split(div_values, substr(div_values, 1, 1))
c_divs <- div_by_group$C
get_c_sublineage <- function(x) {
  sapply(strsplit(x, "\\."), function(p) p[1])
}
c_sub <- get_c_sublineage(c_divs)
c1_divs <- c_divs[c_sub == "C1"]
c3_divs <- c_divs[c_sub == "C3"]

color_A <- get_gradient_colors(sort(div_by_group$A), "#87f4b5", "#5cb270")
color_B <- get_gradient_colors(sort(div_by_group$B), "#f4f269", "#ff930f")
color_C1 <- get_gradient_colors(sort(c1_divs), "#1dbde6", "#f1515e")
color_C3 <- get_gradient_colors(sort(c3_divs), "#392d69", "#8156AC")
color_D <- get_gradient_colors(sort(div_by_group$D), "#6B0504", "#A3320B")

all_colors <- c(color_A, color_B, color_C1, color_C3, color_D)

p.all.div <- plot_bar(ps_full, fill = "DIV_collapsed", x = "site_depth_label") +
  geom_bar(stat = "identity") +
  theme_bw() +
  facet_wrap(~ lineage, scales = "free_x") +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "NONE",
    legend.text = element_text(size = 5)
  ) +
  scale_fill_manual(values = all_colors)

p.all.div

ggsave(p.all.div, filename = "CollapsedDIVs_by_lin_depthsorted.pdf", width=6, height=1, units=c("in"), useDingbats=FALSE)


#### STATS ####
library(phyloseq)
library(dplyr)
library(tidyr)
library(ordinal)
library(rcompanion)
library(car)

otu <- as.data.frame(otu_table(ps.cleanest.t0.rel))
meta <- as.data.frame(sample_data(ps.cleanest.t0.rel))
tax <- as.data.frame(tax_table(ps.cleanest.t0.rel))

#make sure taxa are rows
if(!taxa_are_rows(ps.rel.t0)) {
  otu <- t(otu)
}

# get relative abundance
cleanest.rel <- apply(otu, 2, function(x) x / sum(x))
cleanest.rel <- as.data.frame(cleanest.rel)

# get each sample's dominant DIV
cleanest_rel_t <- t(cleanest.rel)
dominant_DIV <- apply(cleanest_rel_t, 1, function(x){
  names(which.max(x))
})
divs_df <- data.frame(
  SampleID = rownames(cleanest_rel_t),
  dominant_DIV = dominant_DIV
)

# merge with metadata
meta$SampleID <- rownames(meta)
its_data_dom <- left_join(divs_df, meta, by="SampleID")

# convert dominant DIV to an ordered factor - CLMM requires an ordinal response
its_data_dom$dominant_DIV <- factor(its_data_dom$dominant_DIV, ordered = TRUE)

# Fit a cumulative link mixed model (CLMM) with lineage as fixed effect and site as random effect
m_null <- clmm(dominant_DIV ~ 1 + (1|Site), data=its_data_dom)
m_lineage <- clmm(dominant_DIV ~ lineage + (1|Site), data=its_data_dom)
m_depth <- clmm(dominant_DIV ~ Depth_m + (1|Site), data=its_data_dom)
m_site <- clmm(dominant_DIV ~ Site + (1|lineage), data=its_data_dom)
m_lineage_depth <- clmm(dominant_DIV ~ lineage * Depth_m + (1|Site), data=its_data_dom)

anova(m_null, m_depth, m_lineage, m_site, m_lineage_depth)
#m_lineage wins
Anova(m_lineage) # significant effect of lineage on dominant DIV type (p = 0.02493)
Anova(m_depth) # no significant effect of depth on dominant DIV type (p = 0.5959)
Anova(m_site) 
Anova(m_lineage_depth) # no significant interaction between lineage and depth on dominant DIV type


# Check for effect of site within each lineage
# subset data by lineage
lineage1_dom <- its_data_dom %>% filter(lineage == "1")
lineage2_dom <- its_data_dom %>% filter(lineage == "2")
lineage3_dom <- its_data_dom %>% filter(lineage == "3")

# Fit CLMMs for each lineage
m_lineage1 <- clm(dominant_DIV ~ Site, data=lineage1_dom)
Anova(m_lineage1)

m_lineage2 <- clm(dominant_DIV ~ Site, data=lineage2_dom)
Anova(m_lineage2)

m_lineage3 <- clm(dominant_DIV ~ Site, data=lineage3_dom)
Anova(m_lineage3)

#make bray-curtis pcoa
ord <- ordinate(ps.cleanest.t0.rel, "PCoA", "bray")

#make the ordination a data frame for plotting
ord_df <- as.data.frame(ord$vectors)
ord_df$SampleID <- rownames(ord_df)

meta <- data.frame(sample_data(ps.cleanest.t0.rel))
meta$SampleID <- rownames(meta)

plot_df <- merge(ord_df, meta, by = "SampleID")

var_exp <- ord$values$Relative_eig * 100
cols_lineages <- c("#00798C", "#D1495B", "#EDAE49")

pcoa.lin <- ggplot(plot_df, aes(x = Axis.1, y = Axis.2, color = lineage, shape = Site)) +
  geom_point(size = 0.7, alpha = 0.5) +
  stat_ellipse(aes(group = lineage), level = 0.8, linewidth = 0.3) +
  scale_color_manual(values = cols_lineages) +
  theme_bw(base_size = 20) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 7, colour = "black"),
        legend.position = "none",
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        #axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        axis.ticks.length = unit(1, "pt")) +
  xlab(paste0("PCoA1 (", round(var_exp[1],1), "% explained variance)")) +
  ylab(paste0("PCoA2 (", round(var_exp[2],1), "% explained variance)"))
pcoa.lin

ggsave(pcoa.lin, filename = "its2_pcoas.pdf", width=3, height=2.4, units=c("in"), useDingbats=FALSE)


#### Calculate diversity statistics ####

# Separate metadata from DIV abundance data
metadata_cols <- c("SampleID", "dominant_DIV", "sample_name", "lineage", "Site", "Depth_m", "Actual_depth")
metadata <- its_data_dom[, metadata_cols]
div_abundance <- its_data_dom[, !colnames(its_data_dom) %in% metadata_cols]

# Normalize to proportions
div_proportions <- div_abundance / rowSums(div_abundance)

library(vegan)
library(dplyr)

# Calculate diversity metrics
diversity_metrics <- data.frame(
  SampleID = metadata$SampleID,
  Site = metadata$Site,
  Depth_m = metadata$Depth_m,
  lineage = metadata$lineage,
  
  # Shannon Index (higher = more diverse)
  Shannon = diversity(div_proportions, index = "shannon"),
  
  # Simpson Index (higher = more diverse; vegan uses 1-D form)
  Simpson = diversity(div_proportions, index = "simpson"),
  
  # Berger-Parker Index (lower = more balanced)
  Berger_Parker = apply(div_proportions, 1, max),
  
  # DIV Richness (number of DIVs per sample)
  DIV_Richness = rowSums(div_proportions > 0),
  
  # Pielou's Evenness (0 = uneven, 1 = perfectly even)
  Evenness = diversity(div_proportions, index = "shannon") / log(rowSums(div_proportions > 0))
)

head(diversity_metrics)

het <- read.csv("heterozygosity.csv", header = TRUE)
head(het)

#split sampleID into site, depth, and sample name
het <- het %>%
  separate(X, into = c("SampleID", "Site", "lineage"), sep = "_") %>%
  #mutate(lineage = as.numeric(lineage)) %>%
  #mutate(Site = as.character(Site)) %>%
  mutate(SampleID = as.character(SampleID))

# Get mean sfs for each lineage
het_summary <- het %>%
  group_by(lineage) %>%
  summarise(mean_sfs = mean(sfs, na.rm = TRUE))

# only keep sampleID and sfs
het <- het %>%
  select(SampleID, sfs)


#merge with diversity metrics
diversity_het <- left_join(diversity_metrics, het, by = "SampleID")
head(diversity_het)

cor_results <- data.frame(
  Metric = c("Shannon", "Simpson", "Berger_Parker", "DIV_Richness", "Evenness"),
  Correlation = c(
    cor(diversity_het$sfs, diversity_het$Shannon, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$Simpson, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$Berger_Parker, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$DIV_Richness, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$Evenness, use = "complete.obs")
  ),
  P_value = c(
    cor.test(diversity_het$sfs, diversity_het$Shannon)$p.value,
    cor.test(diversity_het$sfs, diversity_het$Simpson)$p.value,
    cor.test(diversity_het$sfs, diversity_het$Berger_Parker)$p.value,
    cor.test(diversity_het$sfs, diversity_het$DIV_Richness)$p.value,
    cor.test(diversity_het$sfs, diversity_het$Evenness)$p.value
  )
)

print(cor_results)


#### Summary of Dominant ITS2 Majority Types and DIVs ####
# change column names to majority its2 sequence
taxa.t0 = read.csv(file = "symportal_taxa.t0.csv", header = TRUE) %>%
  select(-X)

taxa.t0$majority_its2
colnames(seqtab.rel.t0) = c("A3","A3",  "A3",  "A3",  "A4z", "B5",  "B19", "B1",  "B5",  "B5",  "B19", "B5",  "C1",  "C1",  "C1",  "C1",
                            "C1",  "C3",  "C1",  "C3",  "C3",  "C3",  "C1",  "C1",  "C3",  "C3",  "C3",  "C1",  "C3",  "C1",  "C1",  "C1", 
                            "C1",  "D1",  "D1",  "D1",  "D1",  "D1")

# make new data frame and sum columns with the same majority its2 sequence
# Rename columns to avoid duplicates
colnames(seqtab.rel.t0) <- make.unique(colnames(seqtab.rel.t0))

seqtab.rel.t0.new <- seqtab.rel.t0 %>%
  mutate(
    A3_sum = rowSums(select(., starts_with("A3"))),
    A4z_sum = rowSums(select(., starts_with("A4z"))),
    B19_sum = rowSums(select(., starts_with("B19"))),
    B5_sum = rowSums(select(., starts_with("B5"))),
    B1_sum = rowSums(select(., starts_with("B1"))),
    C1_sum = rowSums(select(., starts_with("C1"))),
    C3_sum = rowSums(select(., starts_with("C3"))),
    D1_sum = rowSums(select(., starts_with("D1")))
  ) %>%
  rownames_to_column(var = "sample_name") %>%
  select(sample_name, contains("_sum"))


its2.rel.t0.combined = left_join(seqtab.rel.t0.new, samdf.rel.t0, by = "sample_name")

its2.rel.t0.combined = its2.rel.t0.combined %>%
  mutate_at(c(2:9), as.numeric)

# convert factors
its2.rel.t0.combined$Site = as.factor(its2.rel.t0.combined$Site)
its2.rel.t0.combined$lineage = factor(its2.rel.t0.combined$lineage, levels = c("1", "2", "3"))

# add in dominant and minor distinctions to use in other plots

its2.rel.t0.combined.2 = its2.rel.t0.combined %>%
  mutate(dominant_type = case_when(A4z_sum >= 0.5 ~ "A4z",
                                   A3_sum >= 0.5 ~ "A3",
                              B19_sum >= 0.5 ~ "B19",
                              B5_sum >= 0.5 ~ "B5",
                              B1_sum >= 0.5 ~ "B1",
                              C1_sum >= 0.5 ~ "C1",
                              C3_sum >= 0.5 ~ "C3",
                              D1_sum >= 0.5 ~ "D1")) %>%
  mutate(minor_type = case_when(A4z_sum < 0.5 & A4z_sum > 0.0 ~ "A4z",
                                A3_sum < 0.5 & A3_sum > 0.0 ~ "A3",
                                B19_sum < 0.5 & B19_sum > 0.0 ~ "B19",
                                B5_sum < 0.5 & B5_sum > 0.0 ~ "B5",
                                C1_sum < 0.5 & C1_sum > 0.0 ~ "C1",
                                C3_sum < 0.5 & C3_sum > 0.0 ~ "C3",
                                B1_sum < 0.5 & B1_sum > 0.0 ~ "B1",
                                D1_sum < 0.5 & D1_sum > 0.0 ~ "D1"))

write.csv(its2.rel.t0.combined.2, file = "ITS2.dominanttype.csv", row.names = FALSE)




# summarize proportion of individuals with more than 50% C or D

its2.rel.t0.combined.2 %>%
#its2.rel.ps.combined.2 %>%
  #filter(sitename=="CI") %>%
  group_by(lineage) %>%
  dplyr::summarize(n = n(), # total sample size
            n_gt50D = sum(D1_sum>=0.5), # number of individuals with proportion of D1 > 0.5
            p_gt50D = n_gt50D/n,  # proportion of individuals with D1 > 0.5
            n_gt50C3 = sum(C3_sum>=0.5),
            p_gt50C3 = n_gt50C3/n,
            n_gt50C1 = sum(C1_sum>=0.5),
            p_gt50C1 = n_gt50C1/n,
            n_gt50B5 = sum(B5_sum>=0.5),
            p_gt50B5 = n_gt50B5/n)
            

# Kruskal-Wallis (non-parametric alternative to one-way anova) to see if there is a difference
# in mean proportion D based on lineage
library(dunn.test)

shapiro.test(its2.rel.t0.combined.2$D1_sum) # not normal
kruskal.test(D1_sum ~ lineage, data = its2.rel.t0.combined.2)
dunn.test(its2.rel.t0.combined.2$D1_sum, its2.rel.t0.combined.2$lineage, method = "bh")
#data:  D1_sum by lineage
#Kruskal-Wallis chi-squared = 25.114, df = 2, p-value = 3.521e-06

shapiro.test(its2.rel.t0.combined.2$C3_sum) # not normal
kruskal.test(C3_sum ~ lineage, data = its2.rel.t0.combined.2)
dunn.test(its2.rel.t0.combined.2$C3_sum, its2.rel.t0.combined.2$lineage, method = "bh")
#data:  C3_sum by lineage
#Kruskal-Wallis chi-squared = 10.3859, df = 2, p-value = 0.01

shapiro.test(its2.rel.t0.combined.2$C1_sum) # not normal
kruskal.test(C1_sum ~ lineage, data = its2.rel.t0.combined.2)
dunn.test(its2.rel.t0.combined.2$C1_sum, its2.rel.t0.combined.2$lineage, method = "bh")
#data:  C1_sum by lineage
#Kruskal-Wallis chi-squared = 0.7863, df = 2, p-value = 0.67




# Make a plot of the proportion of durusdinium by lineage
library(Rmisc)

cols_lineage <- c("L1" = "#3f007d", "L2" = "#807dba", "L3" = "#bcbddc")

its2.rel.combined_plot = its2.rel.t0.combined.2 %>%
  select(sample_name, lineage, Site, D1_sum)

d1_means = summarySE(its2.rel.combined_plot, measurevar = "D1_sum", groupvars = c("lineage"))

its2_dom_plot <- ggplot(its2.rel.combined_plot, aes(x = lineage, y = D1_sum))+
  theme_bw()+
  geom_jitter(aes(color = lineage, fill = lineage),
              #width = 0.25,
              alpha=0.2, pch = 21,
              color = "black") +
  geom_errorbar(data = d1_means, aes(x = lineage, ymax = D1_sum+se, ymin = D1_sum-se, color = lineage), width = .2, position = position_dodge(width=0.4)) +
  geom_point(data = d1_means, mapping = aes(x=lineage, y=D1_sum, color = lineage, fill = lineage), size = 3.5, pch = 21, color = "black", position = position_dodge(width=0.4))+
  scale_fill_manual(name = "Lineage",
                    breaks = c("L1","L2"),
                    values = cols_lineage)+
  scale_color_manual(name = "Lineage",
                     breaks = c("L1","L2"),
                     values = cols_lineage)+
  xlab("Lineage")+
  ylab("Proportion Durusdinium (+/- SE)")+
  theme(panel.border = element_rect(colour = "black", fill = NA, size = 1))
its2_dom_plot


## Now make a new data frame of dominant DIVs not 'majority its2 sequences'
ps.cleanest.rel = readRDS("ps.its2.t0.rel.RDS")
seqtab.rel <- data.frame(ps.cleanest.rel@otu_table)
samdf.rel <- data.frame(ps.cleanest.rel@sam_data)
tax.rel <- data.frame(ps.cleanest.rel@tax_table)

# make new data frame and sum columns with the same majority its2 sequence
seqtab.rel.new = seqtab.rel %>%
  rownames_to_column(var = "sample_name")

div.rel.combined = left_join(seqtab.rel.new, samdf.rel, by = "sample_name")

div.rel.combined = div.rel.combined %>%
  mutate_at(c(2:80), as.numeric)

# convert factors
div.rel.combined$Site = as.factor(div.rel.combined$Site)
div.rel.combined$lineage = as.factor(div.rel.combined$lineage)
div.rel.combined$Actual_depth = as.numeric(div.rel.combined$Actual_depth)

colnames(div.rel.combined)

