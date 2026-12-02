# Doing a more thorough analysis of Endozoicomonas OTUs in the 16S dataset
# Running DESeeq2 on core microbiome
library(tidyverse)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(rstatix)
library(tidyr)
library(reshape2)
library(phyloseq)
library(microbiome)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(vegan)

setwd("~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S")

# load and format 16s dataframe for endos analysis
path_16s <- "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S/ps.trim.RData"
load(path_16s)

otu_16s <- as.data.frame(otu_table(ps.trim))
tax_16s <- as.data.frame(tax_table(ps.trim))
if(!taxa_are_rows(ps.trim)) otu_16s <- t(otu_16s)
otu_16s <- as.data.frame(otu_16s)

# extract metadata from ps.trim
metadata <- as.data.frame(sample_data(ps.trim))

#### make a PCA with core OTUs and its2 DIVs ####
path_core <- "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S/pseq.core.RData"
load(path_core)

otu_16s <- as.data.frame(otu_table(pseq.core))
tax_16s <- as.data.frame(tax_table(pseq.core))
if(!taxa_are_rows(pseq.core)) otu_16s <- t(otu_16s)
otu_16s <- as.data.frame(otu_16s)

# extract metadata from pseq.core
metadata <- as.data.frame(sample_data(pseq.core))

# make into matrix
bac <- t(otu_16s)
bac <- as.data.frame(bac)
bac$sample <- rownames(bac)

#ITS2 data
#load samdf3 from ITS2.R
head(samdf3)

# Metadata
its2_meta <- samdf3 %>%
  select(sample_name, SampleID, lineage, Site, Depth_m, Actual_depth)

# ITS2 abundance matrix
its2 <- samdf3 %>%
  select(-(sample_name:Actual_depth))

# Convert counts to relative abundances
its2_rel <- its2
its2_rel[-1] <- sweep(its2_rel[-1], 1, rowSums(its2_rel[-1]), "/")

its2_rel$SampleID <- samdf3$SampleID # Add sample IDs back for merging

# Hellinger transform both datasets
# 16S
bac_id <- bac$sample # save sample IDs
bac_mat <- bac %>% # keep only abundance columns
  select(-sample)
# Hellinger transform
bac_hel <- decostand(bac_mat, method = "hellinger")
bac_hel <- data.frame(SampleID = bac_id, bac_hel) # add IDs back

# ITS2
its2_id <- its2_rel$SampleID
its2_mat <- its2_rel %>%
  select(-SampleID)

its2_hel <- decostand(its2_mat, method = "hellinger")
its2_hel <- data.frame(SampleID = its2_id,its2_hel)

#merge its2 and 16s
combined <- inner_join(bac_hel, its2_hel, by = "SampleID")

#PCA
# remove sample ID for PCA
combined_mat <- combined %>%
  select(-SampleID)

# PCA
clean_data <- combined_mat[, apply(combined_mat, 2, var, na.rm = TRUE) > 0]
pca <- prcomp(clean_data, scale. = TRUE)

pca_scores <- data.frame(pca$x) # Extract scores

pca_scores$SampleID <- as.character(combined$SampleID) # Add metadata

metadata <- data.frame(sample_data(pseq.core))
class(metadata)

pca_scores <- pca_scores %>%
  left_join(metadata %>% select(SampleID, lineage, Site, Depth_m), by = "SampleID")

pca_var <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

pc1_var <- round(pca_var[1], 1)
pc2_var <- round(pca_var[2], 1)

#Plot PCA colored by lineage
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")


pca.plot <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2,
      color = factor(lineage),
      shape = Site)
) +
  geom_point(size = 0.7, alpha = 0.5) +
  stat_ellipse(
    aes(group = lineage),
    level = 0.8,
    linewidth = 0.3
  ) +
  scale_color_manual(values = cols_lineages) +
  theme_bw(base_size = 20) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 7, colour = "black"),
    axis.title = element_text(size = 7, colour = "black"),
    legend.position = "none",
    panel.border = element_rect(colour = "black", linewidth = 0.8),
    #axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25),
    axis.ticks.length = unit(1, "pt")
  ) +
  xlab(paste0("PC1 (", pc1_var, "% explained variance)")) +
  ylab(paste0("PC2 (", pc2_var, "% explained variance)"))

pca.plot

ggsave(
  pca.plot,
  filename = "PCoA_ITS2Endos.pdf",
  width = 3,
  height = 2.4,
  units = "in",
  dpi = 300,
  useDingbats = FALSE)

#Stats
adonis2(
  clean_data ~ lineage + Site + Depth_m,
  data = pca_scores,
  method = "euclidean",
  permutations = 9999,
  by = "margin")


#### Endos ####
# filter Endozoicomonas OTUs
endo_otus <- rownames(tax_16s)[grep("Endozoicomonas", tax_16s$Genus, ignore.case = TRUE)]
print(paste("Found", length(endo_otus), "Endozoicomonas OTUs"))

# subset OTU table to just Endozoicomonas
otu_endo <- otu_16s[endo_otus, ]
otu_endo <- as.data.frame(otu_endo)

# get corresponding taxonomy
tax_endo <- tax_16s[endo_otus, ]

#make dataframe
endo_summary <- data.frame(
  sample = colnames(otu_endo),
  total_endo_reads = colSums(otu_endo),
  site = metadata[colnames(otu_endo), "Site"],
  lineage = metadata[colnames(otu_endo), "lineage"]
)

# look at number of Endozoicomonas reads by lineage
ggplot(endo_summary, aes(x = Site, y = total_endo_reads, fill = lineage)) +
  geom_boxplot() +
  theme_minimal()

# Filter for Endozoicomonas OTUs
endo_otus <- rownames(tax_16s)[grep("Endozoicomonas", tax_16s$Genus, ignore.case = TRUE)]
otu_endo <- otu_16s[endo_otus, ]

# Melt to long format
otu_endo_long <- reshape2::melt(as.matrix(otu_endo))
colnames(otu_endo_long) <- c("OTU", "sample", "abundance")

# Extract metadata directly
metadata <- as.data.frame(sample_data(ps.trim))

# Merge - match by rownames
otu_endo_long <- merge(otu_endo_long, metadata, by.x = "sample", by.y = "row.names")
otu_endo_long$sample <- as.character(otu_endo_long$sample)

# Calculate relative abundance per sample
otu_endo_rel <- otu_endo_long %>%
  group_by(sample) %>%
  mutate(relative_abundance = abundance / sum(abundance)) %>%
  ungroup()

# Barplot with relative abundance
ggplot(otu_endo_rel, aes(x = sample, y = relative_abundance, fill = OTU)) +
  geom_bar(stat = "identity") +
  facet_wrap(~lineage, scales = "free_x") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Relative Abundance", x = "Sample")

# Create and factor site_depth all in one pipe
otu_endo_rel <- otu_endo_rel %>%
  mutate(sample_site_depth = paste(sample, Site, Depth_m, sep = "_")) %>%
  arrange(Site, Depth_m) %>%
  mutate(sample_site_depth = factor(sample_site_depth, levels = unique(sample_site_depth)))

# Barplot with relative abundance, sorted by site and depth
ggplot(otu_endo_rel, aes(x = sample_site_depth, y = relative_abundance, fill = OTU)) +
  geom_bar(stat = "identity") +
  facet_wrap(~lineage, scales = "free_x") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Relative Abundance", x = "Site_Depth")

# Bubble plot of endos
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
otu_endo_long$lineage = as.factor(otu_endo_long$lineage)
otu_endo_long <- arrange(otu_endo_long, lineage)
otu_endo_long <- arrange(otu_endo_long, Depth_m)
otu_endo_long <- arrange(otu_endo_long, Site)

otu_endo_long$lineage_site_depth_label <- paste(otu_endo_long$lineage, otu_endo_long$Site, otu_endo_long$Depth_m, otu_endo_long$SampleID, sep = "_")

otu_endo_filt = filter(otu_endo_long, OTU %in% c("sq51", "sq9", "sq5", ))

BUB_core <- ggplot(otu_endo_long, aes(x = lineage_site_depth_label, y = OTU, size = abundance, color = lineage)) +
  geom_point(alpha = 0.75, shape = 16) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_manual(values = cols_lineages) +
  scale_size_continuous(range = c(0.1,9), name = "Counts") +
  labs(y = "Endozoicomonas OTU", x = "Sample") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 8, color = "black"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "NONE")
BUB_core

pdf("endos_BUB.pdf", width = 3.8, height = 1.5)
print(BUB_core)
dev.off()

#### Make bubble plot with relative abundance of Endos from total community ####
ps.trim.rel = transform_sample_counts(ps.trim, function(x) x / sum(x))

otu_16s <- as.data.frame(otu_table(ps.trim.rel))
tax_16s <- as.data.frame(tax_table(ps.trim.rel))
if(!taxa_are_rows(ps.trim.rel)) otu_16s <- t(otu_16s)
otu_16s <- as.data.frame(otu_16s)

# extract metadata from ps.trim.rel
metadata <- as.data.frame(sample_data(ps.trim.rel))

endo_otus <- rownames(tax_16s)[grep("Endozoicomonas", tax_16s$Genus, ignore.case = TRUE)]
otu_endo <- otu_16s[endo_otus, ]

# Melt to long format
otu_endo_long <- reshape2::melt(as.matrix(otu_endo))
colnames(otu_endo_long) <- c("OTU", "sample", "abundance")

otu_endo_long <- merge(otu_endo_long, metadata, by.x = "sample", by.y = "row.names") # add lineage
otu_endo_long$lineage = as.factor(otu_endo_long$lineage)
otu_endo_long <- arrange(otu_endo_long, lineage)
otu_endo_long <- arrange(otu_endo_long, Depth_m)
otu_endo_long <- arrange(otu_endo_long, Site)

otu_endo_long$lineage_site_depth_label <- paste(otu_endo_long$lineage, otu_endo_long$Site, otu_endo_long$Depth_m, otu_endo_long$SampleID, sep = "_")

otu_endo_filt = filter(otu_endo_long, OTU %in% c("sq51", "sq9", "sq5"))

cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
BUB_core <- ggplot(otu_endo_long, aes(x = lineage_site_depth_label, y = OTU, size = abundance, color = lineage)) +
  geom_point(alpha = 0.75, shape = 16) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_manual(values = cols_lineages) +
  scale_size_continuous(range = c(0.1,9), name = "Relative Abundance") +
  labs(y = "Endozoicomonas OTU", x = "Sample") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 7, color = "black"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "NONE") +
  facet_wrap(~lineage, scales = "free_x")
BUB_core
ggsave("BUB_Endos.pdf", plot = BUB_core, width = 6, height = 1.3, units = "in", dpi = 300)


# Stats
# Remove samples with no reads first
endo_mat <- t(otu_endo)
endo_mat <- endo_mat[rowSums(endo_mat) > 0, ]

# Hellinger transform
endo_hel <- decostand(endo_mat, method = "hellinger")
endo_hel <- endo_hel[complete.cases(endo_hel), ] # remove the NA row

# Bray-Curtis distance matrix
endo_dist <- vegdist(endo_hel, method = "bray")
metadata_endo <- metadata[rownames(metadata) %in% rownames(endo_hel), ]# Keep only metadata for samples retained in endo_hel
metadata_endo <- metadata_endo[
  match(rownames(endo_hel), rownames(metadata_endo)),]# Reorder metadata to match the order in endo_hel

# Check that everything lines up
all(rownames(metadata_endo) == rownames(endo_hel))

# PERMDISP
disp <- betadisper(endo_dist, metadata_endo$lineage)
anova(disp)
permutest(disp)

#PERMANOVA
metadata_endo <- data.frame(metadata_endo)
adonis2(endo_dist ~ lineage + Site + Depth_m,
        data = metadata_endo,
        permutations = 9999,
        by = "margin")


#### load core dataframe ####
path_16s <- "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S/pseq.core.RData"
load(path_16s)
path_16s <- "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S/pseq.rel.RData"
load(path_16s)

seq <- data.frame(otu_table(pseq.rel))
core.tax <-data.frame(otu_table(pseq.core))


# Core ASVs identified from relative abundance data
pseq.core <- core(pseq.rel,
                  detection = 0.01,
                  prevalence = 0.10)

# Get names of core ASVs
core_asvs <- taxa_names(pseq.core)

# Subset ORIGINAL count data to those ASVs
pseq.core.counts <- prune_taxa(core_asvs, ps.trim)
pseq.core.counts

head(otu_table(pseq.core.counts))
sample_sums(pseq.core.counts)


core_asvs <- rownames(core.tax)

count_table <- as.data.frame(otu_table(ps.trim))

core_count_table <- count_table[core_asvs, ]

range(core_count_table)
all(core_count_table == round(core_count_table))

#### Run DESeq2 ####
dds <- phyloseq_to_deseq2(pseq.core.counts, ~ lineage)

which(colSums(counts(dds)) == 0)
#66 
#34 

dds <- dds[, colSums(counts(dds)) > 0]
pseq.core.counts <- prune_samples(
     sample_sums(pseq.core.counts) > 0,
     pseq.core.counts)
dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds, fitType = "parametric")

dds <- DESeq(dds)
res <- results(dds)
summary(res)

head(res[order(res$padj), ])

dds$lineage <-relevel(dds$lineage, ref = "1")
dds<-DESeq(dds)

res<-results(dds, alpha = 0.05)
summary(res)
#out of 32 with nonzero total read count
#adjusted p-value < 0.05
#LFC > 0 (up)       : 7, 22%
#LFC < 0 (down)     : 8, 25%

# subset our results to only include signficantly differentially expressed genes between the two treatment groups
res_sigs<-subset(res, padj < 0.05)
summary(res_sigs)

# plotMA() creates a scatterplot of log2fold changes in expression level (i.e., how strongly up- or down-regulated a particular gene is) vs. the mean of normalized counts (i.e., how highly expressed a gene is on average)
DESeq2::plotMA(res, main = "Log2-Fold Change vs. Base Mean", ylim=c(-5,5))
DESeq2::plotMA(res_sigs, main = "Log2-Fold Change vs. Base Mean", ylim=c(-5,5))

vsd<-varianceStabilizingTransformation(dds)

# Calculate the distance between samples
sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$lineage)

# Generate a pretty color palette
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

# heatmap
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists, 
         clustering_distance_cols=sampleDists,
         col=colors)

plotPCA(vsd, intgroup=c("lineage"), ntop = 500)

