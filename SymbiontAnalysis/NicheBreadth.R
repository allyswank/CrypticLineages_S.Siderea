#Niche breadth analysis of S. siderea cryptic lineages follow methods in Burgess et al. 2024
library(tidyverse)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(rstatix)
library(tidyr)
library(phyloseq)


setwd("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids")

# Read in conds
conds <- read.csv("Site_Lineage_Depth_PAR.csv")
head(conds)
# remove samples where depth is NA
conds <- conds %>%
  filter(!is.na(Depth_m))

cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")

# get range of PAR values
range(conds$PAR, na.rm = TRUE)

# create depth bins
depth_data <- conds %>%
  select(SampleID, Site, lineage, PAR) %>%
  distinct() %>%
  mutate(depth_habitat = cut(PAR,
                        breaks = c(0, 600, 1000, Inf),
                        labels = c("Deep", "Mid", "Shallow"),
                        include.lowest = TRUE))

# Check the distribution
head(depth_data)
table(depth_data$lineage, depth_data$depth_habitat)

#### functions to calculate niche breadth ####
# B = 1 / (sum(pj^2))
# BA = (B - 1) / (R - 1)  [standardized to 0-1 scale]

calculate_levins_breadth <- function(proportions) {
  proportions <- proportions[!is.na(proportions) & proportions > 0] # Remove NAs and zero proportions
  if (length(proportions) == 0) {
    return(NA)}
  if (length(proportions) == 1) {
    return(0)}
  B <- 1 / sum(proportions^2) # Breadth
  R <- length(proportions)  # Number of resource states
  BA <- (B - 1) / (R - 1)
  BA <- max(0, min(1, BA)) # Ensure output is between 0 and 1
  return(BA)
}

#### Calculate depth niche breadth ####
# Global Niche Breadth 
calculate_habitat_niche_breadth <- function(depth_data) {
  habitat_breadth <- depth_data %>%
    group_by(lineage) %>%
    mutate(
      total_samples = n()
    ) %>%
    group_by(lineage, depth_habitat) %>%
    summarise(
      n_habitat = n(),
      total_samples = total_samples[1], # Fixed here
      .groups = 'drop'
    ) %>%
    mutate(
      habitat_prop = n_habitat / total_samples
    ) %>%
    group_by(lineage) %>%
    summarise(
      habitat_niche_breadth = calculate_levins_breadth(habitat_prop),
      n_habitats_occupied = sum(n_habitat > 0),
      total_samples = total_samples[1], # Fixed here
      .groups = 'drop'
    )
  
  return(habitat_breadth)
}

# Per-Site Niche Breadth 
calculate_habitat_niche_breadth_by_site <- function(depth_data) {
  habitat_breadth <- depth_data %>%
    group_by(lineage, Site) %>%
    mutate(
      total_samples = n()
    ) %>%
    group_by(lineage, Site, depth_habitat) %>%
    summarise(
      n_habitat = n(),
      total_samples = total_samples[1],
      .groups = 'drop'
    ) %>%
    mutate(
      habitat_prop = n_habitat / total_samples
    ) %>%
    group_by(lineage, Site) %>%
    summarise(
      habitat_niche_breadth = calculate_levins_breadth(habitat_prop),
      n_habitats_occupied = sum(n_habitat > 0),
      total_samples = total_samples[1],
      .groups = 'drop'
    )
  
  return(habitat_breadth)
}

# Run both
habitat_nb <- calculate_habitat_niche_breadth(depth_data)
habitat_nb_site <- calculate_habitat_niche_breadth_by_site(depth_data)

print(habitat_nb)
print(habitat_nb_site)

#### ITS2 niche breadth ####
path_its2 <- "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/SymPortal/its2_type_profiles/ps.its2.t0.rel.RDS"
ps.its2 <- readRDS(path_its2)
otu_its2 <- as.data.frame(otu_table(ps.its2))
if(!taxa_are_rows(ps.its2)) otu_its2 <- t(otu_its2)
otu_its2 <- as.data.frame(otu_its2)

# remove ITS2 types that have zero reads across all samples
otu_its2_filtered <- otu_its2[rowSums(otu_its2) > 0, ]

# Now calculate relative abundance
its2_rel <- apply(otu_its2_filtered, 2, function(x) {
  total <- sum(x)
  if(total == 0) return(rep(0, nrow(otu_its2_filtered)))  # Handle zero samples
  return(x / total)
}) %>% as.data.frame()
#Remove rows with NA values or NA names
its2_rel <- its2_rel[complete.cases(its2_rel), ]
its2_rel <- its2_rel[!is.na(rownames(its2_rel)), ]

# Get ITS2 metadata
its2_metadata <- data.frame(sample_data(ps.its2), check.names = FALSE) %>%
  rownames_to_column("phyloseq_id") %>%
  select(phyloseq_id, SampleID, lineage)
its2_metadata$lineage <- as.factor(its2_metadata$lineage)
depth_data$lineage <- as.factor(depth_data$lineage)

calculate_its2_niche_breadth <- function(its2_rel, its2_metadata, depth_data) {
  # Transpose to get samples as rows for easier handling
  its2_df <- its2_rel %>%
    rownames_to_column("its2_type") %>%
    pivot_longer(-its2_type, names_to = "phyloseq_id", values_to = "abundance")
  
  # Merge with metadata to get SampleID and lineage
  its2_merged <- its2_df %>%
    left_join(its2_metadata, by = "phyloseq_id")
  
  # Merge with depth data to get depth info
  its2_with_depth <- its2_merged %>%
    left_join(depth_data %>% select(SampleID, lineage, PAR), 
              by = c("SampleID", "lineage"))
  
  # For each sample, calculate the niche breadth across ITS2 types
  its2_breadth <- its2_with_depth %>%
    group_by(SampleID, lineage, PAR) %>%
    summarise(
      its2_niche_breadth = calculate_levins_breadth(abundance),
      n_its2_types = sum(abundance > 0),
      .groups = 'drop'
    )
  
  return(its2_breadth)
}

its2_nb <- calculate_its2_niche_breadth(its2_rel, its2_metadata, depth_data)
print(head(its2_nb))

# Niche breadth of L2 doesnt represent the overall diversity of sym types, so adding a shannon diversity analysis
lineage_symbiont_diversity <- its2_nb %>%
  group_by(lineage) %>%
  summarise(
    n_samples = n(),
    n_unique_its2_types = n_distinct(its2_niche_breadth > 0),  # Samples with >0 types
    .groups = 'drop'
  )

# Track which ITS2 types each lineage hosts
its2_df <- its2_rel %>%
  rownames_to_column("its2_type") %>%
  pivot_longer(-its2_type, names_to = "phyloseq_id", values_to = "abundance")

# Merge with metadata to get SampleID and lineage
its2_merged <- its2_df %>%
  left_join(its2_metadata, by = "phyloseq_id")

# Merge with depth data to get depth info
its2_with_depth <- its2_merged %>%
  left_join(depth_data %>% select(SampleID, lineage, PAR), 
            by = c("SampleID", "lineage"))

its2_types_by_lineage <- its2_with_depth %>%
  filter(abundance > 0) %>%
  distinct(lineage, its2_type) %>%
  group_by(lineage) %>%
  summarise(
    n_its2_types_total = n(),
    .groups = 'drop'
  )


# plot it
p_its2_richness <- its2_types_by_lineage %>%
  mutate(lineage = factor(paste0("Lineage ", lineage), 
                          levels = c("Lineage 1", "Lineage 2", "Lineage 3"))) %>%
  ggplot(aes(x = lineage, y = n_its2_types_total, fill = lineage)) +
  geom_col(alpha = 0.7, width = 0.5) +
  geom_text(aes(label = n_its2_types_total), vjust = -0.5, size = 4) +
  labs(
    title = "ITS2 Type Richness by Lineage",
    x = "Cryptic Lineage",
    y = "Number of Unique ITS2 Types"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
print(p_its2_richness)

#### 16S niche breadth ####
path_16s <- "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S/ps.trim.RData"
load(path_16s)

otu_16s <- as.data.frame(otu_table(ps.trim))
tax_16s <- as.data.frame(tax_table(ps.trim))
if(!taxa_are_rows(ps.trim)) otu_16s <- t(otu_16s)
otu_16s <- as.data.frame(otu_16s)

# Convert to relative abundance
otu_rel <- apply(otu_16s, 2, function(x) x / sum(x)) %>% as.data.frame()

# Get 16S metadata
bacteria_metadata <- data.frame(sample_data(ps.trim), check.names = FALSE) %>%
  rownames_to_column("phyloseq_id") %>%
  select(phyloseq_id, SampleID, lineage)

# Create bacteria_with_depth dataframe
bacteria_df <- otu_rel %>%
  rownames_to_column("OTU_ID") %>%
  pivot_longer(-OTU_ID, names_to = "phyloseq_id", values_to = "abundance")

bacteria_merged <- bacteria_df %>%
  left_join(bacteria_metadata, by = "phyloseq_id")

bacteria_with_depth <- bacteria_merged %>%
  left_join(depth_data %>% select(SampleID, lineage, PAR), 
            by = c("SampleID", "lineage"))

# Calculate niche breadth with all OTUs
bacteria_nb <- bacteria_with_depth %>%
  group_by(SampleID, lineage, PAR) %>%
  summarise(
    bacteria_niche_breadth = calculate_levins_breadth(abundance),
    n_otus = sum(abundance > 0),
    .groups = 'drop'
  )

print(head(bacteria_nb))

# Calculate 16S richness by lineage
bacteria_df <- otu_rel %>%
  rownames_to_column("OTU_ID") %>%
  pivot_longer(-OTU_ID, names_to = "phyloseq_id", values_to = "abundance")

bacteria_merged <- bacteria_df %>%
  left_join(bacteria_metadata, by = "phyloseq_id")

bacteria_with_depth <- bacteria_merged %>%
  left_join(depth_data %>% select(SampleID, lineage, PAR), 
            by = c("SampleID", "lineage"))

s16_richness_by_lineage <- bacteria_with_depth %>%
  filter(abundance > 0) %>%
  distinct(lineage, OTU_ID) %>%
  group_by(lineage) %>%
  summarise(
    n_s16_otus = n(),
    .groups = 'drop'
  )

# Get total count of unique 16S OTUs in dataset
otu_richness <- otu_rel %>%
  rownames_to_column("OTU_ID") %>%
  pivot_longer(-OTU_ID, names_to = "phyloseq_id", values_to = "abundance") %>%
  filter(abundance > 0) %>%
  distinct(OTU_ID) %>%
  nrow()

print(s16_richness_by_lineage)
print(paste("Total unique OTUs in dataset:", otu_richness))

#### Combine niche breadth data and plot ####
all_niche_breadth <- its2_nb %>%
  full_join(bacteria_nb, by = c("SampleID", "lineage", "PAR")) %>%
  arrange(lineage, PAR)
head(all_niche_breadth)

# Check for missing values - these are just samples that didn't have data for that analysis
colSums(is.na(all_niche_breadth))


# Shannon diversity of ITS2 types at lineage level
its2_shannon <- all_niche_breadth %>%
  left_join(its2_types_by_lineage, by = "lineage") %>%
  group_by(lineage) %>%
  summarise(
    n_samples = n(),
    n_its2_types = first(n_its2_types_total),
    mean_within_sample_diversity = mean(its2_niche_breadth, na.rm = TRUE),
    .groups = 'drop'
  )

print(its2_shannon)

# Create a summary by lineage
niche_summary <- all_niche_breadth %>%
  group_by(lineage) %>%
  summarise(
    n_samples = n(),
    its2_nb_mean = mean(its2_niche_breadth, na.rm = TRUE),
    its2_nb_sd = sd(its2_niche_breadth, na.rm = TRUE),
    its2_nb_range = paste(
      round(min(its2_niche_breadth, na.rm = TRUE), 3), "-",
      round(max(its2_niche_breadth, na.rm = TRUE), 3)
    ),
    bacteria_nb_mean = mean(bacteria_niche_breadth, na.rm = TRUE),
    bacteria_nb_sd = sd(bacteria_niche_breadth, na.rm = TRUE),
    bacteria_nb_range = paste(
      round(min(bacteria_niche_breadth, na.rm = TRUE), 3), "-",
      round(max(bacteria_niche_breadth, na.rm = TRUE), 3)
    ),
    .groups = 'drop'
  )

print(niche_summary)

#### Plots ####
# ITS2 Niche Breadth 
p_its2 <- all_niche_breadth %>% 
  mutate(lineage = as.character(lineage)) %>% 
  ggplot(aes(x = reorder(lineage, its2_niche_breadth, median), y = its2_niche_breadth, fill = lineage)) + 
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) + 
  geom_jitter(aes(color = lineage), width = 0.15, alpha = 0.4, size = 2.5, shape = 19, stroke = 0) + 
  scale_fill_manual(values = cols_lineages) + 
  scale_color_manual(values = cols_lineages) + 
  ylim(0, 1) + 
  theme_minimal() + 
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 7, color = "black"),
    axis.text.y = element_text(size = 7, color = "black"),
    panel.grid.major.y = element_line(color = "grey95"),
    axis.title = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )

# 16S Niche Breadth
p_bacteria <- all_niche_breadth %>%
  mutate(lineage = factor(lineage, levels = c("1", "2", "3"))) %>%
  ggplot(aes(x = lineage, 
             y = bacteria_niche_breadth,
             fill = lineage)) +
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) + 
  geom_jitter(aes(color = lineage), width = 0.15, alpha = 0.4, size = 2.5, shape = 19, stroke = 0) + 
  scale_fill_manual(values = cols_lineages) + 
  scale_color_manual(values = cols_lineages) + 
  ylim(0, 1) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 7, color = "black"),
    axis.text.y = element_blank(),
    panel.grid.major.y = element_line(color = "grey95"),
    axis.title = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )

# Depth Niche Breadth by Site
p_habitat <- habitat_nb_site %>%
  mutate(lineage = factor(lineage, levels = c("1", "2", "3"))) %>%
  ggplot(aes(x = lineage, 
             y = habitat_niche_breadth,
             fill = lineage)) +
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) + 
  geom_jitter(aes(color = lineage), width = 0.15, alpha = 0.4, size = 2.5, shape = 19, stroke = 0) + 
  scale_fill_manual(values = cols_lineages) + 
  scale_color_manual(values = cols_lineages) + 
  ylim(0, 1) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 7, color = "black"),
    axis.text.y = element_blank(),
    panel.grid.major.y = element_line(color = "grey95"),
    axis.title = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )

# Combine all three boxplots
combined_boxplots <- plot_grid(p_its2, p_bacteria, p_habitat, ncol = 3, align = "h")
print(combined_boxplots)

pdf("niche_breadth_boxplots.pdf", width = 5.8, height = 2)
print(combined_boxplots)
dev.off()


# ITS2 vs Depth
p_its2_depth <- all_niche_breadth %>%
  mutate(lineage = as.character(lineage)) %>%
  ggplot(aes(x = PAR, y = its2_niche_breadth, color = lineage, fill = lineage)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, color = "black") +
  scale_color_manual(values = cols_lineages) +
  scale_fill_manual(values = cols_lineages) +
  facet_wrap(~lineage) +
  labs(
    title = "ITS2 Niche Breadth vs PAR",
    x = "PAR (µmol photons m⁻² s⁻¹)",
    y = "ITS2 Niche Breadth"
  ) +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.major = element_line(color = "grey95"))
print(p_its2_depth)

# 16S vs Depth
p_bacteria_depth <- all_niche_breadth %>%
  mutate(lineage = as.character(lineage)) %>%
  ggplot(aes(x = PAR, y = bacteria_niche_breadth, color = lineage, fill = lineage)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, color = "black") +
  scale_color_manual(values = cols_lineages) +
  scale_fill_manual(values = cols_lineages) +
  facet_wrap(~lineage) +
  labs(
    title = "16S Bacterial Niche Breadth vs Depth",
    x = "PAR (µmol photons m⁻² s⁻¹)",
    y = "16S Niche Breadth"
  ) +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.major = element_line(color = "grey95"))
print(p_bacteria_depth)


#ggsave("its2_vs_depth.png", p_its2_depth, width = 10, height = 4, dpi = 300)
#ggsave("bacteria_vs_depth.png", p_bacteria_depth, width = 10, height = 4, dpi = 300)


#### correlations by lineage ####
correlations_by_lineage <- all_niche_breadth %>%
  group_by(lineage) %>%
  nest() %>%
  mutate(
    correlation = map(data, ~{
      if(nrow(.x) > 2) {
        cor.test(.x$its2_niche_breadth, .x$bacteria_niche_breadth, 
                 method = "spearman")
      } else {
        NULL
      }
    }),
    rho = map_dbl(correlation, ~{if(!is.null(.x)) .x$estimate else NA}),
    p_value = map_dbl(correlation, ~{if(!is.null(.x)) .x$p.value else NA})
  ) %>%
  select(lineage, rho, p_value)

print(correlations_by_lineage)

# Scatter plot: ITS2 vs 16S niche breadth
# ITS2 vs 16S correlation
p_correlation <- all_niche_breadth %>%
  mutate(lineage = as.character(lineage)) %>%
  ggplot(aes(x = its2_niche_breadth, y = bacteria_niche_breadth, 
             color = lineage, fill = lineage)) +
  geom_point(size = 4, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, color = "black") +
  scale_color_manual(values = cols_lineages) +
  scale_fill_manual(values = cols_lineages) +
  stat_cor(method = "spearman", label.x.npc = 0.05, label.y.npc = 0.95) +
  labs(
    title = "(d) Correlation: ITS2 vs 16S Niche Breadth",
    x = "ITS2 Symbiont Niche Breadth",
    y = "16S Bacterial Niche Breadth"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    panel.grid.major = element_line(color = "grey95")
  )
print(p_correlation)

#### Stats to compare lineages ####

all_niche_breadth <- all_niche_breadth %>%
  mutate(lineage = as.factor(lineage))

# ANOVA: ITS2 niche breadth across lineages
anova_its2 <- aov(its2_niche_breadth ~ as.factor(lineage), data = all_niche_breadth)
summary(anova_its2)

# ANOVA: 16S niche breadth across lineages
anova_bacteria <- aov(bacteria_niche_breadth ~ as.factor(lineage), data = all_niche_breadth)
summary(anova_bacteria)

# Kruskal-Wallis test (non-parametric)
kw_its2 <- kruskal.test(its2_niche_breadth ~ as.factor(lineage), data = all_niche_breadth)
kw_bacteria <- kruskal.test(bacteria_niche_breadth ~ as.factor(lineage), data = all_niche_breadth)

print(kw_its2)
print(kw_bacteria)

dunn_bacteria <- dunn_test(bacteria_niche_breadth ~ lineage, data = all_niche_breadth, p.adjust.method = "bonferroni")
print(dunn_bacteria)

# Pairwise comparisons
pairwise_its2 <- all_niche_breadth %>%
  pairwise_wilcox_test(its2_niche_breadth ~ lineage)

pairwise_bacteria <- all_niche_breadth %>%
  pairwise_wilcox_test(bacteria_niche_breadth ~ lineage)

print(pairwise_its2)
print(pairwise_bacteria)

habitat_breadth_df <- habitat_nb_site %>%
  mutate(lineage = as.factor(lineage))

# ANOVA: Habitat niche breadth across lineages
anova_habitat <- aov(habitat_niche_breadth ~ lineage, data = habitat_breadth_df)
summary(anova_habitat)

# Kruskal-Wallis test (non-parametric)
kw_habitat <- kruskal.test(habitat_niche_breadth ~ lineage, data = habitat_breadth_df)
print(kw_habitat)

# Pairwise Wilcoxon tests
pairwise_habitat <- habitat_breadth_df %>%
  pairwise_wilcox_test(habitat_niche_breadth ~ lineage)
print(pairwise_habitat)

# Dunn test (post-hoc for Kruskal-Wallis)
dunn_habitat <- dunn_test(habitat_niche_breadth ~ lineage, data = habitat_breadth_df, p.adjust.method = "bonferroni")
print(dunn_habitat)


#### summarize data ####
# Export comprehensive summary
summary_export <- all_niche_breadth %>%
  group_by(lineage) %>%
  summarise(
    N_Samples = n(),
    ITS2_NB_Mean = round(mean(its2_niche_breadth, na.rm = TRUE), 4),
    ITS2_NB_SD = round(sd(its2_niche_breadth, na.rm = TRUE), 4),
    ITS2_NB_Min = round(min(its2_niche_breadth, na.rm = TRUE), 4),
    ITS2_NB_Max = round(max(its2_niche_breadth, na.rm = TRUE), 4),
    Bacteria_NB_Mean = round(mean(bacteria_niche_breadth, na.rm = TRUE), 4),
    Bacteria_NB_SD = round(sd(bacteria_niche_breadth, na.rm = TRUE), 4),
    Bacteria_NB_Min = round(min(bacteria_niche_breadth, na.rm = TRUE), 4),
    Bacteria_NB_Max = round(max(bacteria_niche_breadth, na.rm = TRUE), 4),
    Mean_PAR = round(mean(PAR, na.rm = TRUE), 2),
    PAR_Range = paste0(round(min(PAR, na.rm = TRUE), 2), "-", 
                         round(max(PAR, na.rm = TRUE), 2)),
    .groups = 'drop'
  )

#write.csv(summary_export, "niche_breadth_summary.csv", row.names = FALSE)
print(summary_export)

# Combine ITS2 and 16S richness into summary table
richness_summary <- its2_types_by_lineage %>%
  dplyr::rename(n_its2_types = n_its2_types_total) %>%
  dplyr::left_join(s16_richness_by_lineage, by = "lineage") %>%
  dplyr::select(lineage, n_its2_types, n_s16_otus)

print(richness_summary)
richness_summary$lineage <- as.factor(richness_summary$lineage)
  
# add depth NB summary
habitat_nb_summary <- habitat_nb_site %>%
  group_by(lineage) %>%
  summarise(
    Habitat_NB_Mean = round(mean(habitat_niche_breadth, na.rm = TRUE), 4),
    Habitat_NB_SD = round(sd(habitat_niche_breadth, na.rm = TRUE), 4),
    Habitat_NB_Min = round(min(habitat_niche_breadth, na.rm = TRUE), 4),
    Habitat_NB_Max = round(max(habitat_niche_breadth, na.rm = TRUE), 4),
    Mean_Habitats_Occupied = round(mean(n_habitats_occupied, na.rm = TRUE), 2),
    .groups = 'drop'
  )
habitat_nb_summary$lineage <- as.factor(habitat_nb_summary$lineage)

# Merge richness summary with niche breadth summary and habitat summary
final_summary <- summary_export %>%
  mutate(lineage = as.character(lineage)) %>%
  select(-Mean_PAR, -PAR_Range) %>% 
  left_join(richness_summary %>% mutate(lineage = as.character(lineage)), by = "lineage") %>%
  left_join(habitat_nb_summary %>% mutate(lineage = as.character(lineage)), by = "lineage")

print(final_summary)

# Export full data
#write.csv(all_niche_breadth, "niche_breadth_full_data.csv", row.names = FALSE)
#write.csv(habitat_nb_site, "habitat_niche_breadth_by_site.csv", row.names = FALSE)
write.csv(final_summary, "niche_breadth_final_summary.csv", row.names = FALSE)

#### species richness barplots ####
# ITS2 Species Richness
p_its2_richness <- final_summary %>%
  mutate(lineage = factor(lineage, levels = c("1", "2", "3"))) %>%
  ggplot(aes(x = lineage, y = n_its2_types, fill = lineage)) +
  geom_col(alpha = 0.8, width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = n_its2_types), vjust = -0.5, size = 3, fontface = "bold") +
  scale_fill_manual(values = cols_lineages) +
  ylim(0, 25) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 7, color = "black"),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey95")
  )

# 16S Species Richness
p_16s_richness <- final_summary %>%
  mutate(lineage = factor(lineage, levels = c("1", "2", "3"))) %>%
  ggplot(aes(x = lineage, y = n_s16_otus, fill = lineage)) +
  geom_col(alpha = 0.8, width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = n_s16_otus), vjust = -0.5, size = 3, fontface = "bold") +
  scale_fill_manual(values = cols_lineages) +
  ylim(0, 400) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 7, color = "black"),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey95")
  )

# density plot of PAR by lineage
p_par_density <- depth_data %>%
  ggplot(aes(x = PAR, fill = lineage)) +
  geom_density(alpha = 0.7, linewidth = 0.2) +
  scale_fill_manual(values = cols_lineages) +
  xlim(0, 1600) +
  theme_minimal() +
  theme(legend.position = "none", plot.title = element_text(face = "bold"),
        axis.text = element_text(size = 7, color = "black"),
        axis.title = element_blank(),
        panel.grid.major.y = element_line(color = "grey95"))
print(p_par_density)


# Combine the two plots
richness_plots <- plot_grid(p_its2_richness, p_16s_richness, p_par_density, ncol = 3, align = "h")
print(richness_plots)

pdf("niche_breadth_richness_plots.pdf", width = 5.8, height = 2)
print(richness_plots)
dev.off()

# Panel A: ITS2 Niche Breadth
p_its2_nb <- final_summary %>%
  ggplot(aes(x = factor(lineage, levels = c("1", "2", "3")), 
             y = ITS2_NB_Mean, fill = lineage)) +
  geom_col(alpha = 0.8, width = 0.6) +
  geom_errorbar(aes(ymin = ITS2_NB_Mean - ITS2_NB_SD, 
                    ymax = ITS2_NB_Mean + ITS2_NB_SD), 
                width = 0.3, size = 0.8) +
  geom_text(aes(label = round(ITS2_NB_Mean, 4)), vjust = -0.8, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols_lineages) +
  labs(title = "A) ITS2 Niche Breadth", x = "Lineage", y = "Mean Niche Breadth") +
  theme_minimal() + 
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Panel B: ITS2 Richness
p_its2_rich <- final_summary %>%
  ggplot(aes(x = factor(lineage, levels = c("1", "2", "3")), 
             y = n_its2_types, fill = lineage)) +
  geom_col(alpha = 0.8, width = 0.6) +
  geom_text(aes(label = n_its2_types), vjust = -0.5, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols_lineages) +
  labs(title = "B) ITS2 Species Richness", x = "Lineage", y = "Number of ITS2 Types") +
  theme_minimal() + 
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Panel C: Bacterial Niche Breadth
p_bacteria_nb <- final_summary %>%
  ggplot(aes(x = factor(lineage, levels = c("1", "2", "3")), 
             y = Bacteria_NB_Mean, fill = lineage)) +
  geom_col(alpha = 0.8, width = 0.6) +
  geom_errorbar(aes(ymin = Bacteria_NB_Mean - Bacteria_NB_SD, 
                    ymax = Bacteria_NB_Mean + Bacteria_NB_SD), 
                width = 0.3, size = 0.8) +
  geom_text(aes(label = round(Bacteria_NB_Mean, 4)), vjust = -0.8, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols_lineages) +
  labs(title = "C) Bacterial Niche Breadth", x = "Lineage", y = "Mean Niche Breadth") +
  theme_minimal() + 
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Panel D: Habitat Niche Breadth
p_habitat_nb <- final_summary %>%
  ggplot(aes(x = factor(lineage, levels = c("1", "2", "3")), 
             y = Habitat_NB_Mean, fill = lineage)) +
  geom_col(alpha = 0.8, width = 0.6) +
  geom_errorbar(aes(ymin = Habitat_NB_Mean - Habitat_NB_SD, 
                    ymax = Habitat_NB_Mean + Habitat_NB_SD), 
                width = 0.3, size = 0.8) +
  geom_text(aes(label = round(Habitat_NB_Mean, 4)), vjust = -0.8, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols_lineages) +
  labs(title = "D) Habitat Niche Breadth", x = "Lineage", y = "Mean Niche Breadth") +
  theme_minimal() + 
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Combine all panels
fig_combined <- gridExtra::grid.arrange(p_its2_nb, p_its2_rich, p_bacteria_nb, p_habitat_nb, 
                                        ncol = 2, nrow = 2)

#### Niche Overlaps! ####
calculate_horn_morisita <- function(pij, pik) {
  numerator <- 2 * sum(pij * pik)
  denominator <- sum(pij^2) + sum(pik^2)
  if (denominator == 0) return(NA)
  ch <- numerator / denominator
  return(ch)
}

create_proportion_vector <- function(sample_id, data_df, all_items) {
  sample_data <- data_df %>%
    filter(phyloseq_id == sample_id)
  prop_vec <- rep(0, length(all_items))
  names(prop_vec) <- all_items
  for (i in 1:nrow(sample_data)) {
    item <- as.character(sample_data[[3]][i])  # item column (its2_type, genus, habitat)
    prop_vec[item] <- sample_data[[4]][i]  # proportion column
  }
  return(prop_vec)
}

#### ITS2 overlaps ####
its2_by_individual <- its2_with_depth %>%
  filter(abundance > 0) %>%
  group_by(phyloseq_id, lineage, its2_type) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(phyloseq_id, lineage) %>%
  mutate(
    total = sum(count),
    proportion = count / total,
    .groups = 'drop'
  ) %>%
  select(phyloseq_id, lineage, its2_type, proportion)

its2_overlap_pairwise <- data.frame()

# Get all individuals by lineage
l1_samples <- unique((its2_by_individual %>% filter(lineage == 1))$phyloseq_id)
l2_samples <- unique((its2_by_individual %>% filter(lineage == 2))$phyloseq_id)
l3_samples <- unique((its2_by_individual %>% filter(lineage == 3))$phyloseq_id)

all_its2_items <- unique(its2_by_individual$its2_type)

# L1 vs L2
for (s1 in l1_samples) {
  for (s2 in l2_samples) {
    p1 <- create_proportion_vector(s1, its2_by_individual, all_its2_items)
    p2 <- create_proportion_vector(s2, its2_by_individual, all_its2_items)
    
    ch_1_2 <- calculate_horn_morisita(p1, p2)
    ch_2_1 <- calculate_horn_morisita(p2, p1)
    
    its2_overlap_pairwise <- rbind(its2_overlap_pairwise,
                                   data.frame(
                                     Lineage_j = 1,
                                     Lineage_k = 2,
                                     CH_j = ch_1_2,
                                     CH_k = ch_2_1,
                                     Comparison = "L2",
                                     Niche_Type = "ITS2"
                                   ))
  }
}

# L1 vs L3
for (s1 in l1_samples) {
  for (s3 in l3_samples) {
    p1 <- create_proportion_vector(s1, its2_by_individual, all_its2_items)
    p3 <- create_proportion_vector(s3, its2_by_individual, all_its2_items)
    
    ch_1_3 <- calculate_horn_morisita(p1, p3)
    ch_3_1 <- calculate_horn_morisita(p3, p1)
    
    its2_overlap_pairwise <- rbind(its2_overlap_pairwise,
                                   data.frame(
                                     Lineage_j = 1,
                                     Lineage_k = 3,
                                     CH_j = ch_1_3,
                                     CH_k = ch_3_1,
                                     Comparison = "L3",
                                     Niche_Type = "ITS2"
                                   ))
  }
}

# L2 vs L3
for (s2 in l2_samples) {
  for (s3 in l3_samples) {
    p2 <- create_proportion_vector(s2, its2_by_individual, all_its2_items)
    p3 <- create_proportion_vector(s3, its2_by_individual, all_its2_items)
    
    ch_2_3 <- calculate_horn_morisita(p2, p3)
    ch_3_2 <- calculate_horn_morisita(p3, p2)
    
    its2_overlap_pairwise <- rbind(its2_overlap_pairwise,
                                   data.frame(
                                     Lineage_j = 2,
                                     Lineage_k = 3,
                                     CH_j = ch_2_3,
                                     CH_k = ch_3_2,
                                     Comparison = "L3",
                                     Niche_Type = "ITS2"
                                   ))
  }
}

# L3 vs L1
for (s3 in l3_samples) {
  for (s1 in l1_samples) {
    p3 <- create_proportion_vector(s3, its2_by_individual, all_its2_items)
    p1 <- create_proportion_vector(s1, its2_by_individual, all_its2_items)
    
    ch_3_1 <- calculate_horn_morisita(p3, p1)
    ch_1_3 <- calculate_horn_morisita(p1, p3)
    
    its2_overlap_pairwise <- rbind(its2_overlap_pairwise,
                                   data.frame(
                                     Lineage_j = 3,
                                     Lineage_k = 1,
                                     CH_j = ch_3_1,
                                     CH_k = ch_1_3,
                                     Comparison = "L1",
                                     Niche_Type = "ITS2"
                                   ))
  }
}

# L3 vs L2
for (s3 in l3_samples) {
  for (s2 in l2_samples) {
    p3 <- create_proportion_vector(s3, its2_by_individual, all_its2_items)
    p2 <- create_proportion_vector(s2, its2_by_individual, all_its2_items)
    
    ch_3_2 <- calculate_horn_morisita(p3, p2)
    ch_2_3 <- calculate_horn_morisita(p2, p3)
    
    its2_overlap_pairwise <- rbind(its2_overlap_pairwise,
                                   data.frame(
                                     Lineage_j = 3,
                                     Lineage_k = 2,
                                     CH_j = ch_3_2,
                                     CH_k = ch_2_3,
                                     Comparison = "L2",
                                     Niche_Type = "ITS2"
                                   ))
  }
}

#### Depth overlap ####
create_proportion_vector_depth <- function(lineage_num, site_data, all_items) {
  lineage_data <- site_data %>%
    filter(lineage == lineage_num)
  
  prop_vec <- rep(0, length(all_items))
  names(prop_vec) <- all_items
  
  for (i in 1:nrow(lineage_data)) {
    habitat <- as.character(lineage_data$depth_habitat[i])
    prop_vec[habitat] <- lineage_data$proportion[i]
  }
  
  return(prop_vec)
}

depth_proportions_by_site <- depth_data %>%
  group_by(Site, lineage, depth_habitat) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(Site, lineage) %>%
  mutate(
    total = sum(count),
    proportion = count / total,
    .groups = 'drop'
  ) %>%
  select(Site, lineage, depth_habitat, proportion)

habitat_overlap_by_site <- data.frame()

all_sites <- unique(depth_proportions_by_site$Site)
all_habitats <- unique(depth_proportions_by_site$depth_habitat)

for (site in all_sites) {
  site_data <- depth_proportions_by_site %>% filter(Site == site)
  
  if (n_distinct(site_data$lineage) < 2) next  # Skip if only 1 lineage
  
  lineages_at_site <- unique(site_data$lineage)
  
  # All pairwise comparisons at this site
  for (i in 1:(length(lineages_at_site)-1)) {
    for (k in (i+1):length(lineages_at_site)) {
      lineage_j <- lineages_at_site[i]
      lineage_k <- lineages_at_site[k]
      
      pij <- create_proportion_vector_depth(lineage_j, site_data, all_habitats)
      pik <- create_proportion_vector_depth(lineage_k, site_data, all_habitats)
      
      ch_jk <- calculate_horn_morisita(pij, pik)
      ch_kj <- calculate_horn_morisita(pik, pij)
      
      habitat_overlap_by_site <- rbind(habitat_overlap_by_site,
                                       data.frame(
                                         Site = site,
                                         Lineage_j = lineage_j,
                                         Lineage_k = lineage_k,
                                         CH_j = ch_jk,
                                         CH_k = ch_kj,
                                         Comparison = paste0("L", lineage_k),
                                         Niche_Type = "PAR"
                                       ))
    }
  }
}

print(head(habitat_overlap_by_site))



#### 16S overlap ####
bacteria_by_individual_otus <- bacteria_with_depth %>%
  filter(abundance > 0) %>%
  group_by(phyloseq_id, lineage, OTU_ID) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(phyloseq_id, lineage) %>%
  mutate(
    total = sum(count),
    proportion = count / total,
    .groups = 'drop'
  ) %>%
  select(phyloseq_id, lineage, OTU_ID, proportion)

l1_samples_b_otu <- unique((bacteria_by_individual_otus %>% filter(lineage == 1))$phyloseq_id)
l2_samples_b_otu <- unique((bacteria_by_individual_otus %>% filter(lineage == 2))$phyloseq_id)
l3_samples_b_otu <- unique((bacteria_by_individual_otus %>% filter(lineage == 3))$phyloseq_id)

all_otus <- unique(bacteria_by_individual_otus$OTU_ID)

print(paste("Total unique OTUs across all samples:", length(all_otus)))
bacteria_overlap_otus <- data.frame()

# L1 vs L2
for (s1 in l1_samples_b_otu) {
  for (s2 in l2_samples_b_otu) {
    p1 <- create_proportion_vector(s1, bacteria_by_individual_otus, all_otus)
    p2 <- create_proportion_vector(s2, bacteria_by_individual_otus, all_otus)
    
    ch_1_2 <- calculate_horn_morisita(p1, p2)
    ch_2_1 <- calculate_horn_morisita(p2, p1)
    
    bacteria_overlap_otus <- rbind(bacteria_overlap_otus,
                                   data.frame(
                                     Lineage_j = 1,
                                     Lineage_k = 2,
                                     CH_j = ch_1_2,
                                     CH_k = ch_2_1,
                                     Comparison = "L2",
                                     Niche_Type = "16S"
                                   ))
  }
}

# L1 vs L3
for (s1 in l1_samples_b_otu) {
  for (s3 in l3_samples_b_otu) {
    p1 <- create_proportion_vector(s1, bacteria_by_individual_otus, all_otus)
    p3 <- create_proportion_vector(s3, bacteria_by_individual_otus, all_otus)
    
    ch_1_3 <- calculate_horn_morisita(p1, p3)
    ch_3_1 <- calculate_horn_morisita(p3, p1)
    
    bacteria_overlap_otus <- rbind(bacteria_overlap_otus,
                                   data.frame(
                                     Lineage_j = 1,
                                     Lineage_k = 3,
                                     CH_j = ch_1_3,
                                     CH_k = ch_3_1,
                                     Comparison = "L3",
                                     Niche_Type = "16S"
                                   ))
  }
}

# L2 vs L3
for (s2 in l2_samples_b_otu) {
  for (s3 in l3_samples_b_otu) {
    p2 <- create_proportion_vector(s2, bacteria_by_individual_otus, all_otus)
    p3 <- create_proportion_vector(s3, bacteria_by_individual_otus, all_otus)
    
    ch_2_3 <- calculate_horn_morisita(p2, p3)
    ch_3_2 <- calculate_horn_morisita(p3, p2)
    
    bacteria_overlap_otus <- rbind(bacteria_overlap_otus,
                                   data.frame(
                                     Lineage_j = 2,
                                     Lineage_k = 3,
                                     CH_j = ch_2_3,
                                     CH_k = ch_3_2,
                                     Comparison = "L3",
                                     Niche_Type = "16S"
                                   ))
  }
}

# L3 vs L1 and L3 vs L2
for (s3 in l3_samples_b_otu) {
  for (s1 in l1_samples_b_otu) {
    p3 <- create_proportion_vector(s3, bacteria_by_individual_otus, all_otus)
    p1 <- create_proportion_vector(s1, bacteria_by_individual_otus, all_otus)
    
    ch_3_1 <- calculate_horn_morisita(p3, p1)
    ch_1_3 <- calculate_horn_morisita(p1, p3)
    
    bacteria_overlap_otus <- rbind(bacteria_overlap_otus,
                                   data.frame(
                                     Lineage_j = 3,
                                     Lineage_k = 1,
                                     CH_j = ch_3_1,
                                     CH_k = ch_1_3,
                                     Comparison = "L1",
                                     Niche_Type = "16S"
                                   ))
  }
}

for (s3 in l3_samples_b_otu) {
  for (s2 in l2_samples_b_otu) {
    p3 <- create_proportion_vector(s3, bacteria_by_individual_otus, all_otus)
    p2 <- create_proportion_vector(s2, bacteria_by_individual_otus, all_otus)
    
    ch_3_2 <- calculate_horn_morisita(p3, p2)
    ch_2_3 <- calculate_horn_morisita(p2, p3)
    
    bacteria_overlap_otus <- rbind(bacteria_overlap_otus,
                                   data.frame(
                                     Lineage_j = 3,
                                     Lineage_k = 2,
                                     CH_j = ch_3_2,
                                     CH_k = ch_2_3,
                                     Comparison = "L2",
                                     Niche_Type = "16S"
                                   ))
  }
}

bacteria_overlap_pairwise <- bacteria_overlap_otus

print(paste("Total 16S OTU comparisons:", nrow(bacteria_overlap_otus)))
print(paste("Total OTUs included:", length(all_otus)))


#### Endos Overlaps ####
# Keep only Endozoicomonas taxa
tax_endo <- tax_16s[tax_16s$Genus == "Endozoicomonas", ]
tax_endo <- tax_endo  %>% drop_na()
nrow(tax_endo)

# Subset the OTU table to only those OTUs
otu_endo <- otu_16s[rownames(tax_endo), ]

# Relative abundance of ALL bacteria, and then filter Endos
otu_rel <- apply(otu_16s, 2, function(x) x / sum(x)) %>%
  as.data.frame()
otu_endo_rel <- otu_rel[rownames(tax_endo), ]

# Convert to relative abundance (per sample)
otu_endo_rel <- apply(otu_endo, 2, function(x) x / sum(x)) %>%
  as.data.frame()

# Metadata with lineage for each sample
meta <- data.frame(sample_data(ps.trim)) %>%
  rownames_to_column("phyloseq_id") %>%
  select(phyloseq_id, lineage)

# Convert Endo OTU table to long format
endo_by_individual_otus <- otu_endo_rel %>%
  rownames_to_column("OTU_ID") %>%
  pivot_longer(
    -OTU_ID,
    names_to = "phyloseq_id",
    values_to = "proportion"
  ) %>%
  filter(proportion > 0) %>%
  left_join(meta, by = "phyloseq_id") %>%
  select(phyloseq_id, lineage, OTU_ID, proportion)

# Create lineage df's
l1_samples_endo <- unique(endo_by_individual_otus$phyloseq_id[endo_by_individual_otus$lineage == 1])
l2_samples_endo <- unique(endo_by_individual_otus$phyloseq_id[endo_by_individual_otus$lineage == 2])
l3_samples_endo <- unique(endo_by_individual_otus$phyloseq_id[endo_by_individual_otus$lineage == 3])

all_endo_otus <- unique(endo_by_individual_otus$OTU_ID)

#create empty df
endo_overlap_otus <- data.frame(
  Lineage_j = numeric(),
  Lineage_k = numeric(),
  CH_j = numeric(),
  CH_k = numeric(),
  Comparison = character(),
  Niche_Type = character(),
  stringsAsFactors = FALSE
)


# L1 vs L2
for (s1 in l1_samples_endo) {
  for (s2 in l2_samples_endo) {
    p1 <- create_proportion_vector(s1, endo_by_individual_otus, all_endo_otus)
    p2 <- create_proportion_vector(s2, endo_by_individual_otus, all_endo_otus)
    
    ch_1_2 <- calculate_horn_morisita(p1, p2)
    ch_2_1 <- calculate_horn_morisita(p2, p1)
    
    endo_overlap_otus <- rbind(endo_overlap_otus,
                                   data.frame(
                                     Lineage_j = 1,
                                     Lineage_k = 2,
                                     CH_j = ch_1_2,
                                     CH_k = ch_2_1,
                                     Comparison = "L2",
                                     Niche_Type = "Endozoicomonas"
                                   ))
  }
}

# L1 vs L3
for (s1 in l1_samples_endo) {
  for (s3 in l3_samples_endo) {
    p1 <- create_proportion_vector(s1, endo_by_individual_otus, all_endo_otus)
    p3 <- create_proportion_vector(s3, endo_by_individual_otus, all_endo_otus)
    
    ch_1_3 <- calculate_horn_morisita(p1, p3)
    ch_3_1 <- calculate_horn_morisita(p3, p1)
    
    endo_overlap_otus <- rbind(endo_overlap_otus,
                                   data.frame(
                                     Lineage_j = 1,
                                     Lineage_k = 3,
                                     CH_j = ch_1_3,
                                     CH_k = ch_3_1,
                                     Comparison = "L3",
                                     Niche_Type = "Endozoicomonas"
                                   ))
  }
}

# L2 vs L3
for (s2 in l2_samples_endo) {
  for (s3 in l3_samples_endo) {
    p2 <- create_proportion_vector(s2, endo_by_individual_otus, all_endo_otus)
    p3 <- create_proportion_vector(s3, endo_by_individual_otus, all_endo_otus)
    
    ch_2_3 <- calculate_horn_morisita(p2, p3)
    ch_3_2 <- calculate_horn_morisita(p3, p2)
    
    endo_overlap_otus <- rbind(endo_overlap_otus,
                                   data.frame(
                                     Lineage_j = 2,
                                     Lineage_k = 3,
                                     CH_j = ch_2_3,
                                     CH_k = ch_3_2,
                                     Comparison = "L3",
                                     Niche_Type = "Endozoicomonas"
                                   ))
  }
}

# L3 vs L1 and L3 vs L2
for (s3 in l3_samples_endo) {
  for (s1 in l1_samples_endo) {
    p3 <- create_proportion_vector(s3, endo_by_individual_otus, all_endo_otus)
    p1 <- create_proportion_vector(s1, endo_by_individual_otus, all_endo_otus)
    
    ch_3_1 <- calculate_horn_morisita(p3, p1)
    ch_1_3 <- calculate_horn_morisita(p1, p3)
    
    endo_overlap_otus <- rbind(endo_overlap_otus,
                                   data.frame(
                                     Lineage_j = 3,
                                     Lineage_k = 1,
                                     CH_j = ch_3_1,
                                     CH_k = ch_1_3,
                                     Comparison = "L1",
                                     Niche_Type = "Endozoicomonas"
                                   ))
  }
}

for (s3 in l3_samples_endo) {
  for (s2 in l2_samples_endo) {
    p3 <- create_proportion_vector(s3, endo_by_individual_otus, all_endo_otus)
    p2 <- create_proportion_vector(s2, endo_by_individual_otus, all_endo_otus)
    
    ch_3_2 <- calculate_horn_morisita(p3, p2)
    ch_2_3 <- calculate_horn_morisita(p2, p3)
    
    endo_overlap_otus <- rbind(endo_overlap_otus,
                                   data.frame(
                                     Lineage_j = 3,
                                     Lineage_k = 2,
                                     CH_j = ch_3_2,
                                     CH_k = ch_2_3,
                                     Comparison = "L2",
                                     Niche_Type = "Endozoicomonas"
                                   ))
  }
}

endo_overlap_pairwise <- endo_overlap_otus

print(paste("Total endo OTU comparisons:", nrow(endo_overlap_otus)))
print(paste("Total OTUs included:", length(all_endo_otus)))



#### Combine all niche overlaps ####
# Add Site column (NA for individual-level comparisons)
its2_overlap_with_site <- its2_overlap_pairwise %>%
  mutate(Site = NA)

bacteria_overlap_with_site <- bacteria_overlap_pairwise %>%
  mutate(Site = NA)

endo_overlap_pairwise_with_site <- endo_overlap_pairwise %>%
  mutate(Site = NA)

# Now combine all overlaps
all_overlaps_mixed <- rbind(
  its2_overlap_with_site,
  habitat_overlap_by_site,
  bacteria_overlap_with_site,
  endo_overlap_pairwise_with_site)

# summary
pairwise_summary <- all_overlaps_mixed %>%
  pivot_longer(cols = c(CH_j, CH_k), names_to = "Direction", values_to = "CH") %>%
  mutate(
    CH = na_if(CH, Inf),
    CH = na_if(CH, -Inf)
  ) %>%
  filter(!is.na(CH)) %>%
  group_by(Lineage_j, Lineage_k, Niche_Type) %>%
  summarise(
    Mean_CH = round(mean(CH, na.rm = TRUE), 4),
    Median_CH = round(median(CH, na.rm = TRUE), 4),
    SD_CH = round(sd(CH, na.rm = TRUE), 4),
    Min_CH = round(min(CH, na.rm = TRUE), 4),
    Max_CH = round(max(CH, na.rm = TRUE), 4),
    N_Comparisons = n(),
    .groups = 'drop'
  ) %>%
  mutate(Comparison = paste0("L", Lineage_j, " vs L", Lineage_k)) %>%
  select(Comparison, Niche_Type, Mean_CH, Median_CH, SD_CH, Min_CH, Max_CH, N_Comparisons) %>%
  arrange(Comparison, Niche_Type)

print(pairwise_summary)


#### Show overlaps in heatmap ####
heatmap_data <- pairwise_summary %>%
  # Remove duplicates (L3 vs L1 is same as L1 vs L3, just show one direction)
  filter(!grepl("L3 vs L1|L2 vs L1|L3 vs L2", Comparison)) %>%
  mutate(
    Comparison = factor(Comparison, levels = c("L1 vs L2", "L2 vs L3", "L1 vs L3")),
    Niche_Type = factor(Niche_Type, levels = c("ITS2", "PAR", "16S", "Endozoicomonas"))
  )

# Prepare data for heatmap
heatmap_data <- pairwise_summary %>%
  filter(!grepl("L3 vs L1|L2 vs L1|L3 vs L2", Comparison)) %>%
  mutate(
    Comparison = factor(Comparison, levels = c("L1 vs L3", "L2 vs L3", "L1 vs L2")),  # Changed order here
    Niche_Type = factor(Niche_Type, levels = c("ITS2", "PAR", "16S", "Endozoicomonas")))

# Create heatmap
p_heatmap <- heatmap_data %>%
  ggplot(aes(x = Niche_Type, y = Comparison, fill = Mean_CH)) +
  geom_tile(color = "black", linewidth = 0.5) +
  geom_text(aes(label = round(Mean_CH, 3)), size = 3, fontface = "bold") +
  scale_fill_gradient(low = "#ffffff", high = "#55828B", limits = c(0, 1),
                      name = "Mean Horn-Morisita\nIndex") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10, face = "bold", color = "black"),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10))

print(p_heatmap)

pdf("pairwise_overlap_heatmap.pdf", width = 5, height = 3)
print(p_heatmap)
dev.off()


#### Correlate Endos and ITS2 DIV ####
setwd("~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/16S")

#load dataframe with Endo abundance (rel abundance calculated only within endos) and ITS majority type
endo_with_its2 = read.csv("endo_with_its2.csv")

endo_summary <- endo_with_its2 %>%
  group_by(OTU_ID, majority_its2) %>%
  summarise(mean_abundance = mean(proportion), .groups="drop")

ggplot(endo_with_its2, aes(x = majority_its2, y = proportion)) +
  geom_boxplot() +
  facet_wrap(~OTU_ID+lineage, scales="free_y") +
  theme_bw()
endo_with_its2$lineage <- factor(endo_with_its2$lineage)

model <- glm(proportion ~ majority_its2 * lineage, family = quasipoisson, 
             data = subset(endo_with_its2,OTU_ID == "sq9"))
anova(model, test="F")

#### PCA with endos and ITS2 ####
# All ITS2 DIVs data
endo_with_its2_merged = read.csv("endo_with_its2_AllDIVs.csv")
head(endo_with_its2_merged)

endo_with_its2_merged <- merge(endo_with_its2_merged, conds, by = "SampleID")

#make the endo and its data into matrix
endo_matrix <- endo_with_its2_merged %>%
  select(phyloseq_id, OTU_ID, proportion) %>%
  distinct() %>%
  pivot_wider(
    names_from = OTU_ID,
    values_from = proportion,
    values_fill = 0)
its2_matrix <- endo_with_its2_merged %>%
  select(phyloseq_id, its2_type, abundance) %>%
  distinct() %>%
  pivot_wider(
    names_from = its2_type,
    values_from = abundance,
    values_fill = 0)

#combine matrices
endo_its2_matrix <- endo_matrix %>%
  left_join(
    its2_matrix,
    by="phyloseq_id")
endo_its2_matrix = as.data.frame(endo_its2_matrix)
rownames(endo_its2_matrix) <- endo_its2_matrix$phyloseq_id

endo_its2_matrix <- endo_its2_matrix %>%
  select(-phyloseq_id)

# do a Hellinger transformation - a data adjustment method used in community ecology that divides each species' abundance value by the sample total and then takes the square root of that result. 
# It handles zero-heavy community data, reduces the weight of very dominant species, and allows linear ordination methods (like PCA) to bypass the "double-zero" problem.
library(vegan)
endo_its2_hel <- decostand(
  endo_its2_matrix,
  method="hellinger")

pca <- prcomp(endo_its2_hel, scale.=TRUE)

# Doesnt work so keep only columns where there is variance
clean_data <- endo_its2_hel[, apply(endo_its2_hel, 2, var, na.rm = TRUE) > 0]

pca <- prcomp(clean_data, scale. = TRUE)

meta <- endo_with_its2_merged %>%
  select(phyloseq_id, lineage.x, majority_its2, Site) %>%
  distinct()
meta$phyloseq_id = as.character(meta$phyloseq_id)
pca_df <- data.frame(
  pca$x[,1:2],
  phyloseq_id = rownames(pca$x)) %>%
  left_join(meta, by="phyloseq_id")

cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
ggplot(pca_df, 
       aes(PC1, PC2, color=factor(lineage.x), shape = Site)) + 
         geom_point(size=3) + 
         scale_color_manual(values = cols_lineages) +
         theme_bw()
pca$rotation[,1:2]pca$rotation[,1:2]site_data

