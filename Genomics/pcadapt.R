################################################################
########## Outlier analysis with PCAdapt for cryptics ##########
################################################################

setwd("/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers")
#install.packages("pcadapt")
#install.packages("vcfR")
library(pcadapt)
library(vcfR)
library(VennDiagram)
library(readr)
library(tidyr)
library(dplyr)
library(stringr)
library(GenomicRanges)
library(ggplot2)
library(purrr)


#L1 vs L2
vcf_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/p12-filtoutliers.vcf"
vcf <- read.vcfR(vcf_path)
p12 <- read.pcadapt(vcf_path, type = "vcf")
obj12 <- pcadapt(p12, K = 2)

plot(obj12, option = "manhattan")

# Extract p-values and define outliers
pvals12 <- obj12$pvalues
alpha <- 0.01
outliers12 <- which(pvals12 < alpha)
length(outliers12)

# Extract CHROM, POS, LocusID
out_meta12 <- vcf@fix[outliers12, c("CHROM", "POS")]
out_meta12 <- as.data.frame(out_meta12, stringsAsFactors = FALSE)
out_meta12$CHROM <- sapply(strsplit(out_meta12$CHROM, "\\|"), `[`, 3)
out_meta12$LocusID <- paste0(out_meta12$CHROM, ":", out_meta12$POS)
out_meta12$POS <- as.numeric(out_meta12$POS)
head(out_meta12)

# Extract metadata for all loci
plot_df12 <- data.frame(
  CHROM = vcf@fix[, "CHROM"],
  POS   = as.numeric(vcf@fix[, "POS"]),
  pval  = pvals12
)

plot_df12$CHROM <- sapply(strsplit(plot_df12$CHROM, "\\|"), `[`, 3)
alpha <- 0.01
plot_df12$outlier <- plot_df12$pval < alpha

plot_df12 <- plot_df12 %>%
  group_by(CHROM) %>%
  arrange(POS, .by_group = TRUE) %>%
  mutate(chr_len = max(POS)) %>%
  ungroup() %>%
  mutate(chr_start = cumsum(chr_len) - chr_len,
         BPcum = POS + chr_start)
plot_df12 <- plot_df12 %>%
  filter(!startsWith(CHROM, "CAX"))

axis_df12 <- plot_df12 %>%
  group_by(CHROM) %>%
  summarize(center = mean(BPcum))
head(plot_df12)

ggplot(plot_df12, aes(x = BPcum, y = -log10(pval))) +
  geom_point(aes(color = outlier), size = 1.5, alpha = 0.8) +
  scale_color_manual(
    values = c("FALSE" = "#719FA6", "TRUE" = "#5D5179"),
    labels = c("Non-outlier", "Outlier"),
    name = "Locus type"
  ) +
  scale_x_continuous(
    label = axis_df12$CHROM,
    breaks = axis_df12$center
  ) +
  geom_hline(
    yintercept = -log10(alpha),
    linetype = "dashed",
    color = "grey"
  ) +
  labs(
    x = "Chromosome",
    y = expression(-log[10](p)),
    title = "L1 vs L2"
  ) +
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


#L1 vs L3
vcf_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/p13-filtoutliers.vcf"
vcf <- read.vcfR(vcf_path)
p13 <- read.pcadapt(vcf_path, type = "vcf")
obj13 <- pcadapt(p13, K = 2)

plot(obj13, option = "manhattan")

# Extract p-values and define outliers
pvals13 <- obj13$pvalues
alpha <- 0.01
outliers13 <- which(pvals13 < alpha)
length(outliers13)

# Extract CHROM, POS, LocusID
out_meta13 <- vcf@fix[outliers13, c("CHROM", "POS")]
out_meta13 <- as.data.frame(out_meta13, stringsAsFactors = FALSE)
out_meta13$CHROM <- sapply(strsplit(out_meta13$CHROM, "\\|"), `[`, 3)
out_meta13$LocusID <- paste0(out_meta13$CHROM, ":", out_meta13$POS)
out_meta13$POS <- as.numeric(out_meta13$POS)
head(out_meta13)

# Extract metadata for all loci
plot_df13 <- data.frame(
  CHROM = vcf@fix[, "CHROM"],
  POS   = as.numeric(vcf@fix[, "POS"]),
  pval  = pvals13
)

plot_df13$CHROM <- sapply(strsplit(plot_df13$CHROM, "\\|"), `[`, 3)
alpha <- 0.01
plot_df13$outlier <- plot_df13$pval < alpha

plot_df13 <- plot_df13 %>%
  group_by(CHROM) %>%
  arrange(POS, .by_group = TRUE) %>%
  mutate(chr_len = max(POS)) %>%
  ungroup() %>%
  mutate(chr_start = cumsum(chr_len) - chr_len,
         BPcum = POS + chr_start)
plot_df13 <- plot_df13 %>%
  filter(!startsWith(CHROM, "CAX"))

axis_df13 <- plot_df13 %>%
  group_by(CHROM) %>%
  summarize(center = mean(BPcum))
head(plot_df13)

ggplot(plot_df13, aes(x = BPcum, y = -log10(pval))) +
  geom_point(aes(color = outlier), size = 1.5, alpha = 0.8) +
  scale_color_manual(
    values = c("FALSE" = "#719FA6", "TRUE" = "#5D5179"),
    labels = c("Non-outlier", "Outlier"),
    name = "Locus type"
  ) +
  scale_x_continuous(
    label = axis_df13$CHROM,
    breaks = axis_df13$center
  ) +
  geom_hline(
    yintercept = -log10(alpha),
    linetype = "dashed",
    color = "grey"
  ) +
  labs(
    x = "Chromosome",
    y = expression(-log[10](p)),
    title = "L1 vs L3"
  ) +
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

#write.csv(out_meta, "/Users/madelineeppley/Desktop/manta/birostris/birostris_pcadapt_outlier_snps_meta.csv", row.names = FALSE)
#writeLines(out_meta$LocusID, "/Users/madelineeppley/Desktop/manta/birostris/outlier_locus_ids.txt")

#L2 vs L3
vcf_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/p23-filtoutliers.vcf"
vcf <- read.vcfR(vcf_path)
p23 <- read.pcadapt(vcf_path, type = "vcf")
obj23 <- pcadapt(p23, K = 2)

plot(obj23, option = "manhattan")

# Extract p-values and define outliers
pvals23 <- obj23$pvalues
alpha <- 0.01
outliers23 <- which(pvals23 < alpha)
length(outliers23)

# Extract CHROM, POS, LocusID
out_meta23 <- vcf@fix[outliers23, c("CHROM", "POS")]
out_meta23 <- as.data.frame(out_meta23, stringsAsFactors = FALSE)
out_meta23$CHROM <- sapply(strsplit(out_meta23$CHROM, "\\|"), `[`, 3)
out_meta23$LocusID <- paste0(out_meta23$CHROM, ":", out_meta23$POS)
out_meta23$POS <- as.numeric(out_meta23$POS)
head(out_meta23)

# Extract metadata for all loci
plot_df23 <- data.frame(
  CHROM = vcf@fix[, "CHROM"],
  POS   = as.numeric(vcf@fix[, "POS"]),
  pval  = pvals23
)

plot_df23$CHROM <- sapply(strsplit(plot_df23$CHROM, "\\|"), `[`, 3)
alpha <- 0.01
plot_df23$outlier <- plot_df23$pval < alpha

plot_df23 <- plot_df23 %>%
  group_by(CHROM) %>%
  arrange(POS, .by_group = TRUE) %>%
  mutate(chr_len = max(POS)) %>%
  ungroup() %>%
  mutate(chr_start = cumsum(chr_len) - chr_len,
         BPcum = POS + chr_start)
plot_df23 <- plot_df23 %>%
  filter(!startsWith(CHROM, "CAX"))

axis_df23 <- plot_df23 %>%
  group_by(CHROM) %>%
  summarize(center = mean(BPcum))
head(plot_df23)

ggplot(plot_df23, aes(x = BPcum, y = -log10(pval))) +
  geom_point(aes(color = outlier), size = 1.5, alpha = 0.8) +
  scale_color_manual(
    values = c("FALSE" = "#719FA6", "TRUE" = "#5D5179"),
    labels = c("Non-outlier", "Outlier"),
    name = "Locus type"
  ) +
  scale_x_continuous(
    label = axis_df23$CHROM,
    breaks = axis_df23$center
  ) +
  geom_hline(
    yintercept = -log10(alpha),
    linetype = "dashed",
    color = "grey"
  ) +
  labs(
    x = "Chromosome",
    y = expression(-log[10](p)),
    title = "L2 vs L3"
  ) +
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

#### Make Venn Diagram ####
# Extract LocusIDs from each dataset
loci12 <- out_meta12$LocusID
loci13 <- out_meta13$LocusID
loci23 <- out_meta23$LocusID

# find total number of unique outliers across datasets
unique_loci <- unique(c(loci12, loci13, loci23))

# Create a list for the Venn diagram
loci_list <- list(
  "12" = loci12,
  "13" = loci13,
  "23" = loci23
)

# Draw Venn diagram
venn.plot <- venn.diagram(
  x = loci_list,
  filename = NULL,
  fill = c("#9AE2AA", "#4F759B", "#719FA6"),
  alpha = 0.5,
  cex = 2,
  cat.cex = 1.5
)

# Plot
grid::grid.draw(venn.plot)

################################################################################
################### Find annotations for outlier Fst Windows ###################
################################################################################

#gff <- read_tsv("/projectnb/davieslab/allys/SSIDgenome/jaSidSide1.emapper.decorated.gff.gz",
#                comment = "##",
#               col_names = c("seqid", "source", "type", "start", "end",
#                              "score", "strand", "phase", "attributes"))

# Split the attributes column into key-value pairs
#gff_parsed <- gff %>%
#  mutate(attributes = str_split(attributes, ";")) %>%
#  unnest(attributes) %>%
#  separate(attributes, into = c("key", "value"), sep = "=", fill = "right") %>%
#  pivot_wider(names_from = key, values_from = value)
#head(gff_parsed)

#making the parsed gff file flat to save as csv
#gff_csv <- gff_parsed %>%
#  mutate(across(where(is.list), ~ sapply(., function(x)
#    if (is.null(x)) NA else paste(unlist(x), collapse = ";")
#  )))
#head(gff_csv)
#write_csv(gff_csv, "parsed_gff.csv")

gff_csv <- read.csv("parsed_gff.csv", header = TRUE)

# Keep only relevant GFF columns
gff_small <- gff_csv %>%
  select(seqid, start, end, type, em_Preferred_name, em_desc, em_PFAMs, em_KEGG_ko, em_GOs)
head(gff_small)

#Create a column with CHROM and end_pos so that each loci has a unique snp_id across the datasets
gff_small = gff_small %>%
  unite("chrom_pos",c('seqid',"end"), sep = "_", na.rm = FALSE, remove = FALSE) 


# turn info from our SNP data frame into a GenomicRanges object - stores genomic coordinates in a standardized way
plot_df12$LocusID <- paste0(plot_df12$CHROM, ":", plot_df12$POS)
outliers12_ranges <- GRanges(
  seqnames = plot_df12$CHROM,
  ranges = IRanges(start = plot_df12$POS, end = plot_df12$POS),
  snp_id = plot_df12$LocusID,
  pval = plot_df12$pval, #remove if doing outliers
  outlier = plot_df12$outlier # remove if doing outliers
) # change this to out_meta12 if you only want outliers

plot_df13$LocusID <- paste0(plot_df13$CHROM, ":", plot_df13$POS)
outliers13_ranges <- GRanges(
  seqnames = plot_df13$CHROM,
  ranges = IRanges(start = plot_df13$POS, end = plot_df13$POS),
  snp_id = plot_df13$LocusID,
  pval = plot_df13$pval, #remove if doing outliers
  outlier = plot_df13$outlier # remove if doing outliers
) # change this to out_meta13 if you only want outliers

plot_df23$LocusID <- paste0(plot_df23$CHROM, ":", plot_df23$POS)
outliers23_ranges <- GRanges(
  seqnames = plot_df23$CHROM,
  ranges = IRanges(start = plot_df23$POS, end = plot_df23$POS),
  snp_id = plot_df23$LocusID,
  pval = plot_df23$pval, #remove if doing outliers
  outlier = plot_df23$outlier # remove if doing outliers
) # change this to out_meta23 if you only want outliers

# filter to get just the gene entries in the gff3 file (the file includes everything like mRNA, exons, etc.)
gene_features <- gff_small %>% 
  filter(type == "mRNA") 
gene_gr <- GRanges(
  chrom_pos = gene_features$chrom_pos,
  seqnames = gene_features$seqid,
  ranges   = IRanges(start = gene_features$start,
                     end   = gene_features$end),
  gene_name = gene_features$em_Preferred_name,
  pFAM = gene_features$em_PFAMs,
  GO = gene_features$em_GOs,
  desc = gene_features$em_desc
)
# find overlaps between our SNPs and genes in gff3 file
hits12 <- findOverlaps(outliers12_ranges, gene_gr)
hits13 <- findOverlaps(outliers13_ranges, gene_gr)
hits23 <- findOverlaps(outliers23_ranges, gene_gr)


# create an annotation data frame
annotated12 <- data.frame(
  chrom_pos = mcols(gene_gr)$chrom_pos[subjectHits(hits12)],
  snp_id   = outliers12_ranges$snp_id[queryHits(hits12)],
  gene     = mcols(gene_gr)$gene_name[subjectHits(hits12)],
  desc = mcols(gene_gr)$desc[subjectHits(hits12)],
  pFAM = mcols(gene_gr)$pFAM[subjectHits(hits12)],
  GO = mcols(gene_gr)$GO[subjectHits(hits12)],
  pval     = outliers12_ranges$pval[queryHits(hits12)]
)

annotated13 <- data.frame(
  chrom_pos = mcols(gene_gr)$chrom_pos[subjectHits(hits13)],
  snp_id   = outliers13_ranges$snp_id[queryHits(hits13)],
  gene     = mcols(gene_gr)$gene_name[subjectHits(hits13)],
  desc = mcols(gene_gr)$desc[subjectHits(hits13)],
  pFAM = mcols(gene_gr)$pFAM[subjectHits(hits13)],
  GO = mcols(gene_gr)$GO[subjectHits(hits13)],
  pval     = outliers13_ranges$pval[queryHits(hits13)]
)

annotated23 <- data.frame(
  chrom_pos = mcols(gene_gr)$chrom_pos[subjectHits(hits23)],
  snp_id   = outliers23_ranges$snp_id[queryHits(hits23)],
  gene     = mcols(gene_gr)$gene_name[subjectHits(hits23)],
  desc = mcols(gene_gr)$desc[subjectHits(hits23)],
  pFAM = mcols(gene_gr)$pFAM[subjectHits(hits23)],
  GO = mcols(gene_gr)$GO[subjectHits(hits23)],
  pval     = outliers23_ranges$pval[queryHits(hits23)]
)


#write.csv(annotated12, "annotated12.csv")
#write.csv(annotated13, "annotated13.csv")
#write.csv(annotated23, "annotated23.csv")

#### Make plots of allele frequencies ####
vcf12_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/p12-filtoutliers.vcf"
vcf12 <- read.vcfR(vcf12_path)
vcf13_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/p13-filtoutliers.vcf"
vcf13 <- read.vcfR(vcf13_path)
vcf23_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/p23-filtoutliers.vcf"
vcf23 <- read.vcfR(vcf23_path)

#merged_snps <- vcf12 %>%
#  inner_join(vcf13, by = c("CHROM", "POS"), suffix = c("_vcf1", "_vcf2")) %>%
#  inner_join(vcf23, by = c("CHROM", "POS"))


# Get sample names
vcf12_samples <- colnames(extract.gt(vcf12))
head(vcf12_samples)
vcf13_samples <- colnames(extract.gt(vcf13))
head(vcf13_samples)
vcf23_samples <- colnames(extract.gt(vcf23))
head(vcf23_samples)

#vcf_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/bs-outliers/final_merged.vcf"
#vcf_path <- "/projectnb/davieslab/allys/Panama2022/no-sym-seqs/ssids/angsd/no-clones/sfilt_maxhet.vcf"
#vcf_all <- read.vcfR(vcf_path)

# load in metadata
i2p=read.table("final_bams_lineage_removal_alignment2.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # 2-column tab-delimited table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.
head(i2p)

# Get lineage data to align with vcf
meta12 <- i2p[i2p$bam %in% vcf12_samples, ]
meta12 <- meta12[match(vcf12_samples, meta12$bam), ]
lineage12 <- meta12$lineage

meta13 <- i2p[i2p$bam %in% vcf13_samples, ]
meta13 <- meta13[match(vcf13_samples, meta13$bam), ]
lineage13 <- meta13$lineage

meta23 <- i2p[i2p$bam %in% vcf23_samples, ]
meta23 <- meta23[match(vcf23_samples, meta23$bam), ]
lineage23 <- meta23$lineage

#vcf_samples <- colnames(extract.gt(vcf_all))
#head(vcf_samples)

#meta <- i2p[i2p$bam %in% vcf_samples, ]
#meta <- meta[match(vcf_samples, meta$bam), ]
#lineage <- meta$lineage

#identify gene you want
#chrom_SPAG9 <- "ENA|OZ034972|OZ034972.1" 
#pos_SPAG9 <- "11466153"

chrom_RDH8 <- "ENA|OZ034967|OZ034967.1" # photoreception
pos_RDH8 <- "48890559"

chrom_CYP2U1 <- "ENA|OZ034968|OZ034968.1" # lipid metabolism and detoxification
pos_CYP2U1 <- "57007226"

chrom_ITGA9 <- "ENA|OZ034971|OZ034971.1" # ECM
pos_ITGA9 <- "4733796"

chrom_SLC25A11 <- "ENA|OZ034967|OZ034967.1" # redox homeostasis
pos_SLC25A11 <- "35023762"

chrom_ADAMTS10 <- "ENA|OZ034976|OZ034976.1"
pos_ADAMTS10 <- "33223244"

chrom_FOXRED2 <- "ENA|OZ034973|OZ034973.1"
pos_FOXRED2 <- "38682048"

chrom_CA2 <- "ENA|OZ034972|OZ034972.1"
pos_CA2 <- "5284830"

chrom_GABBR1 <- "ENA|OZ034967|OZ034967.1" # settlement cues, mechanosensory
pos_GABBR1 <- "66247784"

chrom_LAMB1 <- "ENA|OZ034970|OZ034970.1"
pos_LAMB1 <- "52842189"

chrom_PGK1 <- "ENA|OZ034972|OZ034972.1"
pos_PGK1 <- "17510842"

chrom_DNAH12 <- "ENA|OZ034972|OZ034972.1" # sperm flagella
pos_DNAH12 <- "16459669"

chrom_DMBT1 <- "ENA|OZ034970|OZ034970.1"
pos_DMBT1 <- "18150365"

chrom_HLF <- "ENA|OZ034972|OZ034972.1"
pos_HLF <- "26109339"

chrom_CUBN <- "ENA|OZ034972|OZ034972.1"
pos_CUBN <- "18946682"

chrom_WNT6 <- "ENA|OZ034979|OZ034979.1"
pos_WNT6 <- "39640339"

chrom_STYXL1 <- "ENA|OZ034978|OZ034978.1"
pos_STYXL1 <- "36804391"

chrom_NOTCH2 <- "ENA|OZ034966|OZ034966.1"
pos_NOTCH2 <- "68273933"

chrom_WNT1 <- "ENA|OZ034972|OZ034972.1" # developmental patterning and tissue organization
pos_WNT1 <- "362291"

chrom_PLA2G1B <- "ENA|OZ034968|OZ034968.1"
pos_PLA2G1B <- "12688445"

#check for a gene to troubleshoot
fix12 <- getFIX(vcf12)
fix13 <- getFIX(vcf13)
fix23 <- getFIX(vcf23)

fix12 <- as.data.frame(getFIX(vcf12), stringsAsFactors = FALSE)
fix13 <- as.data.frame(getFIX(vcf13), stringsAsFactors = FALSE)
fix23 <- as.data.frame(getFIX(vcf23), stringsAsFactors = FALSE)

fix12_rename <- fix12 %>% rename_with(~ paste0(., "_vcf12"), -c(CHROM, POS))
fix13_rename <- fix13 %>% rename_with(~ paste0(., "_vcf13"), -c(CHROM, POS))
fix23_rename <- fix23 %>% rename_with(~ paste0(., "_vcf23"), -c(CHROM, POS))

#Merge 
merged_fix <- fix12_rename %>%
  full_join(fix13_rename, by = c("CHROM", "POS")) %>%
  full_join(fix23_rename, by = c("CHROM", "POS"))

troubleshoot_snp <- merged_fix %>%
  filter(CHROM == chrom_STYXL1 & POS == pos_STYXL1)
troubleshoot_snp

#compile
gene_info <- tibble(
  gene = c(
    "RDH8", "ITGA9",
    "ADAMTS10", "FOXRED2", "CA2",
    "DNAH12", "DMBT1",
    "HLF", "WNT6",
    "NOTCH2", "WNT1", "PLA2G1B"
  ),
  chrom = c(
    chrom_RDH8, chrom_ITGA9,
    chrom_ADAMTS10, chrom_FOXRED2,
    chrom_CA2,
    chrom_DNAH12, chrom_DMBT1, chrom_HLF,
    chrom_WNT6, chrom_NOTCH2, chrom_WNT1,
    chrom_PLA2G1B
  ),
  pos = as.numeric(c(
    pos_RDH8, pos_ITGA9,
    pos_ADAMTS10, pos_FOXRED2,
    pos_CA2,
    pos_DNAH12, pos_DMBT1, pos_HLF,
    pos_WNT6, pos_NOTCH2, pos_WNT1,
    pos_PLA2G1B
  ))
)

##### set up dataframe to loliplot #####

# Build the aligned VCF, Lineage, and Meta lists dynamically
vcf_list <- list(vcf12, vcf13, vcf23)

meta_list    <- list()
lineage_list <- list()

for (i in seq_along(vcf_list)) {
  vcf_samples <- colnames(extract.gt(vcf_list[[i]], element = "GT"))
  
  meta_sub <- i2p[i2p$bam %in% vcf_samples, ]
  meta_sub <- meta_sub[match(vcf_samples, meta_sub$bam), ]
  
  meta_list[[i]]    <- meta_sub
  lineage_list[[i]] <- meta_sub$lineage
}

# Safe variant lookup function
get_snp_gt <- function(vcf, chrom, pos) {
  fix <- getFIX(vcf)
  row <- which(fix[, "CHROM"] == chrom & fix[, "POS"] == pos)
  if (length(row) == 0) return(NULL)
  
  return(list(
    gt  = extract.gt(vcf, element = "GT")[row, ],
    ref = fix[row, "REF"],
    alt = fix[row, "ALT"]
  ))
}


process_gene <- function(vcf_list, gene_name, chrom, pos, lineage_list, meta_list) {
  results <- list()
  for (i in seq_along(vcf_list)) {
    tryCatch({
      res <- get_snp_gt(vcf_list[[i]], chrom, pos)
      if (is.null(res) || length(res$gt) == 0) next
      
      df <- data.frame(
        sample = names(res$gt),
        genotype = res$gt,
        lineage = lineage_list[[i]],
        depth = if(!is.null(meta_list[[i]]$Actual_depth)) meta_list[[i]]$Actual_depth else NA,
        ref = res$ref,
        alt = res$alt,
        gene = gene_name,
        stringsAsFactors = FALSE
      )
      results[[length(results) + 1]] <- df
    }, error = function(e) next)
  }
  
  if (length(results) == 0) return(NULL)
  
  combined <- do.call(rbind, results)
  
  combined$genotype_cat <- NA_character_
  
  combined$genotype_cat[combined$genotype %in% c("0/0", "0|0")] <- "Ancestral"
  combined$genotype_cat[combined$genotype %in% c("0/1", "1/0", "0|1", "1|0")] <- "Heterozygous"
  combined$genotype_cat[combined$genotype %in% c("1/1", "1|1")] <- "Derived"
  
  return(combined[!is.na(combined$genotype_cat), ])
}


# Map over your gene metadata table
all_genes_list <- pmap(gene_info, function(gene, chrom, pos) {
  process_gene(
    vcf_list = vcf_list,
    gene_name = gene,
    chrom = as.character(chrom),
    pos = as.character(pos),
    lineage_list = lineage_list,
    meta_list = meta_list
  )
})

# Drop null entries and bind rows
all_genes_list <- all_genes_list[!sapply(all_genes_list, is.null)]
all_genes_df <- do.call(rbind, all_genes_list)

# Deduplicate samples that are shared between files
all_genes_unique <- all_genes_df %>%
  group_by(gene, sample) %>%
  summarise(
    lineage = dplyr::first(lineage),
    genotype_cat = dplyr::first(na.omit(genotype_cat)),
    .groups = "drop"
  )

#Final Frequency Calculation for the Plot
merged_freq <- all_genes_unique %>%
  group_by(gene, lineage, genotype_cat) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(gene, lineage) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

merged_freq$lineage <- as.factor(merged_freq$lineage)

cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")

merged_freq$gene <- factor(merged_freq$gene, levels = c("ADAMTS10", "CA2", "DNAH12", 
                                                        "FOXRED2", "ITGA9","HLF",  
                                                        "PLA2G1B", "RDH8", "WNT1"))

# loli
# Rest of your plotting code stays the same
loliplot <- ggplot(merged_freq,
                   aes(x = lineage, y = freq,
                       color = factor(lineage))) +
  
  # Add lines connecting points
  geom_line(
    aes(group = lineage, alpha = 0.3),
    linewidth = 0.3
  ) +
  
  # Add points
  geom_point(
    aes(shape = genotype_cat),
    size = 1.5) +
  
  scale_color_manual(values = cols_lineages) +
  scale_shape_manual(
    values = c("Ancestral" = 16, "Heterozygous" = 17, "Derived" = 15),
    name = "Genotype"
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  
  # Add white space between genes
  facet_wrap(~gene, scales = "free_x", nrow = 1) +
  
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2),
    axis.text = element_text(size = 7, color = "black"),
    axis.title = element_text(size = 7, color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    strip.text = element_text(size = 8, face = "bold"),
    panel.spacing = unit(0.5, "cm")  # White space between facets
  ) +
  labs(y = "Frequency", x = "Lineage") +
  theme(legend.position = "NONE")
loliplot

ggsave("Loliplot.pdf", plot = loliplot, width = 6, height = 1.55, units = "in", dpi = 300)



##### OLD ######
#define comparisons
lineage_info <- tibble(
  vcf_name   = c("merged_fix"),      
  meta_name  = c("meta"),    
  lineage    = list(lineage))

calc_genotype_freq <- function(vcf, lineage_vec, meta, chrom, pos, gene){
  res <- get_snp_gt(vcf, chrom, pos)
  if(is.null(res)) return(NULL)
  gt  <- res$gt
  ref <- res$ref
  alt <- res$alt
  df <- data.frame(sample = names(gt),
                   genotype = gt,
                   lineage = lineage_vec)
  df$genotype_cat <- case_when(
    df$genotype=="0/0" ~ "Ancestral",
    df$genotype %in% c("0/1","1/0") ~ "Heterozygous",
    df$genotype=="1/1" ~ "Derived",
    TRUE ~ NA_character_)
  df <- df %>%
    filter(!is.na(genotype_cat)) %>%
    distinct(sample, .keep_all=TRUE)
  freq <- df %>%
    count(lineage, genotype_cat) %>%
    group_by(lineage) %>%
    mutate(freq=n/sum(n)) %>%
    ungroup()
  freq$gene <- gene
  freq}

# pull a specific gene
get_snp_gt <- function(vcf, chrom, pos) {
  fix <- getFIX(vcf)
  row <- which(fix[, "CHROM"] == chrom & fix[, "POS"] == pos)
  if (length(row) == 0) return(NULL)
  
  return(list(
    gt  = extract.gt(vcf, element = "GT")[row, ],
    ref = fix[row, "REF"],
    alt = fix[row, "ALT"]
  ))
}


freq_all <- crossing(
  lineage_info, 
  gene_info
) %>% 
  rowwise() %>% 
  mutate(
    freq = list(
      calc_genotype_freq(
        vcf = get(vcf_name), 
        lineage_vec = lineage,        
        meta = get(meta_name), 
        chrom = as.character(chrom),   
        pos = as.character(pos),       
        gene = gene
      )
    )
  ) %>% 
  ungroup() %>% 
  filter(!map_lgl(freq, is.null)) %>%  
  select(freq) %>%
  unnest(freq)


ggplot(freq,
       aes(x = gene,
           y = freq,
           color = factor(lineage),
           group = interaction(lineage, genotype_cat))) +
  
  geom_point(
    aes(shape = genotype_cat),
    position = position_dodge(width = 0.5),
    size = 2) +
  
  geom_line(
    aes(group = interaction(lineage, gene)),
    position = position_dodge(width = 0.5),
    linewidth = 0.6
  ) +
  
  facet_wrap(~gene) +
  
  scale_color_manual(values = cols_lineages) +
  scale_shape_manual(
    values = c(
      Ancestral = 16,
      Heterozygous = 17,
      Derived = 15
    )
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )



#BARPLOTS

res23 <- get_snp_gt(vcf23, chrom_DMBT1, pos_DMBT1)
gt23  <- res23$gt
ref   <- res23$ref
alt   <- res23$alt
res13 <- get_snp_gt(vcf13, chrom_DMBT1, pos_DMBT1)
gt13  <- res13$gt
ref   <- res13$ref
alt   <- res13$alt
res12 <- get_snp_gt(vcf12, chrom_DMBT1, pos_DMBT1)
gt12  <- res12$gt
ref   <- res12$ref
alt   <- res12$alt


# build dataframes for the ones that existed
df23 <- data.frame(
  sample = names(gt23),
  genotype = gt23,
  lineage = lineage23,
  depth = meta23$Actual_depth)
df12 <- data.frame(
  sample = names(gt12),
  genotype = gt12,
  lineage = lineage12,
  depth = meta12$Actual_depth)
df13 <- data.frame(
  sample = names(gt13),
  genotype = gt13,
  lineage = lineage13,
  depth = meta13$Actual_depth)

df_DMBT1 <- rbind(df13, df12)

df_DMBT1$genotype_cat <- NA
df_DMBT1$genotype_cat[df_DMBT1$genotype == "0/0"] <- paste0(ref, "/", ref)
df_DMBT1$genotype_cat[df_DMBT1$genotype %in% c("0/1","1/0")] <- paste0(ref, "/", alt)
df_DMBT1$genotype_cat[df_DMBT1$genotype == "1/1"] <- paste0(alt, "/", alt)

df_DMBT1 <- df_DMBT1[!is.na(df_DMBT1$genotype_cat), ]
head(df_DMBT1)

df_DMBT1_unique <- df_DMBT1 %>%
  group_by(sample) %>%
  summarise(
    lineage = dplyr::first(lineage),
    genotype_cat = dplyr::first(na.omit(genotype_cat)),
    .groups = "drop")
freq_df <- df_DMBT1_unique %>%
  group_by(lineage, genotype_cat) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(lineage) %>%
  mutate(freq = n / sum(n))
head(freq_df)

freq_df$lineage = as.factor(freq_df$lineage)

ggplot(freq_df,
       aes(x = lineage, y = freq,
           color = factor(lineage))) +
  
  geom_point(
    aes(shape = genotype_cat),
    position = position_dodge(width = 0.01),
    size = 5) +
  
  geom_line(
    aes(group = interaction(lineage)),
    position = position_dodge(width = 0.5),
    linewidth = 0.6
  ) +
  
  scale_color_manual(values = cols_lineages) +
  scale_shape_manual(
    values = c(
      "C/C" = 16,      # Ancestral/homozygous
      "T/C" = 17,      # Heterozygous
      "T/T" = 15       # Derived/homozygous
    )
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(y = "DMBT1")


ggplot(freq_df, aes(x = factor(lineage), y = freq, fill = genotype_cat)) +
  geom_col(position = "fill") +
  scale_fill_manual(values = c("#7C7287", "#4F759B", "#719FA6")) +
  labs(y = "DMBT1 - Genotype frequency",
       x = "Lineage",
       fill = "Genotype") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.text = element_text(size = 5, colour = "black"),
        axis.title = element_text(size = 6.5, colour = "black"),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))
ggsave("AF_DMBT1.pdf", width = 3.5, height = 2)

#plot genotype by depth
df_DNAH12 <- df_DNAH12[!is.na(df_DNAH12$genotype_cat) & !is.na(df_DNAH12$depth), ]

ggplot(df_DNAH12, aes(x = depth, y = factor(lineage), color = genotype_cat)) +
  geom_jitter(height = 0.2, alpha = 0.7, size = 1.5) +
  scale_color_manual(values = c("#7C7287", "#4F759B", "#719FA6")) +
  labs(
    x = "Depth (ft)",
    y = "Lineage",
    color = "Genotype") +
  theme_minimal()


# Plot all genes in gene_list together
# Function to extract and process gene data
# Updated function with error handling
process_gene <- function(vcf_list, gene_name, chrom, pos, lineage_list, meta_list) {
  results <- list()
  
  for (i in seq_along(vcf_list)) {
    tryCatch({
      res <- get_snp_gt(vcf_list[[i]], chrom, pos)
      
      # Skip if no data returned
      if (is.null(res) || length(res$gt) == 0) {
        return(NULL)
      }
      
      df <- data.frame(
        sample = names(res$gt),
        genotype = res$gt,
        lineage = lineage_list[[i]],
        depth = meta_list[[i]]$Actual_depth,
        ref = res$ref,
        alt = res$alt,
        gene = gene_name,
        stringsAsFactors = FALSE
      )
      results[[i]] <- df
    }, error = function(e) {
      message(paste("Warning: Could not process", gene_name, "in VCF", i, "-", e$message))
      return(NULL)
    })
  }
  
  # Filter out NULL results
  results <- results[!sapply(results, is.null)]
  
  if (length(results) == 0) {
    message(paste("Skipping", gene_name, "- no data found"))
    return(NULL)
  }
  
  combined <- do.call(rbind, results)
  rownames(combined) <- NULL
  
  # Convert genotypes to classifications
  combined$genotype_cat <- case_when(
    combined$genotype == "0/0" ~ "Ancestral",
    combined$genotype %in% c("0/1", "1/0") ~ "Heterozygous",
    combined$genotype == "1/1" ~ "Derived",
    TRUE ~ NA_character_
  )
  
  combined <- combined[!is.na(combined$genotype_cat), ]
  
  if (nrow(combined) == 0) {
    message(paste("Skipping", gene_name, "- no valid genotypes"))
    return(NULL)
  }
  
  return(combined)
}


# Process all genes, filtering out NULLs
# Group your independent VCF objects together
vcf_list <- list(vcf12, vcf13, vcf23)
meta_list    <- list()
lineage_list <- list()

for (i in seq_along(vcf_list)) {
  # Extract sample column names for the current VCF
  vcf_samples <- colnames(extract.gt(vcf_list[[i]], element = "GT"))
  
  # Filter and reorder your master i2p data frame to perfectly match this VCF's columns
  meta_sub <- i2p[i2p$bam %in% vcf_samples, ]
  meta_sub <- meta_sub[match(vcf_samples, meta_sub$bam), ]
  
  # Store the matching slices in our lists
  meta_list[[i]]    <- meta_sub
  lineage_list[[i]] <- meta_sub$lineage
}

process_gene <- function(vcf_list, gene_name, chrom, pos, lineage_list, meta_list) {
  results <- list()
  for (i in seq_along(vcf_list)) {
    tryCatch({
      res <- get_snp_gt(vcf_list[[i]], chrom, pos)
      if (is.null(res) || length(res$gt) == 0) next
      
      df <- data.frame(
        sample = names(res$gt),
        genotype = res$gt,
        lineage = lineage_list[[i]],
        depth = if(!is.null(meta_list[[i]]$Actual_depth)) meta_list[[i]]$Actual_depth else NA,
        ref = res$ref,
        alt = res$alt,
        gene = gene_name,
        stringsAsFactors = FALSE
      )
      results[[length(results) + 1]] <- df
    }, error = function(e) next)
  }
  
  if (length(results) == 0) return(NULL)
  
  combined <- do.call(rbind, results)
  combined$genotype_cat <- case_when(
    combined$genotype %in% c("0/0", "0|0") ~ "Ancestral",
    combined$genotype %in% c("0/1", "1/0", "0|1", "1|0") ~ "Heterozygous",
    combined$genotype %in% c("1/1", "1|1") ~ "Derived",
    TRUE ~ NA_character_
  )
  return(combined[!is.na(combined$genotype_cat), ])
}

all_genes_list <- pmap(gene_info, function(gene, chrom, pos) {
  process_gene(
    vcf_list = vcf_list,
    gene_name = gene,
    chrom = as.character(chrom),
    pos = as.character(pos),
    lineage_list = lineage_list,
    meta_list = meta_list
  )
})

# Filter out empty entries and combine rows
all_genes_list <- all_genes_list[!sapply(all_genes_list, is.null)]
all_genes_df <- do.call(rbind, all_genes_list)

# Deduplicate overlapping populations safely
all_genes_unique <- all_genes_df %>%
  group_by(gene, sample) %>%
  summarise(
    lineage = dplyr::first(lineage),
    genotype_cat = dplyr::first(na.omit(genotype_cat)),
    .groups = "drop"
  )

# Calculate your target frequencies
merged_freq <- all_genes_unique %>%
  group_by(gene, lineage, genotype_cat) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(gene, lineage) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

merged_freq$lineage <- as.factor(merged_freq$lineage)

# Rest of your plotting code stays the same
loliplot <- ggplot(merged_freq,
       aes(x = lineage, y = freq,
           color = factor(lineage))) +
  
  # Add lines connecting points
  geom_line(
    aes(group = lineage, alpha = 0.3),
    linewidth = 0.3
  ) +
  
  # Add points
  geom_point(
    aes(shape = genotype_cat),
    size = 1.5) +
  
  scale_color_manual(values = cols_lineages) +
  scale_shape_manual(
    values = c("Ancestral" = 16, "Heterozygous" = 17, "Derived" = 15),
    name = "Genotype"
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format()
  ) +
  
  # Add white space between genes
  facet_wrap(~gene, scales = "free_x", nrow = 1) +
  
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2),
    axis.text = element_text(size = 7, color = "black"),
    axis.title = element_text(size = 7, color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    strip.text = element_text(size = 8, face = "bold"),
    panel.spacing = unit(0.5, "cm")  # White space between facets
  ) +
  labs(y = "Frequency", x = "Lineage") +
  theme(legend.position = "NONE")
loliplot

ggsave("Loliplot.pdf", plot = loliplot, width = 6, height = 1.55, units = "in", dpi = 300)

##### Dan's code which produces a list of outlier or neutral sites
## fornicata outlier and neutral loci selection using PCANGSD

#library(RcppCNPy)
#library(bigutilsr)
#library(qvalue)
#library(GenomicRanges)
#library(tidyverse)

#filename="fornicata_outlier_out.pcadapt.zscores.npy"
#zscores <- npyLoad(filename)

#number of PCs you care about
#PCs=1
#dflist2=list()
#for (K in 1:PCs){
#  NAME=paste("PC",K, sep="")
#  print(NAME)
#  dist=(zscores[,K] - median(zscores[,K]))^2
#  #colnames(dist)=NAME
#  #dflist[K]=dist
#  pvals=data.frame(pchisq(dist, df=K, lower.tail=F))
#  print(pvals)
#  dflist2[K]=pvals
#  names(dflist2)[K]=NAME
  
#}

#pval=bind_rows(dflist2, .id = "column_label")
#p<-read.table("fornicata_Sites4PCAngsd.sites",colC=c("factor","integer"))
#dflist=list()
#for (i in 1:PCs){
#  df=cbind(p,pval[,i])
#  colnames(df)=c("contig","pos","pval")
#  df$qval <- qvalue(df$pval)$qvalues
#  alpha <- 0.005
#  df_outliers=subset(df, qval < alpha)
#  print(nrow(df_outliers))
#  df_outliers=select(df_outliers, -c("pval","qval"))#removing p and qvals for fishers
#  dflist[[i]]=df_outliers
#  names(dflist)[i]=colnames(pval)[i]
#}

#fornicata_outliers = dflist

#write.table(fornicata_outliers, "f_outliers.txt", sep = "\t", row.names = F)


#### Mads's code to run with parameterization on full SNP dataset
############### libs ##################
library(pcadapt)
library(qvalue)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(scales)
library(tidyverse)

#################### read data ##################
Z <- readRDS("/Users/madelineeppley/Desktop/cvi25files/20250606_THINNEDSNPs_seascape_labeled.rds")
Z <- as.matrix(Z)
str(Z)

Y <- readRDS("/Users/madelineeppley/Desktop/cvi25files/20250606_FULLSNPs_seascape_labeled.rds")
Y <- as.matrix(Y)
str(Y)

mut_matrix <- readRDS("/Users/madelineeppley/Desktop/cvi25files/20250605_FULLmuts_seascape.rds")

X <- readRDS("/Users/madelineeppley/Desktop/cvi25files/20250604_samp_full_subset_seascape.rds")

# remove laguna madre
X <- X %>% filter(ID_SiteDate != "LM_TX_2022-7-10")

# now remove our introgressing sites, this includes Chesapeake, NC, and Ap Bay
X <- X %>% filter(ID_SiteDate != "IL_ApBay_FL_2023-10-3") # ap bay 1
X <- X %>% filter(ID_SiteDate != "EC_ApBay_FL_2023-10-4") # ap bay 2
X <- X %>% filter(ID_SiteDate != "NPS_PS_NC_2022-10-12") # northern NC
X <- X %>% filter(ID_SiteDate != "WS_CB_VA_2022-10-7") # VA 1
X <- X %>% filter(ID_SiteDate != "DWS_CB_VA_2022-10-7") # VA 2
X <- X %>% filter(ID_SiteDate != "CC_VA_2022-7-11") # VA 3 - this is our eastern shore site, which is not really introgressing, i'm going to take it out for now but later might add back in 
X <- X %>% filter(ID_SiteDate != "LCP_UP_MD_2022-10-20") # MD upper Chesapeake site

dim(X) #610 inds

# lets reduce columns here so that when we bind we don't have repetitive names
X <- data.frame(
  clean_ID = X$clean_ID,
  Label_ind = X$Label_ind,
  ID_SiteDate = X$ID_SiteDate,
  Sex = X$Sex,
  Shell_length_cm = X$Shell_length_cm,
  Shell_width_cm = X$Shell_width_cm)

keep <- which(X$ID_SiteDate != "LM_TX_2022-7-10") #610 individuals

# Filter Z to keep only those individuals
Z_filtered <- Z[keep, ]

# pcadapt will expect snps in rows and individuals in columns, so we need to transpose Z
Z_t <- t(Z_filtered)

Y_filtered <- Y[keep, ]
Y_t <- t(Y_filtered)

################## finding best value of K ###################
# now run the pca_adapt first with K=20
thinned_filename <- read.pcadapt(Z_t, type = "pcadapt") # parameterize on thinned
full_filename <- read.pcadapt(Y_t, type = "pcadapt") # parameterize on thinned
pcadapt_result <- pcadapt(thinned_filename, K = 20)

# plot results
plot(pcadapt_result, option = "screeplot") # looks like a reasonable choice is K = 2 or K = 3
variance_prop <- pcadapt_result$singular.values^2/sum(pcadapt_result$singular.values^2)
cumulative_var <- cumsum(variance_prop)

plot_data <- data.frame(
  PC = 1:length(variance_prop),
  Variance = variance_prop,
  Cumulative = cumulative_var)

print(plot_data)

p <- ggplot(plot_data) +
  geom_line(aes(x = PC, y = Variance), color = "#00496FFF", linewidth = 1) +
  geom_point(aes(x = PC, y = Variance), color = "#00496FFF", size = 3) +
  geom_line(aes(x = PC, y = Cumulative), color = "#0F85A0FF", linetype = "dashed", linewidth = 1) +
  geom_point(aes(x = PC, y = Cumulative), color = "#0F85A0FF", size = 2) +
  geom_text(data = plot_data[1:5,], 
            aes(x = PC, y = Variance, 
                label = paste0(round(Variance*100, 1), "%")),
            nudge_x = 0.8, nudge_y = 0.02,
            size = 3.5) + 
  scale_y_continuous(
    name = "Proportion of explained variance",
    sec.axis = sec_axis(~., name = "Cumulative proportion", 
                        labels = function(x) paste0(round(x*100), "%"))) +
  scale_x_continuous(breaks = seq(0, 20, 5)) +
  labs(
    title = "Scree Plot from PCAdapt for K = 20",
    subtitle = paste("First 5 PCs explain", 
                     paste0(round(cumulative_var[5]*100, 1), "%"), 
                     "of total variance")) +
  theme_light() +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 12),
    axis.title.x = element_text(size = 11),
    axis.text = element_text(size = 10),
    axis.title.y = element_text(size = 11, color = "#00496FFF"),
    axis.title.y.right = element_text(size = 11, color = "#0F85A0FF"))

# add table
table_data <- plot_data[1:5, c("PC", "Variance", "Cumulative")]
table_data$Variance <- paste0(round(table_data$Variance*100, 2), "%")
table_data$Cumulative <- paste0(round(table_data$Cumulative*100, 2), "%")
names(table_data) <- c("PC", "Var%", "Cum%")

table_theme <- ttheme_minimal(
  core = list(fg_params = list(fontsize = 10)),
  colhead = list(fg_params = list(fontsize = 11, fontface = "bold")))

# convert table to grob
table_grob <- tableGrob(table_data, rows = NULL, theme = table_theme)

p_final <- p + annotation_custom(
  table_grob,
  xmin = 14, xmax = 20, 
  ymin = 0.2, ymax = 0.5)

p_final

# we have population names, so let's add
poplist <- X$ID_SiteDate
plot(pcadapt_result, option = "scores", pop = poplist)

################# running with K = 2 ######################
# k = 2 will match the lfmm2 results
result3 <- pcadapt(full_filename, K = 2) # run on the full

# check pca
plot(result3, option = "scores", pop = poplist) # pca still looks great

# summary
summary(result3) # p-values are stored in 'pvalues'

# look at hist of pvalues
hist(pcadapt_result$pvalues, xlab = "p-values", main = "Histogram of PCAdapt p-values", breaks = 50, col = "#ED8B00FF")
# the bin at 1 is high, but changing K to values from 2-6 does not resolve it. so it's fine

# qqplot
plot(result3, option = "qqplot") # looks fine

# outlier histogram
plot(result3, option = "stat.distribution")

# just check to make sure that the loadings are evenly distributed 
par(mfrow = c(1, 2))
for (i in 1:2)
  plot(result3$loadings[, i], pch = 19, cex = .3, ylab = paste0("Loadings PC", i))
# this is fine we just have a TON of SNPs

# make an inset for the statistics distribution to see it better
chi2_values <- result3$chi2.stat
stat_df <- data.frame(chi2 = chi2_values)

main_plot <- ggplot(stat_df, aes(x = chi2)) +
  geom_histogram(aes(y = ..density..), bins = 100, 
                 fill = "black", color = "black", alpha = 0.7) +
  # chi-square distribution curve with df = K
  stat_function(fun = function(x) dchisq(x, df = 2), 
                color = "steelblue", linewidth = 1) +
  xlim(0, 20) +
  labs(
    title = "Statistics distribution",
    x = expression(chi^2),
    y = "Density") +
  theme_light() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10))
main_plot

############# manhattan plot ######################
# manhattan plot
plot(result3, option = "manhattan") # ok nice, we have a base plot here

# extract p-values
pvals <- result3$pvalues
neglog10_pvals <- -log10(pvals)

# calculate Bonferroni threshold
bonferroni_threshold <- -log10(0.05 / length(pvals))

manhattan_data <- data.frame(
  SNP_index = 1:length(pvals),
  neglog10_pval = neglog10_pvals,
  significant = neglog10_pvals > bonferroni_threshold)

manhattan_plot <- ggplot(manhattan_data, aes(x = SNP_index, y = neglog10_pval)) +
  geom_point(aes(color = significant), size = 1, alpha = 0.7) +
  geom_hline(yintercept = bonferroni_threshold, color = "#DD4124FF", linewidth = 1) +
  geom_point(data = subset(manhattan_data, significant == TRUE), 
             shape = 21, size = 2, color = "black", fill = NA) +
  scale_color_manual(values = c("#00496FFF", "#0F85A0FF")) +
  labs(
    title = "Manhattan Plot of PCAdapt Results",
    x = "SNP Index",
    y = expression(-log[10](p-value))) +
  theme_bw() +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold"))


print(manhattan_plot)


# retrieve the top 15 outlier SNPs
top_15_indices <- order(pvals)[1:15]
# get the SNP names + positions
top_15_snps <- colnames(Y_filtered)[top_15_indices]

# get more info on the top 15 SNPs
top_15_info <- mut_matrix[mut_matrix$Affx.ID %in% top_15_snps, ]

write.csv(top_15_info, "/Users/madelineeppley/Desktop/cvi25files/top15_bonferroni_pcadapt_outliers_gulfvsatl_20250807.csv")


############## get outliers ########################
qval <- qvalue(result3$pvalues)$qvalues
alpha <- 0.01
outliers <- which(qval < alpha)
length(outliers) # 13535 SNPs with a more relaxed cutoff

# get the pc axes associated with the outliers 
# this can give us an indication about evolutionary pressure
snp_pc <- get.pc(result3, outliers)

padj <- p.adjust(result3$pvalues,method="bonferroni")
alphab <- 0.1
boutliers <- which(padj < alphab)
length(boutliers) # 6554 bonferroni SNPs with stringent cutoff
