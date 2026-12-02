#~########################~#
####### DADA2 BEGINS #######
#~########################~#

#Start by renaming the files in 16S to start with sample ID
# scripts to do this are in Renaming_16S_Plates-to-samplename.R


setwd("/projectnb/davieslab/allys/Panama2022/holobiont-data")

# install packages
#BiocManager::install("rlang")
library(rlang)
library(devtools)
#devtools::install_github("benjjneb/dada2")
#BiocManager::install("dada2", force = TRUE)
library(dada2); packageVersion("dada2")
#‘1.24.0’
library(ShortRead); packageVersion("ShortRead")
#‘1.56.1’
library(Biostrings); packageVersion("Biostrings")
#‘2.66.0’

library(tidyverse)
library(ShortRead)
library(phyloseq)
library(decontam)
library(RColorBrewer)
library(plotly)
library(vegan)
library(MCMC.OTU)
library(ggpubr)
library(microbiome)
library(Biostrings)
library(car)
library(lme4)
library(patchwork)
library(compositions)
library(dplyr)

sample_names <- read.csv("16S_metadata.csv", header=TRUE)

# path to samples
samples <- ("/projectnb/davieslab/allys/Panama2022/holobiont-data/all_16s")

fnFs <- sort(list.files(samples, pattern = "R1.fastq", full.names = TRUE))
fnRs <- sort(list.files(samples, pattern = "R2.fastq", full.names = TRUE))

get.sample.name <- function(fname) strsplit(basename(fname), "_")[[1]][1]
sample.names <- unname(sapply(fnFs, get.sample.name))
head(sample.names)

#### Check For Primers ####
FWD <- "GTGYCAGCMGCCGCGGTAA"  
REV <- "GGACTACNVGGGTWTCTAAT"

allOrients <- function(primer) {
  # Create all orientations of the input sequence
  require(Biostrings)
  dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather than character vectors
  orients <- c(Forward = dna, Complement = complement(dna), Reverse = reverse(dna),
               RevComp = reverseComplement(dna))
  return(sapply(orients, toString))  # Convert back to character vector
}
FWD.orients <- allOrients(FWD)
REV.orients <- allOrients(REV)
FWD.orients
REV.orients

fnFs.filtN <- file.path(samples, "filtN", basename(fnFs)) # Put N-filterd files in filtN/ subdirectory
fnRs.filtN <- file.path(samples, "filtN", basename(fnRs))
filterAndTrim(fnFs, fnFs.filtN, fnRs, fnRs.filtN, maxN = 0, multithread = TRUE)

primerHits <- function(primer, fn) {
  # Counts number of reads in which the primer is found
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}


# Convert primers to DNAString objects
FWD.orients <- lapply(FWD.orients, function(seq) {
  tryCatch({
    DNAString(seq)
  }, error = function(e) {
    cat("Error converting FWD sequence:", seq, "\n", e$message, "\n")
    NULL
  })
})

REV.orients <- lapply(REV.orients, function(seq) {
  tryCatch({
    DNAString(seq)
  }, error = function(e) {
    cat("Error converting REV sequence:", seq, "\n", e$message, "\n")
    NULL
  })
})

# Remove any NULL values resulting from conversion errors
FWD.orients <- Filter(Negate(is.null), FWD.orients)
REV.orients <- Filter(Negate(is.null), REV.orients)

primerHits <- function(primer, fn) {
  cat("Primer:", as.character(primer), "\n")  # Print the primer sequence
  # Your existing code for primerHits here
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}
# Run the sapply function with debugging
result <- rbind(
  FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs.filtN[[9]]),
  FWD.ReverseReads = sapply(FWD.orients, primerHits, fn = fnRs.filtN[[9]]),
  REV.ForwardReads = sapply(REV.orients, primerHits, fn = fnFs.filtN[[9]]),
  REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs.filtN[[9]])
)
result
#                  Forward Reverse RevComp
#FWD.ForwardReads       0       0       0
#FWD.ReverseReads       0       0      52
#REV.ForwardReads       0       0       0
#REV.ReverseReads       0       0       0
#this is expected because we did primer trimming with cutadapt previously

#### Visualizing Raw Data ####

#First, lets look at quality profile of R1 reads
plotQualityProfile(fnFs.filtN[c(1,2,3,4)])
plotQualityProfile(fnFs.filtN[c(50,51,52,53)])
#Then look at quality profile of R2 reads
plotQualityProfile(fnRs.filtN[c(1,2,3,4)])
plotQualityProfile(fnRs.filtN[c(50,51,52,53)])

#### Filter Data ####
# Make directory and filenames for the filtered fastqs
filt_path <- file.path(samples, "trimmed")
if(!file_test("-d", filt_path)) dir.create(filt_path)
filtFs <- file.path(filt_path, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sample.names, "_R_filt.fastq.gz"))


#changing a bit from default settings - maxEE=1 (1 max expected error, more conservative), truncating length at 200 bp for both forward & reverse [leaves ~50bp overlap], add "trimleft" to cut off primers [18 for forward, 20 for reverse]
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen=c(175,175), #leaves ~50bp overlap
                     maxN=0, #DADA does not allow Ns
                     maxEE=c(1,1), #allow 1 expected errors, where EE = sum(10^(-Q/10)); more conservative, model converges
                     truncQ=2,
                     #trimLeft=c(18,20) #N nucleotides to remove from the start of each read if you haven't already trimmed primers
                     rm.phix=TRUE, #remove reads matching phiX genome
                     matchIDs=TRUE, #enforce matching between id-line sequence identifiers of F and R reads
                     compress=TRUE, multithread=TRUE) # On Windows set multithread=FALSE

head(out)
tail(out)
write.csv(out, "/projectnb/davieslab/allys/Panama2022/holobiont-data/trim_statistics.csv", row.names = TRUE)




#### Check Error Rates ####
setDadaOpt(MAX_CONSIST=30) #increase number of cycles to allow convergence
errF <- learnErrors(filtFs, multithread=TRUE)
#100552550 total bases in 574586 reads from 35 samples will be used for learning the error rates.
errR <- learnErrors(filtRs, multithread=TRUE)
#100552550 total bases in 574586 reads from 35 samples will be used for learning the error rates.

#sanity check: visualize estimated error rates
#error rates should decline with increasing qual score
#red line is based on definition of quality score alone
#black line is estimated error rate after convergence
#dots are observed error rate for each quality score

plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)


#### Dereplicate reads ####
#Dereplication combines all identical sequencing reads into “unique sequences” with a corresponding “abundance”: the number of reads with that unique sequence.
#Dereplication substantially reduces computation time by eliminating redundant comparisons.
#DADA2 retains a summary of the quality information associated with each unique sequence. The consensus quality profile of a unique sequence is the average of the positional qualities from the dereplicated reads. These quality profiles inform the error model of the subsequent denoising step, significantly increasing DADA2’s accuracy.
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)

# Name the derep-class objects by the sample names
names(derepFs) <- sample.names
names(derepRs) <- sample.names

#### Infer Sequence Variants ####
dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, multithread=TRUE)
#saved this output in dada_seq_var.txt

#now, look at the dada class objects by sample
#will tell how many 'real' variants in unique input seqs
#By default, the dada function processes each sample independently, but pooled processing is available with pool=TRUE and that may give better results for low sampling depths at the cost of increased computation time. See our discussion about pooling samples for sample inference.

dadaFs[[1]]
#dada-class: object describing DADA2 denoising results
#138 sequence variants were inferred from 3144 input unique sequences.
#Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

dadaRs[[1]]
#dada-class: object describing DADA2 denoising results
#134 sequence variants were inferred from 3347 input unique sequences.
#Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16


#### Merge paired reads ####
#To further cull spurious sequence variants
#Merge the denoised forward and reverse reads
#Paired reads that do not exactly overlap are removed

mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)

# Inspect the merger data.frame from the first sample
head(mergers[[1]])

summary((mergers[[1]]))

#We now have a data.frame for each sample with the merged $sequence, its $abundance, and the indices of the merged $forward and $reverse denoised sequences. Paired reads that did not exactly overlap were removed by mergePairs.
#saveRDS(mergers, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_mergers.rds")
#write.csv(mergers, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_mergers.csv")


#### Construct sequence table ####
#a higher-resolution version of the “OTU table” produced by classical methods
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
#[1]    242 14027


# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
plot(table(nchar(getSequences(seqtab)))) #real variants appear to be right in that 251-256 window

#The sequence table is a matrix with rows corresponding to (and named by) the samples, and
#columns corresponding to (and named by) the sequence variants.
#Sequences that are much longer or shorter than expected may be the result of non-specific priming, and may be worth removing

# trying to figure out what these two peaks are, make seq tables of both peaks
seqtab2 <- seqtab[,nchar(colnames(seqtab)) %in% seq(251,256)] #again, being fairly conservative wrt length


#### Remove chimeras ####
#The core dada method removes substitution and indel errors, but chimeras remain.
#Fortunately, the accuracy of the sequences after denoising makes identifying chimeras easier
#than it is when dealing with fuzzy OTUs: all sequences which can be exactly reconstructed as
#a bimera (two-parent chimera) from more abundant sequences.
seqtab.nochim <- removeBimeraDenovo(seqtab2, method="consensus", multithread=TRUE, verbose=TRUE)
#Identified 422 bimeras out of 13859 input sequences.
dim(seqtab.nochim)
# 242 13437


#The fraction of chimeras varies based on factors including experimental procedures and sample complexity,
#but can be substantial.
sum(seqtab.nochim)/sum(seqtab2)
#0.9959477


saveRDS(seqtab.nochim, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_all_seqtab.nochim.rds")
write.csv(seqtab.nochim, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_all_seqtab.nochim.csv")

#### Track Read Stats ####
# note that because I created the trimmed files on the cluster, I can't make this file here. But the older version is still relevant (just has the lineage 3 individuals included)
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(mergers, getN), rowSums(seqtab2), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoised", "merged", "tabled", "nonchim")
rownames(track) <- sample.names
track
tail(track)

write.csv(track,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_readstats.csv",row.names=TRUE,quote=FALSE)

seqtab.nochim <- readRDS("16s_all_seqtab.nochim.rds")

#### Assign Taxonomy ####
# downloaded most recent silva files from here: https://zenodo.org/record/4587955#.Yd8ZRxPMJmo
taxa <- assignTaxonomy(seqtab.nochim,"/projectnb/davieslab/allys/Panama2022/holobiont-data/SILVA_files/silva_nr99_v138.1_train_set.fa.gz",tryRC=TRUE)
unname(head(taxa))
taxa.plus <- addSpecies(taxa, "/projectnb/davieslab/allys/Panama2022/holobiont-data/SILVA_files/silva_species_assignment_v138.1.fa.gz",tryRC=TRUE,verbose=TRUE)
#354 out of 13414 were assigned to the species level.
#Of which 310 had genera consistent with the input table

#Save progress so far
saveRDS(taxa.plus, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_taxaplus.rds")
saveRDS(taxa, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_taxa.rds")
write.csv(taxa.plus, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/mr16s_taxaplus.csv")
write.csv(taxa, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/mr16s_taxa.csv")

#### Read in All Files & Libraries ####
setwd("/projectnb/davieslab/allys/Panama2022/holobiont-data")

# install packages
#BiocManager::install("rlang")
library(rlang)
library(devtools)
#devtools::install_github("benjjneb/dada2")
#BiocManager::install("dada2", force = TRUE)
library(dada2); packageVersion("dada2")
#‘1.24.0’
library(ShortRead); packageVersion("ShortRead")
#‘1.56.1’
library(Biostrings); packageVersion("Biostrings")
#‘2.66.0’

#BiocManager::install("phyloseq", force=TRUE)
library(phyloseq)
library(tidyverse)
library(ShortRead)
library(decontam)

library(RColorBrewer)
library(plotly)
library(vegan)
#BiocManager::install("MCMC.OTU")
library(MCMC.OTU)
#BiocManager::install("tidyr", version = "1.3.0", force = TRUE)
library(tidyr)
library(ggpubr)
#BiocManager::install("microbiome")
library(microbiome)
library(Biostrings)
library(car)
library(lme4)
library(patchwork)
library(compositions)

#taxonomy files
seqtab.nochim <- readRDS("/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_all_seqtab.nochim.rds")
taxa <- readRDS("/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_taxa.rds")
taxa.plus <- readRDS("/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_taxaplus.rds")

# Remove leading and trailing spaces from row names
rownames(seqtab.nochim) <- trimws(rownames(seqtab.nochim))
print(rownames(seqtab.nochim))


#### Pass to Phyloseq ####
#read in and filter sample metadata to only include lineage assigned sids
i2p=read.table("Site_Lineage_Depth.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) 
i2p = i2p %>%
  select(SampleID, lineage, Site, Depth_m)
i2p$Actual_depth = as.numeric(i2p$Depth_m)
i2p$sample_name = as.character(i2p$SampleID)

#remove sample_names that are not unique
i2p = i2p %>%
  distinct(sample_name, .keep_all = TRUE)
#remove samples where site is NA
i2p = i2p %>%
  filter(!is.na(Site)) %>%
  filter(!is.na(lineage)) %>%
  filter(!is.na(Actual_depth))

samdf = i2p
dim(samdf)
head(samdf)

# remove NC's from the dataframe
samdf_all = samdf
samdf_all$lineage = as.factor(samdf_all$lineage)
rownames(samdf_all) <- samdf_all$SampleID
head(samdf_all)  


# Construct phyloseq object (straightforward from dada2 outputs)
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE),
               sample_data(samdf_all),
               tax_table(taxa))

ps
#phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 13414 taxa and 121 samples ]
#sample_data() Sample Data:       [ 121 samples by 4 sample variables ]
#tax_table()   Taxonomy Table:    [ 13414 taxa by 6 taxonomic ranks ]


#### First broad Look @ Data ####
ps_glom <- tax_glom(ps, "Phylum")
plot_bar(ps_glom, x="SampleID", fill="Phylum")+
  theme(legend.position="none")

#phyloseq object with shorter names
ids <- paste0("sq", seq(1, length(colnames(seqtab.nochim))))

#making output fasta file for lulu step & maybe other things
library(dada2)
path='/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_all.fasta'
uniquesToFasta(seqtab.nochim, path, mode = "w", width = 20000) #width allows the sequence to be written as a single continuous line (or up to 20,000 characters per line), rather than being wrapped for each sequence

colnames(seqtab.nochim)<-ids
taxa2 <- cbind(taxa, rownames(taxa)) #retaining raw sequence info before renaming
rownames(taxa2)<-ids

#phyloseq object with new taxa ids
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE),
               sample_data(samdf_all),
               tax_table(taxa2))

ps
#phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 13414 taxa and 121 samples ]
#sample_data() Sample Data:       [ 121 samples by 4 sample variables ]
#tax_table()   Taxonomy Table:    [ 13414 taxa by 7 taxonomic ranks ]

save(taxa2,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/taxa2.Rdata")
save(taxa,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/taxa.Rdata")


#### Remove mitochondria, chloroplasts, & non-bacteria ####
ps.mito <- subset_taxa(ps, (Family=="Mitochondria"))
ps.mito #216 taxa and 121 samples
ps.chlor <- subset_taxa(ps, (Order=="Chloroplast"))
ps.chlor #570 taxa and 121 samples
ps.notbact <- subset_taxa(ps, (Kingdom!="Bacteria") | is.na(Kingdom))
ps.notbact #247 taxa and 121 samples

ps.nomito <- subset_taxa(ps, (Family!="Mitochondria") | is.na(Family))
ps.nomito #13198 taxa and 121 samples 
ps.nochlor <- subset_taxa(ps.nomito, (Order!="Chloroplast") | is.na(Order))
ps.nochlor #12628 taxa and 121 samples 
ps.clean <- subset_taxa(ps.nochlor, (Kingdom=="Bacteria"))
ps.clean #12381 taxa and 121 samples

#just archaea
ps.arch <- subset_taxa(ps.nomito, (Kingdom=="Archaea"))
ps.arch #243 taxa and 121 samples 

#### Identifying Contamination ####
# using negative control from prestress sequencing to remove contamination in all samples
#install.packages("decontam")
library(decontam)
library(ggplot2)

df <- as.data.frame(sample_data(ps.clean)) # Put sample_data into a ggplot-friendly data.frame
df$LibrarySize <- sample_sums(ps.clean)
df <- df[order(df$LibrarySize),]
df$Index <- seq(nrow(df))
ggplot(data=df, aes(x=Index, y=LibrarySize, color=lineage)) + geom_point()
sample_data(ps.clean)$is.neg <- sample_data(ps.clean)$lineage == "0"
contamdf.prev <- isContaminant(ps.clean, neg="is.neg",threshold=0.5)
table(contamdf.prev$contaminant)
#FALSE  TRUE 
#12377     4 

# Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps.clean, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$lineage == "0", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$lineage == "0", ps.pa)
# Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev$contaminant)
ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

#remove from ps.clean:
ps.clean <- prune_taxa(!contamdf.prev$contaminant,ps.clean)
#also remove negative controls, don't need them anymore I think
ps.cleaner <- subset_samples(ps.clean,(lineage!="0"))

saveRDS(ps.cleaner, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_noNC.rds")
save(ps.cleaner, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/16s_noNC.Rdata")

###############################################################################
######################### DID NOT DO THIS STEP ################################
###############################################################################
#### Blast ASVs to NCBI ####
# to see if any eukaryotes got through
#Running blast on BU SCC to make organism match files for my 16s data
#used 'tve16s_t0.fasta' made above
# ---
#!/bin/bash -l
#$ -l h_rt=24:00:00
#$ -P coral
#$ -cwd # start job in submission directory
#$ -N blastIT # job name, anything you want
#$ -M jpdaanoy@bu.edu
#$ -m be

#module load blast+

#blastn -query 16s_all.fasta -db nt -outfmt "6 std staxids sskingdoms" -evalue 1e-5 -max_target_seqs 5 -out 2022_taxids.out -remote


## submit job
#qsub -l h_rt=48:00:00 -l mem_per_core=16G -pe omp 28 blast-euk

# takes a very long time 

#module load miniconda
#conda activate taxonkit

#awk -F " " '{print $13}' 2022_taxids.out > ids
#taxonkit lineage ids > ids_tax
#cut -f1 2022_taxids.out > ids_seq; paste ids_seq ids_tax > ids_seq_tax
#grep "Eukaryota" ids_seq_tax | cut -f1 | sort | uniq > euk_contam_asvs.csv
##---

##transferring euk.contam.asvs to back here
##remove from ps.cleaner
##should be 22 to remove
euks <- read.csv("euk_contam_asvs.csv",header=FALSE)
euks_names <- euks$V1
load("16s_noNC.Rdata")
load("taxa2.Rdata")
load("taxa.Rdata")
alltaxa <- taxa_names(ps.cleaner)
keepers <- alltaxa[(!alltaxa %in% euks_names)] #doesn't look like any were removed
ps.cleanest <- prune_taxa(keepers, ps.cleaner)
ps.cleanest
#591 taxa and 10 samples
###############################################################################
######################### CONTINUE FROM HERE ##################################
###############################################################################

load("16s_noNC.Rdata") 
load("taxa2.Rdata")
load("taxa.Rdata")

ps.cleanest <- ps.cleaner #change the name of ps.cleaner since i skipped euk decontamination

seqtab.cleanest <- data.frame(otu_table(ps.cleaner))
#write.csv(seqtab.cleanest,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/2022_16s_seqtab.rev.cleanest.csv")

##save cleaned phyloseq object
#saveRDS(ps.cleanest,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.cleanest.all.rds")

#### Decontaminated (Euk contamination removed) files ####
ps.cleanest = readRDS("phyloseq.cleanest.all.rds")
seqtab.cleanest <- data.frame(ps.cleanest@otu_table)
samdf.cleanest <- data.frame(ps.cleanest@sam_data)

#### rarefy decontaminated data #####
library(vegan)

# more info on rarefying: https://micca.readthedocs.io/en/latest/phyloseq.html
# plot rarefaction curve
rarecurve(seqtab.cleanest,step=100,label=TRUE) #after removing contaminants

# Plot reads per sample - all separately for the two timepoints
df = data.frame(ASVs=rowSums(otu_table(ps.cleanest)>0), reads=sample_sums(ps.cleanest), sample_data(ps.cleanest))

ggplot(df, aes(x=reads)) +
  geom_histogram(bins=50, color='black', fill='grey') +
  theme_bw() +
  geom_vline(xintercept=1000, color= "red", linetype='dashed') +
  labs(title="Histogram: Reads per Sample") + xlab("Read Count") + ylab("Sample Count")

total <- rowSums(seqtab.cleanest)

min(total)
subset(total, total <1000)

row.names.remove <- names(subset(total, total <1000)) # only losing 2 samples (39 & 66)
row.names.remove
seqtab.less <- seqtab.cleanest[!(row.names(seqtab.cleanest) %in% row.names.remove),]

samdf.rare <- samdf.cleanest[!(row.names(samdf.cleanest) %in% row.names.remove),]

# rarefy to 1000 reads per sample
seqtab.rare <- rrarefy(seqtab.less,sample=1000)
rarecurve(seqtab.rare,step=50,label=TRUE)


#phyloseq object but rarefied
ps.rare <- phyloseq(otu_table(seqtab.rare, taxa_are_rows=FALSE),
                    sample_data(samdf.rare),
                    tax_table(taxa2))
ps.rare
#phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 12377 taxa and 105 samples ]
#sample_data() Sample Data:       [ 105 samples by 5 sample variables ]
#tax_table()   Taxonomy Table:    [ 12377 taxa by 7 taxonomic ranks ]

#removing missing taxa - lost after rarefying
ps.rare <- prune_taxa(taxa_sums(ps.rare) > 0, ps.rare)
ps.rare #5626 taxa and 146 samples

seqtab.rare <- data.frame(otu_table(ps.rare))

#saving
saveRDS(ps.rare,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.rarefied.rds")
#save as csv file
write.csv(seqtab.rare, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/2022_16s_seqtab.rev.cleanest.rare_1k")

### data files - decontaminated, rarefied ####

ps.rare.1k = readRDS("/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.rarefied.rds")
seqtab.rare.1k <- data.frame(ps.rare.1k@otu_table)
samdf.rare.1k <- data.frame(ps.rare.1k@sam_data)


ps.rare <- phyloseq(otu_table(seqtab.rare.1k, taxa_are_rows=FALSE),
                    sample_data(samdf.rare.1k),
                    tax_table(taxa2))
ps.rare # 5626 taxa and 146 samples

#### trim underrepresented otus ####
# don't use rarefied data for this
#install.packages("MCMC.OTU")
library(MCMC.OTU)
library(phyloseq)
#formatting the table for mcmc.otu - requires one first column that's 1 through whatever
#& has "X" as column name
nums <- 1:nrow(seqtab.cleanest)
samples <- rownames(seqtab.cleanest)


int <- cbind(sample = 0, seqtab.cleanest)
seq.formcmc <- cbind(X = 0, int)

seq.formcmc$X <- nums
seq.formcmc$sample <- samples

seq.trim.allinfo <- purgeOutliers(seq.formcmc,count.columns=3:12383,sampleZcut=-2.5,otu.cut=0.0001,zero.cut=0.02)
# sampleZcut = -2.5 filters out samples with total counts that fall below a Z-score of -2.5
# otu.cut = 0.0001 sets a minimum relative abundance threshold. Any OTUs that occur at a frequency below 0.0001 across the dataset are removed.
# zero.cut = 0.02 removes OTUs that appear in less than 2% of the samples
#[1] "samples with counts below z-score -2.5 :"
##[1] "zscores:"
#[1] "OTUs passing frequency cutoff  1e-04 : 828"
#[1] "OTUs with counts in 0.02 of samples:"
#FALSE  TRUE 
#499   329(retained)  

#remove sample info
seq.trim <- seq.trim.allinfo[,3:374]
write.csv(seq.trim,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/2022_16s_seqtab.rev.cleanest.trim.csv")


#remake phyloseq objects
ps.trim <- phyloseq(otu_table(seq.trim, taxa_are_rows=FALSE),
                    sample_data(samdf.cleanest),
                    tax_table(taxa2))
ps.trim #372 taxa and 148 samples

saveRDS(ps.trim,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.cleanest.trim.rds")


#### rarefy trimmed data #####
library(vegan)

ps.trim = readRDS("/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.cleanest.trim.rds")
seqtab.trim <- data.frame(ps.trim@otu_table)
samdf.trim <- data.frame(ps.trim@sam_data)


# plot rarefaction curve
rarecurve(seqtab.trim,step=100,label=TRUE)


# establish samples to remove
total <- rowSums(seqtab.trim)

min(total)
subset(total, total <900)
#Sample : 39  66 186 
#Count: 500   0 337  

# lose 5 samples at 1000 seqs, including the two that were removed before (39, 66, 186, 124, 151, 229)
# adjusted to 900 to keep these last 3
# Justification for 1000 seq cut-off for rarefying: https://www.nature.com/articles/s41467-018-07275-x

row.names.remove <- names(subset(total, total <900)) 
row.names.remove
seqtab.less <- seqtab.trim[!(row.names(seqtab.trim) %in% row.names.remove),]

samdf.rare <- samdf.trim[!(row.names(samdf.trim) %in% row.names.remove), ]
# rarefy to 900 reads per sample
seqtab.rare <- rrarefy(seqtab.less,sample=900)
rarecurve(seqtab.rare,step=50,label=TRUE)

#phyloseq object but rarefied
ps.trim.rare <- phyloseq(otu_table(seqtab.rare, taxa_are_rows=FALSE),
                         sample_data(samdf.rare),
                         tax_table(taxa2))
ps.trim.rare #372 taxa and 145 samples

#removing missing taxa - lost after rarefying
ps.trim.rare <- prune_taxa(taxa_sums(ps.trim.rare) > 0, ps.trim.rare)
ps.trim.rare #372 taxa and 145 samples

seqtab.trim.rare <- data.frame(otu_table(ps.trim.rare))

#saving
saveRDS(ps.trim.rare,file="/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.trim.rarefied.1k.rds")

write.csv(seqtab.rare, file="/projectnb/davieslab/allys/Panama2022/holobiont-data/2022_16s_seqtab.rev.cleanest.rare_1k")

### data files - decontaminated, trimmed, rarefied ####
ps.trim.rare.1k = readRDS("/projectnb/davieslab/allys/Panama2022/holobiont-data/phyloseq.trim.rarefied.1k.rds")
seqtab.trim.rare.1k <- data.frame(ps.trim.rare.1k@otu_table)
samdf.trim.rare.1k <- data.frame(ps.trim.rare.1k@sam_data)


load("taxa2.Rdata")

ps.trim.rare <- phyloseq(otu_table(seqtab.trim.rare.1k, taxa_are_rows=FALSE),
                         sample_data(samdf.trim.rare.1k),
                         tax_table(taxa2))
ps.trim.rare # 372 taxa and 145 samples


################
#### Part 2 ####
################

library(ggplot2)
library(cowplot)
library(phyloseq)
library(car)
library(ggpubr)
library(vegan)
library(dada2)
library(tidyverse)
library(multcompView)
library(emmeans)
library(lme4)

setwd("/projectnb/davieslab/allys/Panama2022/holobiont-data")
load("taxa2.Rdata")


#### Make phyloseq objects ####
#cleaned, rarefied, UNTRIMMED files:
ps.rare.1k = readRDS("phyloseq.rarefied.rds")
seqtab.rare.1k <- data.frame(ps.rare.1k@otu_table)
samdf.rare.1k <- data.frame(ps.rare.1k@sam_data)


ps.rare <- phyloseq(otu_table(seqtab.rare.1k, taxa_are_rows=FALSE), 
                    sample_data(samdf.rare.1k), 
                    tax_table(taxa2))
ps.rare 
# 5658 taxa and 146 samples

save(ps.rare,file="ps.rare.Rdata")

#cleaned, unrarefied files:
ps.clean = readRDS("phyloseq.cleanest.all.rds")
seqtab.clean <- data.frame(ps.clean@otu_table)
samdf.clean <- data.frame(ps.clean@sam_data)

ps.clean <- phyloseq(otu_table(seqtab.clean, taxa_are_rows=FALSE), 
                     sample_data(samdf.clean), 
                     tax_table(taxa2))
ps.clean  #12381 taxa and 148 samples


save(ps.clean,file="ps.clean.Rdata")

##TRIMMED VERSIONS:
# trimmed, cleaned, and rarefied
ps.trim.rare = readRDS("phyloseq.trim.rarefied.1k.rds")
seqtab.trim.rare <- data.frame(ps.trim.rare@otu_table)
samdf.trim.rare <- data.frame(ps.trim.rare@sam_data)

ps.trim.rare <- phyloseq(otu_table(seqtab.trim.rare, taxa_are_rows=FALSE), 
                         sample_data(samdf.trim.rare), 
                         tax_table(taxa2))
ps.trim.rare # 372 taxa and 145 samples

save(ps.trim.rare,file="ps.trim.rare.Rdata")

# just trimmed
ps.trim = readRDS("phyloseq.cleanest.trim.rds")
seqtab.trim <- data.frame(ps.trim@otu_table)
samdf.trim <- data.frame(ps.trim@sam_data)

ps.trim <- phyloseq(otu_table(seqtab.trim, taxa_are_rows=FALSE), 
                    sample_data(samdf.trim), 
                    tax_table(taxa2))
ps.trim # 372 taxa and 148 samples 

save(ps.trim,file="ps.trim.Rdata")

ps.trim #372 taxa and 148 samples --- decontaminated and trimmed for rare otu's
ps.trim.rare #372 taxa and 145 samples --- ps.trim + rarification 
ps.rare #5658 taxa and 146 samples --- only rarified, not trimmed
ps.clean # 12381 taxa and 148 samples --- no trimming or rarification, only decontamination

#### Generate diversity metrics ####
# Diversity
##[Notes from phyloseq author](https://rdrr.io/bioc/phyloseq/man/estimate_richness.html)
#Visualize alpha-diversity - Should be done on raw, untrimmed dataset
df <- data.frame(estimate_richness(ps.clean, split=TRUE, measures=c("Shannon","InvSimpson","Observed")))
samdf.cleanest <- data.frame(ps.clean@sam_data)

df$SampleID <- rownames(samdf.cleanest)
df.div <- merge(df,samdf.cleanest,by="SampleID") #add sample data


#shannon diversity divided by species richness
df.div$even <- df.div$Shannon/(log(df.div$Observed))

str(df.div)
df.div$lineage = as.factor(df.div$lineage)


#Add host Heterozygosity data
het <- read.csv("heterozygosity.csv", header = TRUE)
head(het)

#split sampleID into site, depth, and sample name
het <- het %>%
  separate(X, into = c("SampleID", "Site", "lineage"), sep = "_") %>%
  #mutate(lineage = as.numeric(lineage)) %>%
  #mutate(Site = as.character(Site)) %>%
  mutate(SampleID = as.character(SampleID))
# only keep sampleID and sfs
het <- het %>%
  select(SampleID, sfs)



#merge with diversity metrics
diversity_het <- left_join(df.div, het, by = "SampleID")
head(diversity_het)

diversity_het <- na.omit(diversity_het) #remove NA's
diversity_het <- diversity_het %>%
  filter(!is.na(InvSimpson), 
         !is.infinite(InvSimpson),
         is.finite(InvSimpson))

#overall correlations
cor_results <- data.frame(
  Metric = c("Shannon", "InvSimpson", "even", "Observed"),
  Correlation = c(
    cor(diversity_het$sfs, diversity_het$Shannon, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$InvSimpson, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$even, use = "complete.obs"),
    cor(diversity_het$sfs, diversity_het$Observed, use = "complete.obs")
  ),
  P_value = c(
    cor.test(diversity_het$sfs, diversity_het$Shannon)$p.value,
    cor.test(diversity_het$sfs, diversity_het$InvSimpson)$p.value,
    cor.test(diversity_het$sfs, diversity_het$even)$p.value,
    cor.test(diversity_het$sfs, diversity_het$Observed)$p.value
  )
)

print(cor_results)

#correlations by lineage
lineages <- unique(diversity_het$lineage)
cor_by_lineage <- lapply(lineages, function(lin) {
  subset_data <- diversity_het %>% filter(lineage == lin)
  
  data.frame(
    Lineage = lin,
    N_samples = nrow(subset_data),
    even_cor = cor(subset_data$sfs, subset_data$even, use = "complete.obs"),
    even_p = cor.test(subset_data$sfs, subset_data$even)$p.value,
    Shannon_cor = cor(subset_data$sfs, subset_data$Shannon, use = "complete.obs"),
    Shannon_p = cor.test(subset_data$sfs, subset_data$Shannon)$p.value,
    Observed_cor = cor(subset_data$sfs, subset_data$Observed, use = "complete.obs"),
    Observed_p = cor.test(subset_data$sfs, subset_data$Observed)$p.value
  )
}) %>% bind_rows()

print(cor_by_lineage)


# try lm
model_shannon <- lm(Shannon ~ sfs * factor(lineage), data = diversity_het)
summary(model_shannon)

model_even <- lm(even ~ sfs * factor(lineage), data = diversity_het)
summary(model_even)

model_observed <- lm(Observed ~ sfs * factor(lineage), data = diversity_het)
summary(model_observed)

# Overall correlation
p1 <- ggplot(diversity_het, aes(x = sfs, y = even)) +
  geom_point(size = 2, alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  labs(title = "Overall Correlation (r=0.233, p=0.005)", y = "Evenness") +
  theme_minimal()

# by lineage
p2 <- ggplot(diversity_het, aes(x = sfs, y = even, color = factor(lineage))) +
  geom_point(size = 2, alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2) +
  facet_wrap(~lineage) +
  labs(title = "Correlations by Lineage", y = "Evenness", color = "Lineage") +
  theme_minimal()

gridExtra::grid.arrange(p1, p2, ncol = 2)


#### shannon lineage ####
## Alpha metrics {.tabset}

#Looking at everything individually, more of a synthesis below
#Alpha diversity is within-sample diversity. Beta diversity, on the other hand, is a measure of similarity #or dissimilarity between populations/groups. 

### Shannon
#Shannon diversity estimates species diversity, considers number of species (richness) #and their relative #abundance (evenness)
colvec<- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")


shan <- ggplot(df.div, aes(x = lineage, y = Shannon, fill = lineage, group = lineage)) +
  geom_jitter(aes(color = lineage, shape = Site),
              size = 1,
              width = 0.15,
              alpha = 0.3) +
  stat_summary(fun = mean,
               geom = "point",
               size = 2.2,
               shape = 21,
               stroke = 0.5,
               color = "black",
               aes(color = lineage)) +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               width = 0,
               color = "black",
               size = 0.5) +
  scale_fill_manual(values = colvec) +
  scale_color_manual(values = colvec) +
  xlab("Lineage") +
  ylab("Shannon index") +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size = 7),
        axis.text.y = element_text(size = 7, color = "black"),
        axis.title.x = element_text(size = 7),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "NONE")
shan
ggsave(shan, filename = "shan.pdf", width=1.5, height=2, units=c("in"), useDingbats=FALSE)

#add stats to figure
aov1 <- aov(Shannon~Depth_m+lineage+Site+lineage:Site,data=df.div)
summary(aov1)
#depth not significant, so removing from anova
aov1 <- aov(Shannon~lineage+Site,data=df.div)
summary(aov1)
tukey <- TukeyHSD(aov1)

tukey_letters <- multcompLetters4(aov1, tukey)
letters_df <- as.data.frame.list(tukey_letters$lineage)
letters_df$Site <- rownames(letters_df)
colnames(letters_df)[1] <- "Letters"


#Shannon stats
shapiro.test(df.div$Shannon) # not normal
leveneTest(df.div$Shannon~lineage,data=df.div) #fine

a.div <- aov(Shannon~Depth_m+lineage+Site+lineage:Site,data=df.div)
summary(a.div) 
a.div <- aov(Shannon~lineage+Site+lineage:Site,data=df.div)
summary(a.div)
            
TukeyHSD(a.div)



#### Simpson index ####

### Simpson
#Simpson index considered more of a dominance index, accounts for proportion of species in a sample.
simp <- ggplot(df.div, aes(x = lineage, y = InvSimpson, fill = lineage, group = lineage)) +
  geom_jitter(aes(color = lineage, shape = Site),
              size = 1,
              width = 0.15,
              alpha = 0.3) +
  stat_summary(fun = mean,
               geom = "point",
               size = 2.2,
               shape = 21,
               stroke = 0.5,
               color = "black",
               aes(color = lineage)) +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               width = 0,
               color = "black",
               size = 0.5) +
  scale_fill_manual(values = colvec) +
  scale_color_manual(values = colvec) +
  xlab("Lineage") +
  ylab("Inverse Simpson index") +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size = 7),
        axis.text.y = element_text(size = 7, color = "black"),
        axis.title.x = element_text(size = 7),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "NONE")
simp
ggsave(simp, filename = "simp.pdf", width=1.5, height=2, units=c("in"), useDingbats=FALSE)


#simpson
df.div <- df.div[!is.infinite(df.div$InvSimpson), ]
shapiro.test(df.div$InvSimpson) #not normal
leveneTest(df.div$InvSimpson~lineage,data=df.div) #fine

a.div <- aov(InvSimpson~lineage+Site+lineage:Site,data=df.div)
summary(a.div) 
#            Df Sum Sq Mean Sq F value   Pr(>F)    
#lineage      2   1269   634.6   1.781  0.174
#Residuals   103  36704   356.3                
TukeyHSD(a.div)


#### Richness ####
rich <- ggplot(df.div, aes(x = lineage, y = Observed, fill = lineage, group = lineage)) +
  geom_jitter(aes(color = lineage, shape = Site),
              size = 1,
              width = 0.15,
              alpha = 0.3) +
  stat_summary(fun = mean,
               geom = "point",
               size = 2.2,
               shape = 21,
               stroke = 0.5,
               color = "black",
               aes(color = lineage)) +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               width = 0,
               color = "black",
               size = 0.5) +
  scale_fill_manual(values = colvec) +
  scale_color_manual(values = colvec) +
  xlab("Lineage") +
  ylab("ASV richness") +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size = 7),
        axis.text.y = element_text(size = 7, color = "black"),
        axis.title.x = element_text(size = 7),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "NONE")
rich
ggsave(rich, filename = "rich.pdf", width=1.5, height=2, units=c("in"), useDingbats=FALSE)


#otu richness
shapiro.test(df.div$Observed) # not normal
leveneTest(df.div$Observed~lineage,data=df.div) #fine

a.div <- aov(Observed~lineage+Site+lineage:Site,data=df.div)
summary(a.div) 
#            Df Sum Sq Mean Sq F value   Pr(>F)    
#lineage      2  37675   18837   3.307 0.0406 *
#Residuals   103 586719    5696                    


even <- ggplot(df.div, aes(x = lineage, y = even, fill = lineage, group = lineage)) +
  geom_jitter(aes(color = lineage, shape = Site),
              size = 1,
              width = 0.15,
              alpha = 0.3) +
  stat_summary(fun = mean,
               geom = "point",
               size = 2.2,
               shape = 21,
               stroke = 0.5,
               color = "black",
               aes(color = lineage)) +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               width = 0,
               color = "black",
               size = 0.5) +
  scale_fill_manual(values = colvec) +
  scale_color_manual(values = colvec) +
  xlab("Lineage") +
  ylab("Evenness") +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size = 7),
        axis.text.y = element_text(size = 7, color = "black"),
        axis.title.x = element_text(size = 7),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "NONE")
even
ggsave(even, filename = "even.pdf", width=1.5, height=2, units=c("in"), useDingbats=FALSE)

#evenness
shapiro.test(df.div$even) # not normal
leveneTest(df.div$even~lineage,data=df.div) #fine

df.div$Site = as.factor(df.div$Site)
df.div$lineage = as.factor(df.div$lineage)

a.div <- lm(even~Depth_m+lineage+Site+lineage:Site,data=df.div)
emmeans(a.div, ~)

a.div <- aov(even~lineage+Site+lineage:Site,data=df.div)
summary(a.div) 
tukey <- TukeyHSD(a.div)
tukey
#            Df Sum Sq Mean Sq F value Pr(>F)  
#lineage      2 0.2558 0.12791   4.207 0.0175 *
#Residuals   103 3.1319 0.03041     


plots.lin = ggarrange(shan,simp,even,rich, ncol=4, nrow=1)
plots.lin
ggsave(plots.lin, filename = "diversity_plots_lineage_clean_nolabs.pdf", width=6,height=3, units=c("in"), useDingbats=FALSE)


#make a summary table
means <- df.div %>%
  group_by(lineage) %>%
  summarize(
    shan_mean = mean(Shannon, na.rm = TRUE),
    simp_mean = mean(InvSimpson, na.rm = TRUE),
    even_mean = mean(even, na.rm = TRUE),
    rich_mean = mean(Observed, na.rm = TRUE))
means           
            
################
#### Part 3 ####
################

library(rlang)
library(stringr)
library(dplyr)
library(stats)
library(ggpubr)
library(vegan)
library(cowplot)
library(tidyverse)
#library(MCMC.OTU)
#install.packages("remotes")
#remotes::install_github("Jtrachsel/funfuns")
library(phyloseq)

setwd("/projectnb/davieslab/allys/Panama2022/holobiont-data")

load("taxa2.Rdata")

#load phyloseq objects
load("ps.trim.Rdata")
load("ps.clean.Rdata")
load("ps.rare.Rdata")
load("ps.trim.rare.Rdata") # rare otu's trimmed, then rarefied (1k)

# remove lineage NA's
ps.trim <- subset_samples(ps.trim,(!is.na(lineage)))
ps.clean <- subset_samples(ps.clean,(!is.na(lineage)))
ps.rare <- subset_samples(ps.rare,(!is.na(lineage)))
ps.trim.rare <- subset_samples(ps.trim.rare,(!is.na(lineage)))

#Remove sample 66 (0 reads)
ps.trim <- subset_samples(ps.trim,(SampleID != "66"))
ps.clean <- subset_samples(ps.clean,(SampleID != "66"))
ps.rare <- subset_samples(ps.rare,(SampleID != "66"))
ps.trim.rare <- subset_samples(ps.trim.rare,(SampleID != "66"))

# make the factors of interest actual factors 
sample_data(ps.trim)$lineage = as.factor(sample_data(ps.trim)$lineage)
levels(sample_data(ps.trim)$lineage)
# "1" "2" "3"


# set color palettes
colvec<- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")

#### Rename ASVs ####
tax <- as.data.frame(ps.trim@tax_table@.Data)

tax.clean <- data.frame(row.names = row.names(tax),
                        Kingdom = str_replace(tax[,1], "D_0__",""),
                        Phylum = str_replace(tax[,2], "D_1__",""),
                        Class = str_replace(tax[,3], "D_2__",""),
                        Order = str_replace(tax[,4], "D_3__",""),
                        Family = str_replace(tax[,5], "D_4__",""),
                        Genus = str_replace(tax[,6], "D_5__",""),
                        Species = str_replace(tax[,7], "D_6__",""),
                        stringsAsFactors = FALSE)
tax.clean[is.na(tax.clean)] <- ""

for (i in 1:7){ tax.clean[,i] <- as.character(tax.clean[,i])}
tax.clean[is.na(tax.clean)] <- ""
for (i in 1:nrow(tax.clean)){
  if (tax.clean[i,2] == ""){
    kingdom <- paste("Kingdom_", tax.clean[i,1], sep = "")
    tax.clean[i, 2:7] <- kingdom
  } else if (tax.clean[i,3] == ""){
    phylum <- paste("Phylum_", tax.clean[i,2], sep = "")
    tax.clean[i, 3:7] <- phylum
  } else if (tax.clean[i,4] == ""){
    class <- paste("Class_", tax.clean[i,3], sep = "")
    tax.clean[i, 4:7] <- class
  } else if (tax.clean[i,5] == ""){
    order <- paste("Order_", tax.clean[i,4], sep = "")
    tax.clean[i, 5:7] <- order
  } else if (tax.clean[i,6] == ""){
    family <- paste("Family_", tax.clean[i,5], sep = "")
    tax.clean[i, 6:7] <- family
  } else if (tax.clean[i,7] == ""){
    tax.clean$Species[i] <- paste("Genus",tax.clean$Genus[i], sep = "_")
  }
}



tax_table(ps.trim) <- as.matrix(tax.clean)
tax.clean <- tax.clean %>%
  mutate(Genus = ifelse(str_detect(Genus, "Family_|Order_|Kingdom_|Phylum_|Class_") | is.na(Genus), 
                        NA_character_, 
                        Genus))


# All ASVs - PCAs

## Trimmed Data
ord <- ordinate(ps.trim, "PCoA", "bray")
library(ggplot2)
library(phyloseq)

#make the ordination a data frame for plotting
ord_df <- as.data.frame(ord$vectors)
ord_df$SampleID <- rownames(ord_df)

meta <- data.frame(sample_data(ps.trim))
meta$SampleID <- rownames(meta)

plot_df <- merge(ord_df, meta, by = "SampleID")

var_exp <- ord$values$Relative_eig * 100

pcoa.lin <- ggplot(plot_df, aes(x = Axis.1, y = Axis.2, color = lineage, shape = Site)) +
  geom_point(size = 0.7, alpha = 0.5) +
  stat_ellipse(aes(group = lineage), level = 0.8, linewidth = 0.3) +
  scale_color_manual(values = colvec) +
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

ggsave(pcoa.lin, filename = "pcoas.trim.pdf", width=3, height=2.4, units=c("in"), useDingbats=FALSE)


#### Stats ####

seq <- data.frame(otu_table(ps.trim))

# make distance matrix with vegdist():
dist <- vegdist(seq)
samdf <- data.frame(sample_data(ps.trim))
row.names(samdf)==row.names(seq)

dist_matrix <- as.matrix(dist)

# Subset the distance matrix for the filtered samples
filtered_dist_matrix <- dist_matrix[rownames(samdf), rownames(samdf)]

# Create a distance object from the filtered distance matrix
filtered_dist <- as.dist(filtered_dist_matrix)

# Perform beta dispersion analysis based on 'lineage'
bet.all <- betadisper(filtered_dist, samdf$lineage)
plot(bet.all)

anova_results <- anova(bet.all)
print(anova_results)

#overall differences in community composition
adonis2(seq ~ Depth_m + lineage + Site + lineage:Site, data=samdf, permutations=999)
         

samdf_L1 <- samdf %>% filter(lineage == "1")
L1_ids <- as.character(samdf_L1$SampleID)
seq_L1 <- seq[rownames(seq) %in% L1_ids, ]
adonis2(seq_L1 ~ Site + Actual_depth, data=samdf_L1, permutations=999)

samdf_L2 <- samdf %>% filter(lineage == "2")
L2_ids <- as.character(samdf_L2$SampleID)
seq_L2 <- seq[rownames(seq) %in% L2_ids, ]
adonis2(seq_L2 ~ Site + Actual_depth, data=samdf_L2, permutations=999)

samdf_L3 <- samdf %>% filter(lineage == "3")
L3_ids <- as.character(samdf_L3$SampleID)
seq_L3 <- seq[rownames(seq) %in% L3_ids, ]
adonis2(seq_L3 ~ Site + Actual_depth, data=samdf_L3, permutations=999)

# create data frame of relative abundances with only trimmed, NOT rare
phylo_trim_rel <- transform_sample_counts(ps.trim, function(x) x / sum(x))
# Fix filled in Genus to family/order/phyla thing
tax <- as.matrix(tax_table(phylo_trim_rel))
tax[grepl("Family_|Order_|Kingdom_|Phylum_|Class_", tax)] <- NA
tax_table(phylo_trim_rel) <- tax_table(tax)
phylo_trim_rel_df <- data.frame(tax_table(phylo_trim_rel))
phylo_trim_rel_df <- phylo_trim_rel_df %>%
  mutate(Genus = ifelse(str_detect(Genus, "Family_|Order_|Kingdom_|Phylum_|Class_") | is.na(Genus), 
                        NA_character_, 
                        Genus))

library(phyloseq)
library(ggplot2)
library(RColorBrewer)
library(plotly)

phylum.all <- plot_bar(phylo_trim_rel, x = "SampleID", fill="Phylum") +
  geom_bar(stat="identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "bottom") +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(28))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(28))) +
  ylab("Relative abundance") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~ lineage, scales = "free_x")
phylum.all


ggsave(phylum.all, filename = "all.phyla.pdf", width=20, height=6, units=c("in"), useDingbats=FALSE)


## Selecting just Phylum Proteobacteria 
phylo_proteo <- subset_taxa(phylo_trim_rel, Phylum %in% "Proteobacteria")
phylo_proteo_rel <- transform_sample_counts(phylo_proteo, function(x) x / sum(x))

Proteo<-plot_bar(phylo_proteo_rel, x = "SampleID", fill = "Genus")+
  geom_bar(stat="identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(101))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(101))) +
  ylab("Relative abundance") +
  ggtitle("Proteobacteria ASVs (relative abundance)")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~ lineage, scales = "free_x")
Proteo
ggsave(Proteo, filename = "Proteo.pdf", width=20, height=6, units=c("in"), useDingbats=FALSE)



# Redo this with NAs removed
phylo_proteo <- subset_taxa(phylo_trim_rel, Phylum %in% "Proteobacteria")
tax_df <- data.frame(tax_table(phylo_proteo))
tax_df_clean <- tax_df %>% filter(!is.na(Genus))
phylo_proteo_rel_clean <- prune_taxa(rownames(tax_df_clean), phylo_proteo_rel)
phylo_proteo_rel <- transform_sample_counts(phylo_proteo_rel_clean, function(x) x / sum(x))

Proteo <- plot_bar(phylo_proteo_rel, x = "SampleID", fill = "Genus") +
  geom_bar(stat = "identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(101))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(101))) +
  ylab("Relative abundance") +
  ggtitle("Proteobacteria ASVs (relative abundance)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~ lineage, scales = "free_x")
Proteo
ggsave(Proteo, filename = "Proteo.noNAs.pdf", width=24, height=6, units=c("in"), useDingbats=FALSE)


#### Core Microbiome with Genus ID ####

#nBiocManager::install("microbiome")
#remotes::install_github("r-lib/rlang")
library(microbiome)


# prevalence here means what percent of samples does the taxa need to be in to be considered 'core' 

# Transform to compositional abundances, but remove NA sample first
phylo_trim_rel_nona <- phyloseq::prune_samples(
  !is.na(sample_names(phylo_trim_rel)) & sample_sums(phylo_trim_rel) > 0,
  phylo_trim_rel
)
pseq.rel <- microbiome::transform(phylo_trim_rel_nona, "compositional")
# Calculate prevalences for all taxonomic groups
head(prevalence(pseq.rel, detection = 0.1/100, sort = TRUE))
any(is.na(otu_table(pseq.rel)))

# Pick the core (>1% relative abundance in >10% of the samples)
pseq.core <- core(pseq.rel, detection = 1/100, prevalence = 0.10)
pseq.core
#32 taxa and 147 samples
seq <- data.frame(otu_table(pseq.rel))
core.tax <-data.frame(otu_table(pseq.core))

save(pseq.core,file="pseq.core.Rdata")
save(pseq.rel, file = "pseq.rel.Rdata")


# Plot bar plots
ps_glom <- tax_glom(pseq.core, "Genus") 

tax <- as.data.frame(tax_table(ps_glom))
tax$Genus <- gsub(".*_", "", tax$Genus) #get rid of all of the extra groups with weird names that are not actually genera
tax_table(ps_glom) <- as.matrix(tax)
#ps_glom2 = subset_samples(ps_glom, SampleID != "116") #remove sample 116 due to NAs
ps_glom <- subset_taxa(ps_glom, !is.na(Genus) & Genus != "")
ps <- transform_sample_counts(ps_glom, function(x) x / sum(x))
ps@sam_data[["Site"]] <- as.factor(ps@sam_data[["Site"]])


#ps1 <- merge_samples(ps, "SampleID")
ps2 <- transform_sample_counts(ps, function(x) x / sum(x))
ps2@sam_data[["SampleID"]] <- as.character(ps2@sam_data[["SampleID"]])
ps2@sam_data[["lineage"]] <- as.factor(ps2@sam_data[["lineage"]])
ps2@sam_data[["Site"]] <- as.factor(ps2@sam_data[["Site"]])
library(RColorBrewer)

#Sort the samples by site and depth
df <- as.data.frame(sample_data(ps2))
df$depth_m_sampleID <- paste(df$Depth_m, df$SampleID, sep = "_")
sample_data(ps2) <- sample_data(df)

sample_data(ps2)$SampleID <- reorder(sample_data(ps2)$SampleID, sample_data(ps2)$Depth_m)


df <- as.data.frame(sample_data(ps2))
df$site_depth_sampleID <- paste(df$Site, df$Depth_m, df$SampleID, sep = "_")
sample_data(ps2) <- sample_data(df)
ps2@sam_data$site_depth_sampleID <- as.character(ps2@sam_data$site_depth_sampleID)
ps2@sam_data$site_depth_sampleID <- factor(ps2@sam_data$site_depth_sampleID,
                                              levels = ps2@sam_data$site_depth_sampleID[order(ps2@sam_data$site_depth_sampleID)])
# Load itsS metadata
metaits2 <- read.csv("samples_its2.csv", header = TRUE)
metaits2 <- metaits2 %>% select(1:6, site_depth_label, depth_label)

# Identify missing samples
ps_ids <- df$site_depth_sampleID
ids_its <- metaits2$site_depth_label
missing_ids <- setdiff(ids_its, ps_ids)

# create a matrix of NA values for the missing samples
na_matrix <- matrix("0", nrow = length(missing_ids), ncol = ncol(ps2@otu_table))
colnames(na_matrix) <- colnames(ps2@otu_table)
na_matrix <- apply(na_matrix, 2, as.numeric) #make 0s numeric
rownames(na_matrix) <- missing_ids

#add to ps2
# convert NA matrix to a data frame and then to a phyloseq object
na_df <- as.data.frame(na_matrix)
#make the abundance data numeric
na_df[] <- lapply(na_df, as.numeric)
#assign each sample lineage from the metadata
samdf <- na_df
samdf$site_depth_sampleID <- rownames(samdf)
samdf <- merge(samdf, metaits2, by.x = "site_depth_sampleID", by.y = "site_depth_label", all.x = TRUE)
rownames(samdf) = samdf$site_depth_sampleID
samdf <- samdf %>% select(1, 17:22)
samdf$lineage <- as.factor(samdf$lineage)
samdf$sample_name <- as.character(samdf$sample_name)
samdf$SampleID <- as.character(samdf$SampleID)
samdf$Site <- as.factor(samdf$Site)
samdf$depth_m_sampleID <- paste(samdf$Depth_m, samdf$SampleID, sep = "_")
samdf$is.neg <- as.logical("FALSE")
str(samdf)

ps2@sam_data$sample_name <- as.character(ps2@sam_data$sample_name)
ps2@sam_data$SampleID <- as.character(ps2@sam_data$SampleID)
ps2@sam_data$site_depth_sampleID <- as.character(ps2@sam_data$site_depth_sampleID)
str(sample_data(ps2))

na_ps <- phyloseq(sample_data(samdf), otu_table(na_df, taxa_are_rows = FALSE), tax_table(ps_glom))
ps_full <- merge_phyloseq(ps2, na_ps)

check = as.data.frame(ps_full@sam_data)
check2 = as.data.frame(ps2@sam_data)

ps_full@sam_data$depth <- as.numeric(ps_full@sam_data$Depth_m)
ps_full@sam_data$depth_m_sampleID <- factor(
  ps_full@sam_data$depth_m_sampleID,
  levels = ps_full@sam_data$depth_m_sampleID[order(ps_full@sam_data$depth)]
)
ps_full@sam_data$site_depth_sampleID <- as.character(ps_full@sam_data$site_depth_sampleID)
ps_full@sam_data$site_depth_sampleID <- factor(ps_full@sam_data$site_depth_sampleID,
                                            levels = ps_full@sam_data$site_depth_sampleID[order(ps_full@sam_data$site_depth_sampleID)])
ps_full@sam_data$site_depth_sampleID


lin.plot=plot_bar(ps_full, x = "site_depth_sampleID", fill = "Genus")+
  geom_bar(stat="identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(15))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(15))) +
  ylab("Abundance") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size =10),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "bottom", legend.text = element_text(size = 5)) +
  facet_wrap(~ lineage, scales = "free_x") +
  scale_color_discrete(guide = guide_legend(ncol = 3))
lin.plot + guides(fill = guide_legend(ncol = 3))
ggsave(lin.plot, file="lin_core_Genus.bar_1.pdf",width=6, height=1, units=c("in"), useDingbats=FALSE)




site.plot=plot_bar(ps2, x = "SampleID", fill = "Genus")+
  geom_bar(stat="identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(38))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(38))) +
  ylab("Relative abundance") +
  ggtitle("CORE ASVs (relative abundance)")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  facet_wrap(~ Site, scales = "free_x")
site.plot
ggsave(site.plot, file="site_core_genus.bar_1.pdf",width=16, height=6, units=c("in"), useDingbats=FALSE)


lin.site.plot=plot_bar(ps2, x = "SampleID", fill = "Genus")+
  geom_bar(stat="identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(38))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(38))) +
  ylab("Relative abundance") +
  ggtitle("CORE ASVs (relative abundance)")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  facet_wrap(~ Site+lineage, scales = "free_x")
lin.site.plot
ggsave(lin.site.plot, file="lin_site_core_genus.bar_1.pdf",width=20, height=6, units=c("in"), useDingbats=FALSE)

#relative abundance merged by site
ps.site <- merge_samples(ps2, "Site")
ps.rel.site <- transform_sample_counts(ps.site, function(x) x / sum(x))

p.site = plot_bar(ps.rel.site, fill="Genus") +
  geom_bar(stat = "identity") +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(38))) +
  theme_bw() #+
  #facet_wrap(~ lineage, scales = "free_x")
p.site
ggsave(p.site, file="site_rel_rare.pdf",width=6, height=6, units=c("in"), useDingbats=FALSE)


ps.lin <- transform_sample_counts(ps, function(x) x / sum(x))
ps.lin <- psmelt(ps.lin)
ps.lin <- ps.lin %>%
  group_by(lineage, Genus) %>%
  summarise(relative_abundance = sum(Abundance), .groups = 'drop')
p.lin = ggplot(ps.lin, aes(x = lineage, y = relative_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "fill") +  # Use position="fill" for proportions
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(26))) +
  theme_bw() +
  ylab("Relative Abundance") +
  ggtitle("Relative Abundance by Lineage")
p.lin
ggsave(p.lin, file="lin_rel_rare.pdf",width=10, height=6, units=c("in"), useDingbats=FALSE)

ps.lin.site <- transform_sample_counts(ps, function(x) x / sum(x))
ps.lin.site <- psmelt(ps.lin.site)
ps.lin.site <- ps.lin.site %>%
  group_by(lineage, Genus, Site) %>%
  summarise(relative_abundance = sum(Abundance), .groups = 'drop')
p.lin.site = ggplot(ps.lin.site, aes(x = Site, y = relative_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "fill") +  # Use position="fill" for proportions
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(26))) +
  theme_bw() +
  ylab("Relative Abundance") +
  facet_wrap(~ lineage, scales = "free_x")
p.lin.site
ggsave(p.lin.site, filename = "16S_site_lineage.pdf", width=16, height=4, units=c("in"), useDingbats=FALSE)



#### Get the core microbiome of full dataset ####
library(microbiome)
library(phyloseq)
library(tidyverse)
library(RColorBrewer)

phylo_trim_rel_nona <- phyloseq::prune_samples(
  !is.na(sample_names(phylo_trim_rel)) & sample_sums(phylo_trim_rel) > 0,
  phylo_trim_rel)

pseq.rel <- microbiome::transform(phylo_trim_rel_nona, "compositional")

#Calculate prevalences for all taxonomic groups
head(prevalence(pseq.rel, detection = 0.1/100, sort = TRUE))
any(is.na(otu_table(pseq.rel)))

#Pick the core (>1% relative abundance in >10% of the samples)
pseq.core <- core(pseq.rel, detection = 1/100, prevalence = 0.10)
pseq.core #32 taxa and 147 samples
seq <- data.frame(otu_table(pseq.rel))
core.tax <- data.frame(otu_table(pseq.core))
save(pseq.core, file="pseq.core.Rdata")
save(pseq.rel, file = "pseq.rel.Rdata")

# Keep all ASVs, add genus names where available
#Glom at genus level
#ps_glom <- tax_glom(pseq.core, "Genus")

#Create a label for display that includes Genus if available, otherwise ASV ID
tax <- as.data.frame(tax_table(pseq.core))
tax$Display_Label <- ifelse(
  !is.na(tax$Genus) & tax$Genus != "",
  gsub(".*_", "", tax$Genus),  # Clean up genus names
  rownames(tax)  # Use ASV/OTU ID as fallback
)

#Update the tax table with the display label
tax_table(pseq.core) <- as.matrix(tax)


# transform and prepare for visualization
ps <- transform_sample_counts(pseq.core, function(x) x / sum(x))
ps@sam_data[["Site"]] <- as.factor(ps@sam_data[["Site"]])
ps2 <- transform_sample_counts(ps, function(x) x / sum(x))
ps2@sam_data[["SampleID"]] <- as.character(ps2@sam_data[["SampleID"]])
ps2@sam_data[["lineage"]] <- as.factor(ps2@sam_data[["lineage"]])
ps2@sam_data[["Site"]] <- as.factor(ps2@sam_data[["Site"]])

#Sort the samples by site and depth
df <- as.data.frame(sample_data(ps2))
df$depth_m_sampleID <- paste(df$Depth_m, df$SampleID, sep = "_")
sample_data(ps2) <- sample_data(df)
sample_data(ps2)$SampleID <- reorder(sample_data(ps2)$SampleID, sample_data(ps2)$Depth_m)
df <- as.data.frame(sample_data(ps2))
df$site_depth_sampleID <- paste(df$Site, df$Depth_m, df$SampleID, sep = "_")
sample_data(ps2) <- sample_data(df)
ps2@sam_data$site_depth_sampleID <- as.character(ps2@sam_data$site_depth_sampleID)
ps2@sam_data$site_depth_sampleID <- factor(ps2@sam_data$site_depth_sampleID,
                                           levels = ps2@sam_data$site_depth_sampleID[order(ps2@sam_data$site_depth_sampleID)])
#Load metadata
metaits2 <- read.csv("samples_its2.csv", header = TRUE)
metaits2 <- metaits2 %>% select(1:6, site_depth_label, depth_label)

#Identify missing samples
ps_ids <- df$site_depth_sampleID
ids_its <- metaits2$site_depth_label
missing_ids <- setdiff(ids_its, ps_ids)

#Create matrix of NA values for missing samples
na_matrix <- matrix("0", nrow = length(missing_ids), ncol = ncol(ps2@otu_table))
colnames(na_matrix) <- colnames(ps2@otu_table)
na_matrix <- apply(na_matrix, 2, as.numeric) # Make 0s numeric
rownames(na_matrix) <- missing_ids

#Convert to data frame and add metadata
na_df <- as.data.frame(na_matrix)
na_df[] <- lapply(na_df, as.numeric)
samdf <- na_df
samdf$site_depth_sampleID <- rownames(samdf)
samdf <- merge(samdf, metaits2, by.x = "site_depth_sampleID", by.y = "site_depth_label", all.x = TRUE)
rownames(samdf) <- samdf$site_depth_sampleID
samdf <- samdf %>% select(1, 34:40)
samdf$lineage <- as.factor(samdf$lineage)
samdf$sample_name <- as.character(samdf$sample_name)
samdf$SampleID <- as.character(samdf$SampleID)
samdf$Site <- as.factor(samdf$Site)
samdf$depth_m_sampleID <- paste(samdf$Depth_m, samdf$SampleID, sep = "_")
samdf$is.neg <- as.logical("FALSE")
ps2@sam_data$sample_name <- as.character(ps2@sam_data$sample_name)
ps2@sam_data$SampleID <- as.character(ps2@sam_data$SampleID)
ps2@sam_data$site_depth_sampleID <- as.character(ps2@sam_data$site_depth_sampleID)
na_ps <- phyloseq(sample_data(samdf), otu_table(na_df, taxa_are_rows = FALSE), tax_table(pseq.core))
ps_full <- merge_phyloseq(ps2, na_ps)
ps_full@sam_data$depth <- as.numeric(ps_full@sam_data$Depth_m)
ps_full@sam_data$depth_m_sampleID <- factor(
  ps_full@sam_data$depth_m_sampleID,
  levels = ps_full@sam_data$depth_m_sampleID[order(ps_full@sam_data$depth)])
ps_full@sam_data$site_depth_sampleID <- as.character(ps_full@sam_data$site_depth_sampleID)
ps_full@sam_data$site_depth_sampleID <- factor(ps_full@sam_data$site_depth_sampleID,
                                               levels = ps_full@sam_data$site_depth_sampleID[order(ps_full@sam_data$site_depth_sampleID)])

#Plot bar plots with all 32 ASVs
lin.plot <- plot_bar(ps_full, x = "site_depth_sampleID", fill = "Display_Label") +
  geom_bar(stat = "identity") +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
  scale_fill_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(ntaxa(ps_full)))) +
  scale_colour_manual(values = rev(colorRampPalette(brewer.pal(8, "Paired"))(ntaxa(ps_full)))) +
  ylab("Abundance") +
  theme(axis.text.x = element_blank(),
        axis.title.y = element_text(size = 10),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid = element_blank()) +
  theme(legend.position = "bottom", legend.text = element_text(size = 5)) +
  facet_wrap(~ lineage, scales = "free_x") +
  guides(fill = guide_legend(ncol = 3))

lin.plot
ggsave(lin.plot, file = "lin_core_all_ASVs.pdf", width = 6, height = 1, units = "in", useDingbats = FALSE)



#### Within-Lineage Core Microbiome Analysis ####
ps_work <- phylo_trim_rel  
lineages <- unique(ps_work@sam_data$lineage)
lineages <- lineages[!is.na(lineages)]

# Create a list to store core microbiome results for each lineage
core_by_lineage <- list()

for (lin in lineages) {
  cat("Calculating core for lineage:", lin, "\n")
  
  ps_lin <- subset_samples(ps_work, lineage == lin)
  ps_lin <- prune_samples(sample_sums(ps_lin) > 0, ps_lin)
  ps_lin <- prune_taxa(taxa_sums(ps_lin) > 0, ps_lin)
  
  cat("  Samples:", nsamples(ps_lin), "ASVs:", ntaxa(ps_lin), "\n")
  
  ps_lin_rel <- microbiome::transform(ps_lin, "compositional")
  ps_core_lin <- core(ps_lin_rel, detection = 1/100, prevalence = 0.10)
  
  core_by_lineage[[lin]] <- taxa_names(ps_core_lin)
  cat("  Core ASVs found:", length(core_by_lineage[[lin]]), "\n\n")
}

# Check what we got
cat("\nCore microbiome summary:\n")
for (lin in lineages) {
  cat(lin, ":", length(core_by_lineage[[lin]]), "ASVs\n")
}

for (lin in lineages) {
  cat("Creating plot for lineage:", lin, "\n")
  
  ps_lin_plot <- subset_samples(ps_work, lineage == lin)
  ps_lin_plot <- prune_taxa(taxa_sums(ps_lin_plot) > 0, ps_lin_plot)
  
  # Find which core ASVs actually exist in this lineage
  core_asvs_in_lineage <- intersect(taxa_names(ps_lin_plot), core_by_lineage[[lin]])
  
  # Only proceed if there are core ASVs present
  if (length(core_asvs_in_lineage) == 0) {
    cat("  WARNING: No core ASVs found in lineage", lin, "\n\n")
    next
  }
  
  ps_lin_plot <- subset_taxa(ps_lin_plot, taxa_names(ps_lin_plot) %in% core_asvs_in_lineage)
  ps_lin_plot <- transform_sample_counts(ps_lin_plot, function(x) x / sum(x))
  
  if (ntaxa(ps_lin_plot) > 0 && nsamples(ps_lin_plot) > 0) {
    
    tax <- as.data.frame(tax_table(ps_lin_plot))
    tax$Display_Label <- ifelse(
      !is.na(tax$Genus) & tax$Genus != "",
      gsub(".*_", "", tax$Genus),
      rownames(tax)
    )
    tax_table(ps_lin_plot) <- as.matrix(tax)
    
    df <- as.data.frame(sample_data(ps_lin_plot))
    df$Site <- as.factor(df$Site)
    df$Depth_m <- as.numeric(df$Depth_m)
    df$SampleID <- as.character(df$SampleID)
    df$site_depth_sampleID <- paste(df$Site, df$Depth_m, df$SampleID, sep = "_")
    
    sample_data(ps_lin_plot) <- sample_data(df)
    
    ps_lin_plot@sam_data$site_depth_sampleID <- as.character(ps_lin_plot@sam_data$site_depth_sampleID)
    ps_lin_plot@sam_data$site_depth_sampleID <- factor(
      ps_lin_plot@sam_data$site_depth_sampleID,
      levels = ps_lin_plot@sam_data$site_depth_sampleID[order(ps_lin_plot@sam_data$Site, ps_lin_plot@sam_data$Depth_m)]
    )
    
    lin_plot <- plot_bar(ps_lin_plot, x = "site_depth_sampleID", fill = "Display_Label") +
      geom_bar(stat = "identity") +
      theme_bw() +
      ggtitle(paste("Core Microbiome -", lin, "(", ntaxa(ps_lin_plot), "ASVs)")) +
      theme(panel.grid = element_blank(), legend.key.size = unit(0.3, 'cm')) +
      scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Paired"))(ntaxa(ps_lin_plot))) +
      ylab("Relative Abundance") +
      xlab("Sample (Site_Depth_SampleID)") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            axis.title.y = element_text(size = 10),
            axis.title.x = element_text(size = 10),
            panel.grid = element_blank()) +
      theme(legend.position = "bottom", legend.text = element_text(size = 5)) +
      guides(fill = guide_legend(ncol = 3))
    print(lin_plot)
    #filename <- paste0("core_microbiome_", gsub(" ", "_", lin), "_sorted.pdf")
    #ggsave(lin_plot, file = filename, width = 12, height = 5, units = "in", useDingbats = FALSE)
  }
}

#Print summary
for (lin in lineages) {
 cat(lin, ":", length(core_by_lineage[[lin]]), "core ASVs\n")
}

save(core_by_lineage, file = "core_by_lineage.Rdata")


#### Venn Diagram of Overlapping Core ASVs ####
library(ggvenn)
venn_plot <- ggvenn(core_by_lineage, 
                    fill_color = brewer.pal(n = length(lineages), name = "Set1"), 
                    stroke_size = 0.5, set_name_size = 4)
venn_plot

ggsave(venn_plot, file = "core_microbiome_venn_diagram.pdf", width = 6, height = 5, units = "in", useDingbats = FALSE)

#### Core ASV Overlap Statistics ####

all_lineage_core <- Reduce(intersect, core_by_lineage)
if (length(all_lineage_core) > 0) {
  cat("  ASV IDs:", paste(all_lineage_core, collapse = ", "), "n")
}

#Find pairwise overlaps
for (i in 1:(length(lineages)-1)) {
  for (j in (i+1):length(lineages)) {
    lin1 <- lineages[i]
    lin2 <- lineages[j]
    overlap <- intersect(core_by_lineage[[lin1]], core_by_lineage[[lin2]])
    cat("Overlap between", lin1, "and", lin2, ":", length(overlap), "ASVs\n")
    if (length(overlap) > 0) {
      cat("  ", paste(overlap, collapse = ", "), "\n")
    }
}
}

#Find unique core ASVs for each lineage (not in any other lineage)
for (lin in lineages) {
  #Get core ASVs for this lineage
  lin_core <- core_by_lineage[[lin]]
  #Remove any that are in other lineages
  unique_asv <- lin_core
  for (other_lin in lineages[lineages != lin]) {
    unique_asv <- setdiff(unique_asv, core_by_lineage[[other_lin]])
    }
  cat(lin, "unique core ASVs:", length(unique_asv), "n")
  if (length(unique_asv) > 0) {
    cat("  ", paste(unique_asv, collapse = ", "), "n")
    }
}

#### Retrieve Taxonomic Information for All Core ASVs ####
all_core_asvs <- unique(unlist(core_by_lineage))
core_tax_df <- as.data.frame(tax_table(ps_work)[all_core_asvs, ])
core_tax_df$ASV_ID <- rownames(core_tax_df)
#Clean up Genus names
core_tax_df$Genus_Cleaned <- gsub(".*_", "", core_tax_df$Genus)
#Add which lineages each ASV is core in
core_tax_df$Core_in_Lineages <- sapply(all_core_asvs, function(asv) {
lin_list <- names(core_by_lineage)[sapply(core_by_lineage, function(x) asv %in% x)]
paste(lin_list, collapse = "; ")
})
#Create display label
core_tax_df$Display_Label <- ifelse(
!is.na(core_tax_df$Genus) & core_tax_df$Genus != "",
core_tax_df$Genus_Cleaned,
core_tax_df$ASV_ID
)
#Reorder columns for readability
core_tax_df <- core_tax_df %>%
select(ASV_ID, Display_Label, Kingdom, Phylum, Class, Order, Family, Genus, Core_in_Lineages)

#Write to CSV
write.csv(core_tax_df, file = "core_microbiome_taxonomy_by_lineage.csv", row.names = FALSE)

