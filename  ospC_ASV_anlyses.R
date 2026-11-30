#################################
## OSPC_AC CODE FOR DATA ANALYSES 
#################################

# This r script serves to provide the code used in  
# "New method for deep sequencing Borrelia burgdorferi’s outer surface protein C (ospC)"
# Scarlet A. Shifflett, Arif Ciloglu, Ashley C. Kennedy, Jacob L. Bowman, Vincenzo A. Ellis



###################
## Load Packages ##
###################
library(dplyr)
library(readr) # reading samtools files
library(readxl) # use to read in xcel files 
library(tibble)
library(vegan)
library(ggplot2)
library(fields) # use for rdist.earth for geographic distance calculation
library(otuSummary) #use to turn distance matrix into a data frame
library(tidyr)
library(forcats)
library(ggrepel)
library(writexl)
library(stringr)
library(phyloseq)
library(ape)
library(Biostrings)
library(seqinr)
library(geomorph)

##############################
## Set files and file paths ##
##############################

## File paths ##
# Path to main directory for input/output files 
MAIN_DIR <- "/path/to/project/directory"

# Path to directory for ASV files 
ASV_DIR <- "/Upath/to/ASV/analysis/files"

# Path to BLAST tsv output
BLAST_ASV_FILE <- paste0(ASV_DIR,"/blast_results_1eneg50.tsv")

# path to sample level total reads (DADA2 output)
SAMPLE_READS_DADA2 <-paste0(ASV_DIR,"/dada2_pipeline_read_tracker.txt")


## Path to all ASV identifiers (sample based)
SAMPLE_ASV_HEADERS <- paste0(ASV_DIR,"/asv_sequenceIDs.txt")

# Read in ospC reference and ASV alignment 
ospC_ASV_align.selected <- read.dna(paste0(ASV_DIR,"/selected_ASV_and_reference_aligned_modified_final_onlyidentifiedalleles.fasta"), format = "fasta")



########################################
## Amplicon sequence variant analysis ##
########################################
# Set working directory 
setwd(ASV_DIR)

# Read in BLAST_ASV_FILE (the BLASTn .tsv output created in Biomix; blast_results_1eneg50.tsv)
ASV_BLAST <- read_tsv(BLAST_ASV_FILE, col_names = 
                        c("qseqid","sseqid","pident","length","mismatch","gapopen",
                          "qstart","qend","sstart","send","evalue","bitscore")) %>%
  mutate(sample=sub(".fasta.*", "", qseqid)) %>% # isolate sample name from qseqid
  select(sample,qseqid,sseqid,pident,mismatch,gapopen,evalue,bitscore)



# Read in SAMPLE_READS_DADA2 (file containing the total number of sequencing reads across samples after DADA2 pipeline)
dada2_sequence_reads <- read_tsv(SAMPLE_READS_DADA2,col_names=TRUE) %>%
  select(sample,nonchim) %>%
  dplyr::rename(total.sample.reads=nonchim)


# Read in SAMPLE_ASV_HEADERS; This dataset links the individual's ASV fasta id 
# with the population level ASV id since ASV can, and should, appear multiple 
# times across all sampled individuals
dada2_sample_asvs_headers <- read_tsv(SAMPLE_ASV_HEADERS,col_names="qseqid") %>%
  mutate(sample=sub(".fasta.*", "", qseqid)) %>% # isolate sample name from qseqid
  group_by(sample) %>%
  mutate(seq=str_split_i(qseqid, ";", 1))  %>% # isolate sample specific ASV fasta name
  mutate(seq.read.no=as.numeric(str_split_i(sub("size=","",qseqid), ";", 2))) %>% # isolate ASV read count within sample
  mutate(seq.length=as.numeric(str_split_i(sub("sequence_length=","",qseqid), # isolate the length of ASV sequence
                                           ";", 3))) %>%
  mutate(asv_id=str_split_i(sub("asv_id=","",qseqid), ";", 4)) %>%  # isolate the asv id (pop level id)
  ungroup() %>%
  group_by(asv_id) %>%
  mutate(asv_id_abundance=length(asv_id)) %>%
  ungroup()


# Raw DADA2 ASV sequence table with top BLAST hit; This table links the raw 
# DADA2 ASV table with its corresponding BLAST top hit 
raw_ASV_table <- ASV_BLAST %>%
  group_by(qseqid) %>%
  filter(bitscore == max(bitscore)) %>%
  ungroup() %>%
  select(sample,sseqid,pident,qseqid,mismatch,gapopen) %>%
  mutate(seq=str_split_i(qseqid, ";", 1))  %>% # isolate ASV fasta sequence header
  mutate(seq.read.no=as.numeric(str_split_i(sub("size=","",qseqid), ";", 2))) %>% # isolate ASV read abundance (within individual)
  mutate(seq.length=as.numeric(str_split_i(sub("sequence_length=","",qseqid), ";", 3))) %>% # Isolate ASV sequence length 
  mutate(asv_id=str_split_i(sub("asv_id=","",qseqid), ";", 4)) %>% # Isolate the population level ASV id
  dplyr::rename(ospC=sseqid) %>%
  mutate(ospC=str_split_i(ospC, ";", 1)) %>%
  group_by(sample) %>%
  mutate(total.sample.asv.reads=sum(seq.read.no)) %>%
  ungroup() %>%
  group_by(asv_id) %>%
  mutate(ASV_abundance_original = length(asv_id)) %>%
  ungroup() %>%
  mutate(rel.read=(seq.read.no/total.sample.asv.reads)) %>%
  # remove samples NOT in paper 
  filter(!(sample == "SM-5"),!(sample == "Squirrel_723"),
         !(sample == "SC1"), !(sample == "LT14"),!(sample == "LP1"))


write_xlsx(raw_ASV_table ,paste0(ASV_DIR,"/ASV_BLAST_RAW.xlsx")) # Save for Supplementary Table 3


# Quick stats
raw_ASV_table %>% # RAW DADA; TOTAL READS
  select(sample, total.sample.asv.reads) %>%
  unique() %>%
  summarise(total.reads = sum(total.sample.asv.reads),
            mean.reads = mean(total.sample.asv.reads),
            sd = sd(total.sample.asv.reads))


# Get "TRUE" ASV sequences; first filter ASV BLAST results to only contain the 
# top BLAST hit (max(bitscore)); this leaves ONE blast hit per ASV. Then find the
# relative read abundance for each ASV within it's infection (i.e., the relative
# Number of reads an ASV has out of all of the sample reads). Filter to only 
# include ASVs with a relative read abundance of 1% or more 
ASV_BLAST.dat <- ASV_BLAST %>%
  group_by(qseqid) %>%
  filter(bitscore == max(bitscore)) %>%
  ungroup() %>%
  select(sample,sseqid,pident,qseqid,mismatch,gapopen) %>%
  #Filter for samples in paper analyses 
  filter(!(sample == "SM-5"),!(sample == "Squirrel_723"),
         !(sample == "SC1"), !(sample == "LT14"),!(sample == "LP1")) %>%
  mutate(seq=str_split_i(qseqid, ";", 1))  %>% # isolate ASV fasta sequence header
  mutate(seq.read.no=as.numeric(str_split_i(sub("size=","",qseqid), ";", 2))) %>% # isolate ASV read abundance (within individual)
  mutate(seq.length=as.numeric(str_split_i(sub("sequence_length=","",qseqid), ";", 3))) %>% # Isolate ASV sequence length 
  mutate(asv_id=str_split_i(sub("asv_id=","",qseqid), ";", 4)) %>% # Isolate the population level ASV id
  dplyr::rename(ospC=sseqid) %>%
  mutate(ospC=str_split_i(ospC, ";", 1)) %>%
  group_by(sample) %>%
  mutate(total.sample.asv.reads=sum(seq.read.no)) %>%
  ungroup() %>%
  group_by(asv_id) %>%
  mutate(ASV_abundance_original = length(asv_id)) %>%
  ungroup() %>%
  mutate(rel.read=(seq.read.no/total.sample.asv.reads))  %>%
  filter(rel.read >= 0.01) %>%
  group_by(asv_id) %>%
  mutate(ASV_abundance = length(asv_id)) %>%
  ungroup() 

write_xlsx(ASV_BLAST.dat,paste0(ASV_DIR,"/ASV_BLAST.xlsx")) # Save 

############################### FINAL ASV TABLE ###############################
## Aftering viewing ASV_BLAST.dat there were still singleton 
## ASVs that appear to be sequence errors. These are one bo off of common ASVs 
## within ifection (which is typically identical to the reference major allele 
## sequence). I am taking the ASV_BLAST.dat data frame above and  removing ASVs 
## that only occur in one sample, do not have 100% pident to the reference allele 
## sequence, and make up less than 10% of the total sample reads. Within this same
## code I am adding site and year level sample information 
ASV_BLAST.dat.n <- ASV_BLAST.dat %>%
  #filter(!(ASV_abundance == 1 & rel.read < 0.05)) 
  filter(!(ASV_abundance == 1 & pident < 100 & rel.read < 0.10)) %>%
  # create site information col
  mutate(site=paste0(sample)) %>%
  mutate(site=sub("[0-9].*", "", site)) %>%
  mutate(site=sub("SM-", "EW", site)) %>%
  # Add capture year information 
  mutate(year=paste0(sample)) %>%
  mutate(year=sub("[0-9].*", "", year)) %>%
  mutate(year=if_else(year == "SM-", "2021", "2022")) %>%
  select(sample, site, year, asv_id, ASV_abundance, ospC, pident, mismatch, 
         gapopen, seq.read.no, rel.read, total.sample.asv.reads,seq.length,
         qseqid) %>%
  mutate(ospC = if_else(asv_id == "ASV_474", "ASV_474", ospC)) %>%
  mutate(ospC = if_else(asv_id == "ASV_171", "ASV_171", ospC)) %>%
  filter(!(asv_id == "ASV_171"), !(asv_id == "ASV_474"))


write_xlsx(ASV_BLAST.dat.n,paste0(ASV_DIR,"/ASV_BLAST_clean.xlsx")) # Save; Supplementary Table 4

# Quick stats
length(unique(ASV_BLAST.dat.n$asv_id)) # Number of ASVs (unique)

length(ASV_BLAST.dat.n$asv_id) # Total ASV observations 

mean(ASV_BLAST.dat.n$ASV_abundance) # Mean number of times an ASV was observed (infection)

sd(ASV_BLAST.dat.n$ASV_abundance) # SD of mean number of times an ASV was observed 

ASV_BLAST.dat.n %>% # Average length of ASV sequence 
  select(asv_id, seq.length)  %>%
  unique() %>%
  summarise(mean = mean(seq.length), sd = sd(seq.length))



#####################################
## Summarizing site level data ##
#####################################
# ASV abundance by ospC and site
ASV_abundance_site <- ASV_BLAST.dat.n %>% 
  group_by(ospC,site) %>%
  summarise(asv_count=length(unique(asv_id)),
            sample_count=length(unique(sample))) 


#########################################################
## OspC major alleles identified through ASV sequences ##
#########################################################
## Get frequency of ospC major alleles and use chao1 index
ospC.abundance.site <- ASV_BLAST.dat.n %>% 
  select(ospC,sample,site) %>% 
  group_by(ospC, site) %>%
  mutate(ospC.abun = length(unique(sample))) %>%
  ungroup() %>%
  select(-sample) %>%
  unique() %>%
  pivot_wider(names_from = ospC, values_from = ospC.abun) %>%
  mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
  column_to_rownames("site")

estimateR(ospC.abundance.site)



## Bray curtis dissimlarity but only compare 2022 
ASV_BLAST.dat.n %>% 
  filter(year == "2022") %>% 
  select(ospC,sample,site) %>% 
  group_by(ospC, site) %>%
  mutate(ospC.abun = length(unique(sample))) %>%
  ungroup() %>%
  select(-sample) %>%
  unique() %>%
  pivot_wider(names_from = ospC, values_from = ospC.abun) %>%
  mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
  column_to_rownames("site") %>% 
  vegdist(method = "bray")


## Calculate proportion of multi-allele infections 
multi.allele.infections <- ASV_BLAST.dat.n %>% 
  select(ospC,sample,site) %>% 
  unique() %>%
  group_by(sample) %>%
  mutate(no.alleles = length(ospC)) %>%
  ungroup() %>% 
  select(-ospC) %>% 
  unique() %>% 
  mutate(mixed.infection = if_else(no.alleles > 1, "mixed", "single")) %>%
  group_by(site, mixed.infection) %>%
  summarize(n=length(sample))




##################################################################
## ASV and major allele reference sequence nucleotide variation ##
##################################################################
# Within major allele groups, look at how much ASVs vary from the reference
# sequence. 
# Filter the final ASV dataset to remove ASV sequences ASV_474 and ASV_171,
ASV_BLAST.dat.nn <- ASV_BLAST.dat.n %>%
  filter(!(pident < 98.0)) %>%
  select(asv_id, ASV_abundance, ospC, pident, mismatch, gapopen) %>%
  unique()

#  summarize the number of nucleotide mismatches within major allele groups 
ASV_mismatches <- ASV_BLAST.dat.nn %>%
  group_by(ospC) %>%
  summarize(mean=mean(mismatch), sd=sd(mismatch),
            min=min(mismatch), max=max(mismatch))


###################################################
## Distance matrix: ASVs and reference sequences ##
###################################################

# First remove ASV sequences ASV_171 and ASV_474 from ospC_ASV_align.selected
removesequences <- c("ASV_171:B_64b", "ASV_474:C_JD1")
ospC_ASV_align.selected.n <- ospC_ASV_align.selected[!rownames(ospC_ASV_align.selected) %in% removesequences, ]

# Compute distance matrix based on the number of nucleotide differences 
ospC_ASV_dist_matrix.selected <- dist.dna(ospC_ASV_align.selected.n, model = "raw",
                                          pairwise.deletion = TRUE, as.matrix = TRUE)
## Turn matrix into a dataframe and keep information containing the pairwise
## distance between each ASV sequence and its corresponding major allele reference
ospC_ASV_dist_matrix.selected.df <- as.data.frame.table(ospC_ASV_dist_matrix.selected) %>%
  dplyr::rename(ASV = Var1) %>%
  dplyr::rename(ospCref = Var2) %>%
  mutate(ASV.ospC = str_split_i(ASV, ":", 2)) %>%
  mutate(ASV = str_split_i(ASV, ":", 1)) %>%
  mutate(ospCref = str_split_i(ospCref, ";", 1)) %>%
  filter(str_detect(ASV, "^ASV")) %>%
  filter(!(str_detect(ospCref, "^ASV"))) %>%
  filter(ASV.ospC == ospCref) %>%
  filter(!(ASV == "ASV_171"), !(ASV == "ASV_474"))


# assign colors to ospC groups for graph 
# define colors:
colors.selected = data.frame(ospC = c("A", "B", "C", "D","E3","F","I","K","N","O"),
                             col= c("#007D34","#CEA262","#803E75", "#FFB300", 
                                    "#00538A","#C10020","#817066","#FF6800",
                                    "#001D34", "#F1758F"))

# Get metadata information on ASV abundance 
ASV_abundance <- ASV_BLAST.dat.n %>%
  select(asv_id, ASV_abundance) %>%
  unique()



# add colors to ospC_ASV_dist_matrix.selected 
ospC_ASV_samples.selected <- data.frame(sequence = row.names(ospC_ASV_dist_matrix.selected)) %>%
  mutate(ospC = paste0(sequence)) %>%
  mutate(ospC=gsub(";.*", "", ospC)) %>%
  mutate(ospC=gsub(".*:", "", ospC)) %>%
  mutate(ospC=gsub("_.*", "", ospC)) %>%
  mutate(type = ifelse(grepl(":", sequence), "ASV", "reference")) %>%
  left_join(colors.selected, by="ospC")  %>%
  mutate(asv_id= gsub(":.*", "", sequence)) %>%
  left_join(ASV_abundance, by="asv_id")  

## Run NMDS ## 
ospC_ASV_NMDS.selected <- metaMDS(ospC_ASV_dist_matrix.selected,k=2) #NMDS

print(ospC_ASV_NMDS.selected$stress) # Print stress score


## Plot NMDS with ggplot
# First extract sequence scores
ospC_ASV_NMDS.data.scores.selected  <- as.data.frame(scores(ospC_ASV_NMDS.selected ))

# Add a column for sequence names 
ospC_ASV_NMDS.data.scores.selected$sequence <- rownames(ospC_ASV_NMDS.data.scores.selected ) 

# Add rest of data created earlier 
ospC_ASV_NMDS.data.scores.selected.n <- ospC_ASV_NMDS.data.scores.selected %>%
  left_join(ospC_ASV_samples.selected, by="sequence")

ggplot() +
  geom_point(shape=24, size=5,alpha=1,data = subset(ospC_ASV_NMDS.data.scores.selected.n, 
                                                    type == "reference"), 
             aes(x=NMDS1,y=NMDS2, color=col)) +
  geom_point(alpha=0.6,shape=21,data = subset(ospC_ASV_NMDS.data.scores.selected.n, 
                                              type == "ASV"),
             aes(x=NMDS1,y=NMDS2, fill=col,color="black", size=3)) +
  scale_color_identity() +
  scale_fill_identity() +
  #scale_size_continuous(range = c(4, 9)) +
  geom_text(data = subset(ospC_ASV_NMDS.data.scores.selected.n, type == "reference"), 
            aes(x=NMDS1,y=NMDS2,label = ospC,color=col),vjust = -1.3, size = 5,
            alpha=1.0,fontface="bold") +
  theme_classic() +
  theme(text = element_text(size = 17),legend.position = "none") 



###########
## AMOVA ##
###########
# Use multiple sequence alignment created above with ospC reference sequences removed
# then calculate the distance matrix 
# Read in ospC reference and ASV alignment 


# Run amova with poppr; Sigma squared is the raw variance compenent for each hierarchical level
# to get the percentage of variance do sig2/sum(sig2)*100; Phi is the standardized
# population differentiaiton metric (the value is scaled into proportions to act
# similarly to Fst). Sigma squared asks how much variation is allocated to a particular level 
# while phi asks how geneically distant are the levels Algorithm description: First, the total variance is 
# calculated. Then, the variance components are calculated by summing the squared
# differences between the mean of each group and the global mean. The Phi 
# statistic is calculated as the ratio of the among-group variance to the total 
# variance. P-values are estimated by bootstrapping.

# turn MSA into poppr genid object 
ASV_align.n_genid <- DNAbin2genind(ASV_align.n)

## Assign strata to object
strata(ASV_align.n_genid) <- ASV_align_metadat

# Run AMOVA
amova_result <- poppr.amova(ASV_align.n_genid, hier = ~ospC,within = FALSE,
                            method = "pegas",nperm = 999)

# Get sigma2 values 
amova_result.sig2 <- setNames(amova_result$varcomp$sigma2, rownames(amova_result$varcomp))

# Get percentage of variance 
amova_result.sig2/sum(amova_result.sig2) *100
#    ospC     Error 
# 98.482804  1.517196 


##################################
## Within ospC allele diversity ##
##################################
# Calculate ASV richness within ospC major allele groups. Due to potential bias 
# in sequencing depth of a given allele group, I will randomly subsample sequence
# reads to a value slighly lower than the major allele with the lowest number of reads

## Step 1 get phyloseq object ##
# 1a. ASV table and convert to phyloseq otu format
asv_table_ospC <- ASV_BLAST.dat.n %>%
  select(sample, seq.read.no,asv_id,ospC) %>%
  filter(!(asv_id == "ASV_474"), !(asv_id == "ASV_171")) %>% #remove the two samples with high dissimilarity
  group_by(asv_id) %>%
  mutate(total.asv.reads=sum(seq.read.no)) %>% # Get the total number of reads for each ASV across samples
  select(ospC, asv_id, total.asv.reads) %>%
  unique() %>% # remove duplicates %>%
  pivot_wider(id_cols=asv_id,names_from=ospC, values_from=total.asv.reads) %>%
  mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
  column_to_rownames("asv_id")

asv_ospC_table <- otu_table(asv_table_ospC, taxa_are_rows=TRUE)  # convert to phyloseq otu format

phyloseq::sample_names(asv_ospC_table) # Sanity check 


## Step 2 phyloseq rarefy_even_depth #
# Run a for loop to randomly subsample a predefined number of reads from each sample.
# The number of subsampled reads will be 50 reads less than the minimum number of 
# reads across all individuals. I am using slighly less than the lowest sample read
# number so that sample will not have the same number of reads when randomly sampling.
# Each random subsample will have its own seed number. 

# After subsampling, I will calculate within ospC richness. This will be done by
# suming the total number of times an ASV was observed across each major allele. 
# I am using observations rather than total ASV reads as the obseervations were more
# likely to give me singletons, since an ASV observed once is not a singleton if it has more than 1 read

# 2a. Set the minimum number of reads to sample to; make it slighlty less than the minimum sample read depth 
(raremax.ospC <- (min(phyloseq::sample_sums(asv_ospC_table)) -50))

# 2b. For loop to ransomly subsample reads and calculate within ASV richness

rar.ospC.dat <- list() # Empty list to hold subsampled data

richness.ospC.dat <- list() # Empty list to hold richness data 

## Multiple iterations 
for (i in 1:1000) {
  
  seed.i <- paste0("12",i) # Define seed number 
  
  set.seed(paste0(seed.i))# Set random seed variable
  
  print(paste0("iteration: ", i," seed: ", seed.i))   # Print Progress 
  
  # STEP 1: rarefy_even_depth
  rar.ospC.i <-  rarefy_even_depth(otu_table(asv_ospC_table, taxa_are_rows=FALSE), sample.size = raremax.ospC,
                                   rngseed = FALSE, replace = FALSE) # no replacement and use preset seed number
  
  
  ASV_phylo.rar.ospC_long.i <- psmelt(rar.ospC.i) #save to dataframe format 
  
  # save ospC_ASV_rar.i to previously created rar.dat
  rar.ospC.dat[[i]] <- rar.ospC.i 
  
  # STEP 3: Manipulate ASV_phylo.rar_long.i to get ASV richness
  ospC_ASV_rar.ospC.i <- ASV_phylo.rar.ospC_long.i %>%
    dplyr::rename(ASV = OTU) %>%
    dplyr::rename(ospC = Sample) %>%
    filter(!(Abundance == "0")) %>%
    group_by(ospC) %>%
    mutate(richness = length(ASV)) %>%
    ungroup() %>%
    select(ospC, richness) %>%
    unique()  %>%
    mutate(iteration = paste0(i)) %>%
    mutate(random.seed = paste0(seed.i))
  
  
  richness.ospC.dat[[i]] <- ospC_ASV_rar.ospC.i
}



# 2c. Save for loop outputs as dataframes
rar.ospC.dat.n <- do.call(rbind,rar.ospC.dat)
richness.ospC.dat.n <- do.call(rbind, richness.ospC.dat)

mean.richness.ospC.dat.n <- richness.ospC.dat.n %>%
  group_by(ospC) %>%
  summarise(mean.richness = mean(richness), sd.richness = sd(richness))


# 3a. Create a data frame showing observed ASV richness, mean rarefied and sd richness
# and the relative frequency of ospC allele
ospC_relfreq <- ASV_BLAST.dat.n %>%
  group_by(ospC) %>% 
  mutate(observed.richness = length(unique(asv_id)))  %>% 
  ungroup () %>%
  select(sample, ospC,observed.richness) %>%
  unique() %>%
  group_by(ospC) %>%
  mutate(ospC.freq = length(unique(sample))) %>%
  ungroup() %>%
  mutate(ospC.freq.rel = (ospC.freq /(length(unique(sample))))) %>%
  select(ospC, ospC.freq, ospC.freq.rel,observed.richness) %>%
  unique() %>%
  left_join(mean.richness.ospC.dat.n, by ="ospC")


## Quantifiy relationship between ASV richness and frequency 
cor.test(ospC_relfreq$ospC.freq.rel, ospC_relfreq$mean.richness, method="spearman")
# Spearman's rank correlation rho


## Remove allele C which is an outlier and quantify relationship between ASV richness and frequency 
dat <- ospC_relfreq %>%
  filter(!(ospC == "C_JD1"))

cor.test(dat$ospC.freq.rel, dat$mean.richness, method="spearman")





























