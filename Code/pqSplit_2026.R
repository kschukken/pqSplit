#### pq Split vs Metocentric Aneuploidy Whole Chromosome #####
## Author: Klaske M. Schukken 

## updated from "Chrm.Aneu.Frequency_5.R" 
# Date started/updated: 2026.05.01, 2026.12.04

## look at TCGA, MSK data for whole chromosome or pq split data. 
## Survival curves

## The goal is to look at frequencies of pq split chromosomes and whole aneuploid chromosomes and 
## identify in what kind of tumors they occur (cofactors), identify survival differences and 
## investigate tissue specific and chromosome specific trends. 
## Finally, identify exceptions to the rule. 




#### Libraries #####
# Folders
## !! Update these locations to pathway where data was downloaded: 
# Folder with dependency datasets: 
Dependency<- "/Volumes/Schukken_SSD/Chromosome pq split/Code_Dependency"
# Folder with results: 
ResultsFile<- "/Volumes/Schukken_SSD/Chromosome pq split/Plots"


# Libraries and what I need them for: 
# General R and plots: 
#library(tidyverse) # Replace tidyverse with core packages: c('dplyr', 'ggplot2', 'tidyr', 'readr', 'purrr', 'stringr') because tidyverse crashes in code ocean
library(dplyr)    # lots of stuff
library(tidyr)    # lots of stuff
library(purrr)    # lots of stuff
library(stringr)  # lots of stuff
library(ggplot2)  # ggplot2 
library(ggpubr)   # ggplot2 additional stuff: ggbarplot, ggdensity, ggtext, etc.
library(reshape2) # melt

# reading files: 
library(readxl) # read_xls, read_xlsx
library("readr") # read_tsv

# Survival curves:
library(survival) # survival curves analysis. Surv Surv2, survdiff, coxph Hazard regression model
library(ggsurvfit) # survfit2, ggsurvfit, add_pvalue
library(survminer) # ggforest hazard ratio plot


#### Get Data #####
setwd(Dependency)



## TCGA
# 1-s2.0-S1535610818301119-mmc2.xlsx
# TCGA human tumor data, from Alison Taylor et al. (2018) 
# Genomic and Functional Approaches to Understanding Cancer Aneuploidy. 
# Volume 33, Issue 4, 9 April 2018, Pages 676-689.e3
# I removed the top row of Table S2, which was just the name, so the actual column names would be the headers. 
# Downloaded November 10, 2023
TCGA_Aneuploidy<- read_xls("1-s2.0-S1535610818301119-mmc2.xls") # 10,522 unique sample ID


# TCGA human tumor data, patient data
# Compiled by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Patient <- read.delim("TCGA-patients.tsv", header=TRUE, sep="\t") #10,953 unique patient ID


# TCGA human tumor data, Sample data
# Compiled by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Sample <- read.delim("TCGA-samples.tsv", header=TRUE, sep="\t") #10,967 unique SAMPLE_ID


# downloaded from c Bioportal 
# March 27, 2026
# https://www.cbioportal.org/results/download?case_set_id=all&gene_list=ERBB2&cancer_study_list=5c8a7d55e4b046111fee2296

TCGA_CDH1<- read.delim("CDH1 mRNA expression z-scores relative to all samples (log RNA Seq V2 RSEM).txt",  header=TRUE, sep="\t")
#TCGA_ESR1<- read.delim("ESR1 mRNA expression z-scores relative to all samples (log RNA Seq V2 RSEM).txt",  header=TRUE, sep="\t")
#TCGA_PGR<- read.delim("PGR mRNA expression z-scores relative to all samples (log RNA Seq V2 RSEM).txt",  header=TRUE, sep="\t")
#TCGA_HER2<- read.delim("HER2 mRNA expression z-scores relative to all samples (log RNA Seq V2 RSEM).txt",  header=TRUE, sep="\t")





#### MSK MET data 25k patient samples, primary and metastatic 
# Cite cBioPortal

#     Cerami et al. The cBio Cancer Genomics Portal: An Open Platform for Exploring Multidimensional Cancer Genomics Data. Cancer Discovery. May 2012 2; 401. PubMed.
# Gao et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci. Signal. 6, pl1 (2013). PubMed.
# de Bruijn et al. Analysis and Visualization of Longitudinal Genomic and Clinical Data from the AACR Project GENIE Biopharma Collaborative in cBioPortal. Cancer Res (2023). PubMed.
# MSK tumor tissue data per sample
MSK_Info <- read_tsv("msk_met_2021_clinical_data.tsv") #25775 `Sample ID`


# MSK tumor tissue data 
# aneuploidy data from Ryan Hagenson from Science paper where he split chromosome aneuploidy by arm 
#      Girish V. et al. (2021) Science DOI: 10.1126/science.adg4521
MSK_Aneuploidy <- read.csv("msk_met_2021_scores.csv") #25775 SAMPLE_ID






### Mutation data ### 
# these datasets are very large. 
# a subset of the full mutation file data has been uploaded to GitHub for reproducibility. 
# Full files cal also be used for further analysis. Full files must be downloaded from 
# respective data sources. 


# TCGA human tumor data, mutational data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
# Download full file for cBioPortal and merge all TCGA project files into one
# TCGA_Mutation <- read.delim("TCGA-mutations.tsv", header=TRUE, sep="\t")       # Full mutation file,   22,470 genes whole genome 
TCGA_Mutation <- read.csv("TCGA.Mutation.Subset.csv", header=TRUE)  #7,692 samples with mutations in subset of data
# Subset of mutations of interest. non-silent mutations. file small enough to upload to GitHub



# MSK mutation data
# from cBioportal MSK-MET data. merged files for all MSK-MET mutation data. 
# downloaded March 11, 2024
# MSK_Mutation <- read_tsv("data_mutations.txt") # Full mutation file 493 genes (small panel of genes) in 24,755 tumor samples
# 20,981 unique tumor sample barcodes/ sample IDs
MSK_Mutation <- read.csv("MSK.Mutation.Subset.csv",  header=TRUE) # 20,981 tumor samples
# Subset of mutations of interest. non-silent mutations. file small enough to upload to GitHub





### CHARM Scores ###
## From Devoli et al (2013) Supplementary Table #6 
# Davoli T, Xu A, Mengwasser K ...
# Cumulative Haploinsufficiency and Triplosensitivity Drive Aneuploidy Patterns and Shape the Cancer Genome
# Cell, 2013; 155, 948-962
## Charm scores are a measure of the number of Tumor Supressor Genes and Oncogenes on chromosome arms. 
## as a way to measure the median pro-growth or anti-growth effect of the chromosome. 
# sheet S6A has CHARM score based on all OG and TSG. 
# Sheet S6B has CHARM score based on top 300 TSG and top 250 OG. Used charm score from top 550 TSG/OG. 
CHARMscore<- read_xlsx("mmc6.xlsx", sheet = "Table S6B", skip =2) # skip header
# charm score based on frequency of TSG and weighted frequency of OG, and Essential genes on arm. 




# This is the code needed to generate list of tumors with number of indel mutations for TCGA and MSK :  
# get table of samples with number of indel mutations
# also get data frame of tumor samples with no indels: 
#    differentiate between samples with no info (NA) and samples with mutation info but no indels
# in order to make list on indels, get FULL mutation file from MSK-MET and TCGA: 
#TCGA.indel<- subset(TCGA_Mutation, Variant_Type %in% c("DEL", "INS")) 
#TCGA.indel<- as.data.frame(table(TCGA.indel$Tumor_Sample_Barcode))
#TCGA.Noindel<- as.data.frame(table(TCGA_Mutation$Tumor_Sample_Barcode))
#TCGA.Noindel<- subset(TCGA.Noindel, ! Var1 %in% TCGA.indel$Var1)
#TCGA.Noindel$Freq<- 0
#TCGA.indel<- rbind(TCGA.indel,TCGA.Noindel )
#write.csv(TCGA.indel, "TCGA.indel.csv")
TCGA.indel<- read.csv("TCGA.InDel.csv")


#MSK.indel<- subset(MSK_Mutation, Variant_Type %in% c("DEL", "INS")) 
#MSK.indel<- as.data.frame(table(MSK.indel$Tumor_Sample_Barcode))
#MSK.Noindel<- as.data.frame(table(MSK_Mutation$Tumor_Sample_Barcode))
#MSK.Noindel<- subset(MSK.Noindel, ! Var1 %in% MSK.indel$Var1)
#MSK.Noindel$Freq<- 0
#MSK.indel<- rbind(MSK.indel,MSK.Noindel )
#write.csv(MSK.indel, "MSK.indel.csv")
MSK.indel<- read.csv("MSK.InDel.csv")







#### Themes, Functions, Parameters ####
## Colors ##
# Chromosome gain = Red, "firebrick3", 
# Chromosome loss = Blue, "steelblue3"

# MSK    =    medium grey "grey40"
# TCGA   =    dark grey "grey10"

# MAWC= "#00BFC4", 
# pq Split="#F8766D" (cyanish, orange-redish) 



## Save plots to: ##
setwd(ResultsFile)


## Functions: ##
count_Whole <- function(row) {  sum(row %in% c("11", "-1-1"))}
count_Split <- function(row) {  sum(row %in% c("10", "-10", "01", "0-1", "1-1", "-11")) }
count_Eu <- function(row) {  sum(row %in% c("00")) }




## Parameters: ##
# Most Cancer Gene Census geness: Oncogenes and Tumor supressor genes 
# 30 genes from the top 50 mutated cancer genes from 
# https://www.nature.com/articles/s41467-021-26213-y
# Cancer gene mutation frequencies for the U.S. population, Nature, 2021
# Gaurav Mendiratta, Eugene Ke, Meraj Aziz, David Liarakos, Melinda Tong & Edward C. Stites 

genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
   ,"IDH1"
)

ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")


# generating mutation file subsets needed to run code: 
# This is the code needed to generate mutation subset data from the full mutation file: 
#TCGA.Mutation.Subset<- subset(TCGA_Mutation, Hugo_Symbol %in% genesOfFocus & !(Variant_Classification %in% ignoreMutations))
#write.csv(TCGA.Mutation.Subset, "TCGA.Mutation.Subset.csv")

#MSK_Mutation.Subset<- subset(MSK_Mutation, Hugo_Symbol %in% genesOfFocus & !(Variant_Classification %in% ignoreMutations))
#write.csv(MSK_Mutation.Subset, "MSK.Mutation.Subset.csv")

#CCLE_Mutations.Subset<- subset(CCLE_Mutations, Hugo_Symbol %in% genesOfFocus & !(Variant_Classification %in% ignoreMutations))
#write.csv(CCLE_Mutations.Subset, "DepMap.Mutation.Subset.csv")



## TCGA analysis ##
TCGA_AneuploidyNA0<-TCGA_Aneuploidy
TCGA_AneuploidyNA0[is.na(TCGA_AneuploidyNA0)] <- 0

TCGA_AneuploidyNA0$Aneu.AAWC<- rowSums(TCGA_AneuploidyNA0[,c("13q","14q","15q","21q","22q")])


TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_TP53WT <- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_TP53Mut) # all in list, remove from list



## MSK analysis ## 
MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_Info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_Aneuploid$SumAAWC<- rowSums(abs(MSK_Aneuploid[,c(27,28,29,40,41)]))
MSK_Aneuploid$SumAneu<- rowSums(abs(MSK_Aneuploid[,c(3:41)]))

MSK_TP53Mut<- unique(subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$"Tumor_Sample_Barcode")
MSK_TP53WT<- subset(MSK_Info, ! `Sample ID` %in% MSK_TP53Mut)$"Sample ID"








#### Calculate pq Split, MAWC, AAWC, neutral ##

## Calculate pq split subtype ("+-", "0-", etc) per dataset 
## then categorize pq subtypes as MAWC, pq split and neutral

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 

## TCGA data
MergeChrmTCGA<- data.frame(
  Chrm1 = paste0(TCGA_AneuploidyNA0$'1p', TCGA_AneuploidyNA0$'1q'),
  Chrm2 = paste0(TCGA_AneuploidyNA0$'2p', TCGA_AneuploidyNA0$'2q'),
  Chrm3 = paste0(TCGA_AneuploidyNA0$'3p', TCGA_AneuploidyNA0$'3q'),
  Chrm4 = paste0(TCGA_AneuploidyNA0$'4p', TCGA_AneuploidyNA0$'4q'),
  Chrm5 = paste0(TCGA_AneuploidyNA0$'5p', TCGA_AneuploidyNA0$'5q'),
  Chrm6 = paste0(TCGA_AneuploidyNA0$'6p', TCGA_AneuploidyNA0$'6q'),
  Chrm7 = paste0(TCGA_AneuploidyNA0$'7p', TCGA_AneuploidyNA0$'7q'),
  Chrm8 = paste0(TCGA_AneuploidyNA0$'8p', TCGA_AneuploidyNA0$'8q'),
  Chrm9 = paste0(TCGA_AneuploidyNA0$'9p', TCGA_AneuploidyNA0$'9q'),
  Chrm10 = paste0(TCGA_AneuploidyNA0$'10p', TCGA_AneuploidyNA0$'10q'),
  Chrm11 = paste0(TCGA_AneuploidyNA0$'11p', TCGA_AneuploidyNA0$'11q'),
  Chrm12 = paste0(TCGA_AneuploidyNA0$'12p', TCGA_AneuploidyNA0$'12q'),
  Chrm16 = paste0(TCGA_AneuploidyNA0$'16p', TCGA_AneuploidyNA0$'16q'),
  Chrm17 = paste0(TCGA_AneuploidyNA0$'17p', TCGA_AneuploidyNA0$'17q'),
  Chrm18 = paste0(TCGA_AneuploidyNA0$'18p', TCGA_AneuploidyNA0$'18q'),
  Chrm19 = paste0(TCGA_AneuploidyNA0$'19p', TCGA_AneuploidyNA0$'19q'),
  Chrm20 = paste0(TCGA_AneuploidyNA0$'20p', TCGA_AneuploidyNA0$'20q')
  
)

Arm.split.TCGA<- data.frame( 
  Type = c("Split.TCGA", "MAWC.TCGA", "Not.Aneuploid"), 
  Chrm1 = c(length(which(MergeChrmTCGA$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("00"))) ), 
  Chrm2 = c(length(which(MergeChrmTCGA$Chrm2 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("00"))) ), 
  Chrm3 = c(length(which(MergeChrmTCGA$Chrm3 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("00"))) ), 
  Chrm4 = c(length(which(MergeChrmTCGA$Chrm4 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("00"))) ), 
  Chrm5 = c(length(which(MergeChrmTCGA$Chrm5 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("00"))) ), 
  Chrm6 = c(length(which(MergeChrmTCGA$Chrm6 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("00"))) ), 
  Chrm7 = c(length(which(MergeChrmTCGA$Chrm7 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("00"))) ), 
  Chrm8 = c(length(which(MergeChrmTCGA$Chrm8 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("00"))) ), 
  Chrm9 = c(length(which(MergeChrmTCGA$Chrm9 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("-1-1", "11"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("00"))) ), 
  Chrm10 = c(length(which(MergeChrmTCGA$Chrm10 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("00"))) ), 
  Chrm11 = c(length(which(MergeChrmTCGA$Chrm11 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("00"))) ), 
  Chrm12 = c(length(which(MergeChrmTCGA$Chrm12 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("00"))) ), 
  Chrm16 = c(length(which(MergeChrmTCGA$Chrm16 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("00"))) ), 
  Chrm17 = c(length(which(MergeChrmTCGA$Chrm17 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("00"))) ), 
  Chrm18 = c(length(which(MergeChrmTCGA$Chrm18 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("00"))) ), 
  Chrm19 = c(length(which(MergeChrmTCGA$Chrm19 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("00"))) ), 
  Chrm20 = c(length(which(MergeChrmTCGA$Chrm20 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("-1-1", "11"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("00"))) )
)

MergeChrmTCGA$Aneu.WholeChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Whole)
MergeChrmTCGA$Aneu.SplitChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Split)
MergeChrmTCGA$Eu.notAn <- apply(MergeChrmTCGA[, 1:17], 1, count_Eu)

MergeChrmTCGA$PercentOnANSplit<- MergeChrmTCGA$Aneu.SplitChrm/(MergeChrmTCGA$Aneu.SplitChrm + MergeChrmTCGA$Aneu.WholeChrm)
MergeChrmTCGA$PercentSplit<- MergeChrmTCGA$Aneu.SplitChrm/17
MergeChrmTCGA$PercentWhole<- MergeChrmTCGA$Aneu.WholeChrm/17


MergeChrmTCGA$SplitCategory<- NA
for (i in 1:length(MergeChrmTCGA$SplitCategory)){
  if(MergeChrmTCGA$Aneu.SplitChrm[i] == 0){
    MergeChrmTCGA$SplitCategory[i]<- "No pq split"
  } else if (MergeChrmTCGA$Aneu.SplitChrm[i] < 3){
    MergeChrmTCGA$SplitCategory[i]<- "low pq split (1-2)"
  } else if (MergeChrmTCGA$Aneu.SplitChrm[i] < 7){
    MergeChrmTCGA$SplitCategory[i]<- "med pq split (3-6)"
  } else{
    MergeChrmTCGA$SplitCategory[i]<- "high pq split (7+)"
  }
}

MergeChrmTCGA$WholeCategory<- NA
for (i in 1:length(MergeChrmTCGA$WholeCategory)){
  if(MergeChrmTCGA$Aneu.WholeChrm[i] == 0){
    MergeChrmTCGA$WholeCategory[i]<- "No MAWC"
  } else if (MergeChrmTCGA$Aneu.WholeChrm[i] < 3){
    MergeChrmTCGA$WholeCategory[i]<- "low MAWC (1-2)"
  } else if (MergeChrmTCGA$Aneu.WholeChrm[i] < 7){
    MergeChrmTCGA$WholeCategory[i]<- "med MAWC (3-6)"
  } else{
    MergeChrmTCGA$WholeCategory[i]<- "high MAWC (7+)"
  }
}

MergeChrmTCGA$CountAcro<- rowSums(abs(TCGA_AneuploidyNA0[,c("13q" ,"14q", "15q" ,"21q" ,"22q" )])) # number of aneuploid acrocentric chromosomes
MergeChrmTCGA$AcroCategory<- NA
for (i in 1:length(MergeChrmTCGA$AcroCategory)){
  if(MergeChrmTCGA$CountAcro[i] == 0){
    MergeChrmTCGA$AcroCategory[i]<- "No Acro"
  } else if (MergeChrmTCGA$CountAcro[i] < 3){
    MergeChrmTCGA$AcroCategory[i]<- "Low Acro (1-2)"
  } else{
    MergeChrmTCGA$AcroCategory[i]<- "Medium Acro (3-5)"
  }
}
MergeChrmTCGA$AcroCategory<- factor(MergeChrmTCGA$AcroCategory, 
                                              levels = c("No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"))


MergeChrmTCGA$Sample <- TCGA_AneuploidyNA0$Sample
MergeChrmTCGA$`AneuploidyScore(AS)` <- TCGA_AneuploidyNA0$`AneuploidyScore(AS)`


write.csv(MergeChrmTCGA, "SD1_TCGA_Chrmpq_split.csv")
# Supplementary data 1




# MSK
MergeChrmMSK<- data.frame(
  Chrm1 = paste0(MSK_Aneuploidy$X1p, MSK_Aneuploidy$X1q),
  Chrm2 = paste0(MSK_Aneuploidy$X2p, MSK_Aneuploidy$X2q),
  Chrm3 = paste0(MSK_Aneuploidy$X3p, MSK_Aneuploidy$X3q),
  Chrm4 = paste0(MSK_Aneuploidy$X4p, MSK_Aneuploidy$X4q),
  Chrm5 = paste0(MSK_Aneuploidy$X5p, MSK_Aneuploidy$X5q),
  Chrm6 = paste0(MSK_Aneuploidy$X6p, MSK_Aneuploidy$X6q),
  Chrm7 = paste0(MSK_Aneuploidy$X7p, MSK_Aneuploidy$X7q),
  Chrm8 = paste0(MSK_Aneuploidy$X8p, MSK_Aneuploidy$X8q),
  Chrm9 = paste0(MSK_Aneuploidy$X9p, MSK_Aneuploidy$X9q),
  Chrm10 = paste0(MSK_Aneuploidy$X10p, MSK_Aneuploidy$X10q),
  Chrm11 = paste0(MSK_Aneuploidy$X11p, MSK_Aneuploidy$X11q),
  Chrm12 = paste0(MSK_Aneuploidy$X12p, MSK_Aneuploidy$X12q),
  Chrm16 = paste0(MSK_Aneuploidy$X16p, MSK_Aneuploidy$X16q),
  Chrm17 = paste0(MSK_Aneuploidy$X17p, MSK_Aneuploidy$X17q),
  Chrm18 = paste0(MSK_Aneuploidy$X18p, MSK_Aneuploidy$X18q),
  Chrm19 = paste0(MSK_Aneuploidy$X19p, MSK_Aneuploidy$X19q), 
  Chrm20 = paste0(MSK_Aneuploidy$X20p, MSK_Aneuploidy$X20q)
  
)

Arm.split.MSK<- data.frame( 
  Type = c("Split.MSK", "MAWC.MSK", "Not.Aneuploid"), 
  Chrm1 = c(length(which(MergeChrmMSK$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("00"))) ), 
  Chrm2 = c(length(which(MergeChrmMSK$Chrm2 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("00"))) ), 
  Chrm3 = c(length(which(MergeChrmMSK$Chrm3 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("00"))) ), 
  Chrm4 = c(length(which(MergeChrmMSK$Chrm4 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("00"))) ), 
  Chrm5 = c(length(which(MergeChrmMSK$Chrm5 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("00"))) ), 
  Chrm6 = c(length(which(MergeChrmMSK$Chrm6 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("00"))) ), 
  Chrm7 = c(length(which(MergeChrmMSK$Chrm7 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("00"))) ), 
  Chrm8 = c(length(which(MergeChrmMSK$Chrm8 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("00"))) ), 
  Chrm9 = c(length(which(MergeChrmMSK$Chrm9 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("-1-1", "11"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("00"))) ), 
  Chrm10 = c(length(which(MergeChrmMSK$Chrm10 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("00"))) ), 
  Chrm11 = c(length(which(MergeChrmMSK$Chrm11 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("00"))) ), 
  Chrm12 = c(length(which(MergeChrmMSK$Chrm12 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("00"))) ), 
  Chrm16 = c(length(which(MergeChrmMSK$Chrm16 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("00"))) ), 
  Chrm17 = c(length(which(MergeChrmMSK$Chrm17 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("00"))) ), 
  Chrm18 = c(length(which(MergeChrmMSK$Chrm18 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("00"))) ), 
  Chrm19 = c(length(which(MergeChrmMSK$Chrm19 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("00"))) ), 
  Chrm20 = c(length(which(MergeChrmMSK$Chrm20 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("-1-1", "11"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("00"))) )
)



MergeChrmMSK$Aneu.WholeChrm <- apply(MergeChrmMSK[, 1:17], 1, count_Whole)
MergeChrmMSK$Aneu.SplitChrm <- apply(MergeChrmMSK[, 1:17], 1, count_Split)
MergeChrmMSK$Eu.notAn <- apply(MergeChrmMSK[, 1:17], 1, count_Eu)

MergeChrmMSK$PercentOnANSplit<- MergeChrmMSK$Aneu.SplitChrm/(MergeChrmMSK$Aneu.SplitChrm + MergeChrmMSK$Aneu.WholeChrm)
MergeChrmMSK$PercentSplit<- MergeChrmMSK$Aneu.SplitChrm/17
MergeChrmMSK$PercentWhole<- MergeChrmMSK$Aneu.WholeChrm/17


MergeChrmMSK$SplitCategory<- NA
for (i in 1:length(MergeChrmMSK$SplitCategory)){
  if(MergeChrmMSK$Aneu.SplitChrm[i] == 0){
    MergeChrmMSK$SplitCategory[i]<- "No pq split"
  } else if (MergeChrmMSK$Aneu.SplitChrm[i] < 3){
    MergeChrmMSK$SplitCategory[i]<- "low pq split (1-2)"
  } else if (MergeChrmMSK$Aneu.SplitChrm[i] < 7){
    MergeChrmMSK$SplitCategory[i]<- "med pq split (3-6)"
  } else{
    MergeChrmMSK$SplitCategory[i]<- "high pq split (7+)"
  }
}

MergeChrmMSK$WholeCategory<- NA
for (i in 1:length(MergeChrmMSK$WholeCategory)){
  if(MergeChrmMSK$Aneu.WholeChrm[i] == 0){
    MergeChrmMSK$WholeCategory[i]<- "No MAWC"
  } else if (MergeChrmMSK$Aneu.WholeChrm[i] < 3){
    MergeChrmMSK$WholeCategory[i]<- "low MAWC (1-2)"
  } else if (MergeChrmMSK$Aneu.WholeChrm[i] < 7){
    MergeChrmMSK$WholeCategory[i]<- "med MAWC (3-6)"
  } else{
    MergeChrmMSK$WholeCategory[i]<- "high MAWC (7+)"
  }
}

MergeChrmMSK$CountAcro<- rowSums(abs(MSK_Aneuploidy[,c("X13q" ,"X14q", "X15q" ,"X21q" ,"X22q" )])) # number of aneuploid acrocentric chromosomes
MergeChrmMSK$AcroCategory<- NA
for (i in 1:length(MergeChrmMSK$AcroCategory)){
  if(MergeChrmMSK$CountAcro[i] == 0){
    MergeChrmMSK$AcroCategory[i]<- "No Acro"
  } else if (MergeChrmMSK$CountAcro[i] < 3){
    MergeChrmMSK$AcroCategory[i]<- "Low Acro (1-2)"
  } else{
    MergeChrmMSK$AcroCategory[i]<- "Medium Acro (3-5)"
  }
}
MergeChrmMSK$AcroCategory<- factor(MergeChrmMSK$AcroCategory, 
                                    levels = c("No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"))


MergeChrmMSK$SAMPLE_ID <- MSK_Aneuploidy$SAMPLE_ID
#MergeChrmMSK$PATIENT_ID <- MSK_Aneuploidy$PATIENT_ID
MergeChrmMSK$AneuScore <- MSK_Aneuploidy$AneuScore

write.csv(MergeChrmMSK, "SD1_MSK_Chrmpq_split.csv")
# Supplementary Data 1



#### Aneuploidy per dataset #####
   ##### Relative gain /loss per chromosome arm, per dataset ####

TCGA.MSK_Aneuploid<- rbind(c("TCGA Tumor", as.numeric(colMeans(TCGA_AneuploidyNA0[,14:52], na.rm=TRUE ))), c("MSK Tumor", as.numeric(colMeans(MSK_Aneuploid[,3:41], na.rm=TRUE )) )) 


TCGA.MSK_Aneuploid<- as.data.frame(TCGA.MSK_Aneuploid)
colnames(TCGA.MSK_Aneuploid)<- c("Database",
                                        "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                        "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                        "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TCGA.MSK_Aneuploid[, 2:40] <- sapply(TCGA.MSK_Aneuploid[, 2:40], as.character)
TCGA.MSK_Aneuploid[, 2:40] <- sapply(TCGA.MSK_Aneuploid[, 2:40], as.numeric)
TCGA.MSK_Aneuploid_melt<- melt(TCGA.MSK_Aneuploid) 
TCGA.MSK_Aneuploid_melt$variable <- factor(TCGA.MSK_Aneuploid_melt$variable, level = unique(rev(TCGA.MSK_Aneuploid_melt$variable)))

ggplot(TCGA.MSK_Aneuploid_melt, aes(x= Database, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Database") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.5, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_MSK.TCGA.pdf
# 7x6, portrait

# for comparison to other heatmaps, limits at -1 to 1: 
ggplot(TCGA.MSK_Aneuploid_melt, aes(x= Database, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Database") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_MSK.TCGA_Lim1.1.pdf
# 6x5 


colMeans(TCGA.MSK_Aneuploid[,2:40])


## Percent chromosome arms that are aneuploid total: 

# TCGA
AllChrm.TCGA<-0
AneuploidChrm.TCGA<- 0
for (i in 14:52){
  AneuploidChrm.TCGA<- AneuploidChrm.TCGA+ sum(table(TCGA_AneuploidyNA0[,i])[c(1,3)])
  AllChrm.TCGA<- AllChrm.TCGA + sum(table(TCGA_AneuploidyNA0[,i]))
}
AneuploidChrm.TCGA/ AllChrm.TCGA 
#25.7% of TCGA chrm arms are aneuploid (NA= 0)


# MSK
AllChrm.MSK<-0
AneuploidChrm.MSK<- 0
for (i in 3:41){
  AneuploidChrm.MSK<- AneuploidChrm.MSK+ sum(table(MSK_Aneuploidy[,i])[c(1,3)])
  AllChrm.MSK<- AllChrm.MSK + sum(table(MSK_Aneuploidy[,i]))
}
AneuploidChrm.MSK/ AllChrm.MSK 
#16.9% of MSK chrm arms are aneuploid 



   ##### Frequency of pq Split correlates with chromosome size #### 


# Now make ChiSquare.Chrm where we have chromosome, percent of aneuploid chromosomes that are split (arms have different ploidy)
# per dataset, and the chi-squared test to see if rate of pq split is significantly different
# Chi squared test p-value is bonferroni corrected. 
# In this test I am only looking at cells that have an aneupoid chromosome 1 or chrm 1 arm. 
ChiSquare.Chrm<- data.frame(Chrm = c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20), 
                            MSK.Split = NA, # number of split chromosomes divided by number of total Aneuploid
                            TCGA.Split = NA, # number of split chromosomes divided by number of total Aneuploid
                            ratio.MSK = NA, #pqsplit/MAWC ratio for chromosome
                            ratio.TCGA = NA, #pqsplit/MAWC ratio for chromosome
                            ChiSquared.TCGA.MSK.P = NA)  # Bonferroni correction to chi squared test
for (i in 2:18){
  ChiTest<- chisq.test(data.frame(Arm.split.TCGA[1:2,i], Arm.split.MSK[1:2,i])) 
  ChiSquare.Chrm$MSK.Split[i-1]<- 100*(Arm.split.MSK[1,i]/sum(Arm.split.MSK[1:2,i]))
  ChiSquare.Chrm$TCGA.Split[i-1]<- 100*(Arm.split.TCGA[1,i]/sum(Arm.split.TCGA[1:2,i]))
  ChiSquare.Chrm$ratio.MSK[i-1]<- Arm.split.MSK[1,i]/Arm.split.MSK[2,i]
  ChiSquare.Chrm$ratio.TCGA[i-1]<- Arm.split.TCGA[1,i]/Arm.split.TCGA[2,i] #split/MAWC
  ChiSquare.Chrm$ChiSquared.TCGA.MSK.P[i-1]<- ChiTest$p.value*17 
}

ChiSquare.Chrm
ChiSquare.Chrm$MSK.More.armseparationTCGA<- ChiSquare.Chrm$MSK.Split > ChiSquare.Chrm$TCGA.Split

# Where Chrm = chromosome number, looking only at autosomal chromosomes with substantial p and q arms. 
# TCGA.Split percent of chromosomes in TCGA that have different p and q chromosome arm numbers
# ChiSquared.P chi-squared p-value testing difference in number of chromosomes split vs cis-aneuploid. Bonferroni corrected.

#  TCGA,  MSK
ChiSquare.Chrm
#Chrm MSK.Split TCGA.Split ChiSquared.TCGA.MSK.P MSK.More.armseparationTCGA
#1     1  88.41867   85.80106          2.679360e-03                       TRUE
#2     2  58.61958   53.99038          1.818995e-02                       TRUE
#3     3  72.76822   74.33699          1.827948e+00                      FALSE
#4     4  44.46733   46.22356          1.966573e+00                      FALSE
#5     5  73.23420   69.40541          7.947484e-04                       TRUE
#6     6  74.67050   67.04406          1.379463e-13                       TRUE
#7     7  47.50583   41.67943          1.466949e-07                       TRUE
#8     8  75.34202   75.31295          1.676349e+01                       TRUE
#9     9  40.89075   52.80619          8.051939e-31                      FALSE
#10   10  49.78920   46.54142          5.807216e-02                       TRUE
#11   11  58.32944   57.39072          7.456940e+00                       TRUE
#12   12  64.76390   56.28680          3.016999e-12                       TRUE
#13   16  55.80655   61.96874          3.832215e-08                      FALSE
#14   17  72.93401   71.65775          2.542113e+00                       TRUE
#15   18  22.78003   44.78976         1.338510e-124                      FALSE
#16   19  51.16965   61.52256          2.131873e-17                      FALSE
#17   20  33.02426   42.15897          5.494442e-19                      FALSE



Chrm.M.T.Melt<-melt(ChiSquare.Chrm[,c(1,2,3)], id.vars="Chrm")
ggplot(Chrm.M.T.Melt, aes(x=as.factor(Chrm), y=value, fill= variable))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=25)+
  geom_hline(yintercept=50)+
  geom_hline(yintercept=75)+
  geom_hline(yintercept=100)+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("grey85","grey50"))+
  xlab("Chromosome")+
  ylab("Aneuploid chromosome\narm split (%)")+
  theme_classic()
# plot.Freq.ChrmSplit.MSK.TCGA_color2.pdf
# 8x4



# Does Chrm arm separation correlate with chromosome size? 
# chromosome sized from NIH Human Genome Assembly GRCh38.p14
# https://www.ncbi.nlm.nih.gov/grc/human/data
# size in millions fo basepairs
ChiSquare.Chrm$ChrmLength<- c(248.956422, 242.193529, 198.295559, 190.214555, 181.538259, 170.805979, 
                              159.345973, 145.138636, 138.394717, 133.797422, 135.086622, 133.275309, 
                              90.338345, 83.257441, 80.373285, 58.617616, 64.444167)

cor.test(ChiSquare.Chrm$MSK.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson')   # p-value = 0.028, r= 0.5308361 --> corrected for number of test NS
cor.test(ChiSquare.Chrm$TCGA.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson')  # p-value = 0.1664, r= 0.3515513 -->  NS

# No. splitting does not correlate with chromosome size
ChiSquare.Chrm$Chrm<- factor(ChiSquare.Chrm$Chrm, levels= ChiSquare.Chrm$Chrm)
ChiSquare.Chrm.melt<-melt(ChiSquare.Chrm[,c(1,2,3,7)])
ChiSquare.Chrm.melt$Length<- c(248.956422, 242.193529, 198.295559, 190.214555, 181.538259, 170.805979, 
                               159.345973, 145.138636, 138.394717, 133.797422, 135.086622, 133.275309, 
                               90.338345, 83.257441, 80.373285, 58.617616, 64.444167, 
                               248.956422, 242.193529, 198.295559, 190.214555, 181.538259, 170.805979, 
                               159.345973, 145.138636, 138.394717, 133.797422, 135.086622, 133.275309, 
                               90.338345, 83.257441, 80.373285, 58.617616, 64.444167)


ggplot(ChiSquare.Chrm.melt, aes(x=Length, y=value))+ #MSK
  geom_smooth(method="lm", col="black") +
  geom_point(aes(shape = variable), size=2)+
  xlab("Chromosome length (million bp)")+
  ylab("Percent of aneuploid chromosomes pq split (%)")+
  theme_classic()
# plot.ChrmSplit.TCGA.MSK_ChrmLength.pdf
# 5x4

cor.test(ChiSquare.Chrm.melt$value, ChiSquare.Chrm.melt$Length, method = 'pearson')  
# both: p-value = 0.00776, r= 0.4488 -->  Significant!! (without depmap!)  (both)


cor.test(ChiSquare.Chrm$MSK.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson')   
# MSK: p-value = 0.028, r= 0.5308361 --> corrected for number of test NS
cor.test(ChiSquare.Chrm$TCGA.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson')  
# TCGA: p-value = 0.1664, r= 0.3515513 -->  NS



ChiSquare.ratio.melt<-melt(ChiSquare.Chrm[,c(1,4,5,7)])
ChiSquare.ratio.melt$Length<- c(248.956422, 242.193529, 198.295559, 190.214555, 181.538259, 170.805979, 
                               159.345973, 145.138636, 138.394717, 133.797422, 135.086622, 133.275309, 
                               90.338345, 83.257441, 80.373285, 58.617616, 64.444167, 
                               248.956422, 242.193529, 198.295559, 190.214555, 181.538259, 170.805979, 
                               159.345973, 145.138636, 138.394717, 133.797422, 135.086622, 133.275309, 
                               90.338345, 83.257441, 80.373285, 58.617616, 64.444167)
ggplot(ChiSquare.ratio.melt, aes(x=Length, y=log2(value)))+ #MSK
  geom_smooth(method="lm", col="black") +
  geom_point(aes(shape = variable), size=2)+
  xlab("Chromosome length (million bp)")+
  ylab("log2(pq Split:MAWC ratio)")+
  theme_classic()
# plot.ChrmSplit.TCGA.MSK_ChrmLength.pdf
# 5x4

cor.test( log2(ChiSquare.ratio.melt$value), ChiSquare.ratio.melt$Length, method = 'pearson')  
# both: p-value = 0.004406, r= 0.4762963 -->  Significant!!
cor.test(log2(ChiSquare.Chrm$ratio.MSK), ChiSquare.Chrm$ChrmLength, method = 'pearson')   
# MSK: p-value = 0.02096, r= 0.5542329 --> corrected for number of test NS
cor.test(log2(ChiSquare.Chrm$ratio.TCGA), ChiSquare.Chrm$ChrmLength, method = 'pearson')  
# TCGA: p-value = 0.1276, r= 0.3844595 -->  NS




   ##### Ratio pq split to MAWC                                     (Figure 4G, Sup Fig 4G) ####


# calculate ratio of pq split / MAWC per dataset per chromosome 
Arm.split.all<- rbind(Arm.split.MSK, Arm.split.TCGA)
Arm.split.all <- setNames(data.frame(t(Arm.split.all[,-1])), Arm.split.all[,1])
Arm.split.all$Chromosome<- rownames(Arm.split.all)
Arm.split.all$R.SplitWhole.MSK<- Arm.split.all$Split.MSK/Arm.split.all$MAWC.MSK
Arm.split.all$R.SplitWhole.TCGA<- Arm.split.all$Split.MSK/Arm.split.all$MAWC.TCGA

# prep data for ggplot:
Arm.split.all.Melt<-melt(Arm.split.all[,c(7,8,9)])
Arm.split.all.Melt$Chromosome<- factor(Arm.split.all.Melt$Chromosome, levels= Arm.split.all.Melt$Chromosome[1:17])
ggplot(Arm.split.all.Melt, aes(x=as.factor(Chromosome), y=value, fill= variable))+
  geom_hline(yintercept=c(0,1/4,1/2,1,2,4,10))+
  scale_y_log10()+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("grey70", "grey20"))+
  xlab("Chromosome")+
  ylab("Ratio: pq Split : MAWC")+
  theme_classic()
# plot.ChrmSplit.Ratio.MSK.TCGA.pdf
# 8x4



## Plot MSK number split & number whole
Arm.split.MSK2 <- setNames(data.frame(t(Arm.split.MSK[,-1])), Arm.split.MSK[,1])
Arm.split.MSK2$Chromosome<- rownames(Arm.split.MSK2)
Arm.split.MSK2$NumSplit<- Arm.split.MSK2$Split.MSK/(Arm.split.MSK2$Split.MSK+Arm.split.MSK2$MAWC.MSK + Arm.split.MSK2$Not.Aneuploid)
Arm.split.MSK2$NumMAWC<- Arm.split.MSK2$MAWC.MSK/(Arm.split.MSK2$Split.MSK+Arm.split.MSK2$MAWC.MSK + Arm.split.MSK2$Not.Aneuploid)
Arm.split.MSK2$ratioSplitWhole<- Arm.split.MSK2$Split.MSK/Arm.split.MSK2$MAWC.MSK

Arm.split.MSK2.Melt<-melt(Arm.split.MSK2[,c(4,5,6)])
Arm.split.MSK2.Melt$Chromosome<- factor(Arm.split.MSK2.Melt$Chromosome, levels= Arm.split.MSK2.Melt$Chromosome[1:17])

pdf("Fig4I.pdf", width = 8, height = 4)
plot(
ggplot(Arm.split.MSK2.Melt, aes(x=as.factor(Chromosome), y=value*100, fill= variable))+
  geom_hline(yintercept=c(0,5,10,15,20,25), color="grey50")+
  geom_col(position = "dodge")+
  xlab("Chromosome")+
  ylab("Percent of tumors\nwith aneuploid chromosome")+
  theme_classic()
) 
dev.off()
# plot.PerChrm.countsplitwhole.MSK.pdf
# 8x4
#Figure 4H

## MSK ratio of split to whole
Arm.split.MSK3.Melt<- melt(Arm.split.MSK2[,c(4,7)])
Arm.split.MSK3.Melt$Chromosome<- factor(Arm.split.MSK3.Melt$Chromosome, levels= Arm.split.MSK3.Melt$Chromosome[1:17])

pdf("Fig4I_2.pdf", width = 5, height = 4)
plot(
ggplot(Arm.split.MSK3.Melt, aes(y=variable, x=Chromosome, fill= value))+
  geom_tile()+
  xlab("")+  ylab("")+
  #scale_fill_gradient2(low="#619CFF", mid = "white", high="#00BA38", midpoint=0,  limits=c(0.25,8),
  #                     trans = "log10", name="Percent of \naneuploid\n chm. pq split") +
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4",
                       midpoint=0,  limits=c(0.25,8),
                       trans = "log10", 
                       name="Percent of \naneuploid\n chm. pq split") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.perChrm.RatioSplitWhole.MSK.pdf
# 8x4
# Figure 4H ratio

MSK.pqMAWC.perchrm<- data.frame (ratioSplitWhole = numeric(), 
                                 pvalue.bonferroni = numeric())
for (i in 2:18){
  x<- chisq.test( data.frame( Arm.split.MSK[1:2,i], rowMeans(Arm.split.MSK[1:2,2:18]) ))
  MSK.pqMAWC.perchrm<- rbind (MSK.pqMAWC.perchrm, data.frame (ratioSplitWhole = Arm.split.MSK[1,i]/ Arm.split.MSK[2,i], #split to MAWC ratio
                                                              pvalue.bonferroni = x$p.value* 17 )) #Bonferroni corrected chi squared pvalue))
}
MSK.pqMAWC.perchrm$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
MSK.pqMAWC.perchrm




## Plot TCGA number split whole
Arm.split.TCGA2 <- setNames(data.frame(t(Arm.split.TCGA[,-1])), Arm.split.TCGA[,1])
Arm.split.TCGA2$Chromosome<- rownames(Arm.split.TCGA2)
Arm.split.TCGA2$NumSplit<- Arm.split.TCGA2$Split.TCGA/(Arm.split.TCGA2$Split.TCGA+Arm.split.TCGA2$MAWC.TCGA + Arm.split.TCGA2$Not.Aneuploid)
Arm.split.TCGA2$NumMAWC<- Arm.split.TCGA2$MAWC.TCGA/(Arm.split.TCGA2$Split.TCGA+Arm.split.TCGA2$MAWC.TCGA + Arm.split.TCGA2$Not.Aneuploid)
Arm.split.TCGA2$ratioSplitWhole<- Arm.split.TCGA2$Split.TCGA/Arm.split.TCGA2$MAWC.TCGA

Arm.split.TCGA2.Melt<-melt(Arm.split.TCGA2[,c(4,5,6)])
Arm.split.TCGA2.Melt$Chromosome<- factor(Arm.split.TCGA2.Melt$Chromosome, levels= Arm.split.TCGA2.Melt$Chromosome[1:17])

pdf("FigS4I_TCGA_Count.pdf", width = 5, height = 4)
plot(
ggplot(Arm.split.TCGA2.Melt, aes(x=as.factor(Chromosome), y=value*100, fill= variable))+
  geom_hline(yintercept=c(0,5,10,15,20,25), color="grey50")+
  #scale_y_log10()+
  geom_col(position = "dodge")+
  #scale_fill_manual(values=c("#619CFF","#00BA38"))+
  xlab("Chromosome")+
  ylab("Percent of tumors\nwith aneuploid chromosome")+
  theme_classic()
)
dev.off()
# plot.PerChrm.countsplitwhole.TCGA.pdf
# 8x4
# Sup. Figure 4G

## ratio of split to whole TCGA
Arm.split.TCGA3.Melt<-melt(Arm.split.TCGA2[,c(4,7)])
Arm.split.TCGA3.Melt$Chromosome<- factor(Arm.split.TCGA3.Melt$Chromosome, levels= Arm.split.TCGA3.Melt$Chromosome[1:17])

pdf("FigS4I_Ratio.pdf", width = 8, height = 4)
plot(
ggplot(Arm.split.TCGA3.Melt, aes(y=variable, x=Chromosome, fill= value))+
  geom_tile()+
  xlab("")+  ylab("")+
  #scale_fill_gradient2(low="#619CFF", mid = "white", high="#00BA38", midpoint=0,  limits=c(0.25,8),
  #                     trans = "log10", name="Percent of \naneuploid\n chm. pq split") +
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4",
                       midpoint=0,  limits=c(0.25,10),
                       trans = "log10", 
                       name="pq Split:MAWC ratio") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.perChrm.RatioSplitWhole.TCGA.pdf 
# 8x4
# Sup. Figure 4G

TCGA.pqMAWC.perchrm<- data.frame (ratioSplitWhole = numeric(), 
                                 pvalue.bonferroni = numeric())
for (i in 2:18){
  x<- chisq.test( data.frame( Arm.split.TCGA[1:2,i], rowMeans(Arm.split.TCGA[1:2,2:18]) ))
  TCGA.pqMAWC.perchrm<- rbind (TCGA.pqMAWC.perchrm, data.frame (ratioSplitWhole = Arm.split.MSK[1,i]/ Arm.split.MSK[2,i], #split to MAWC ratio
                                                              pvalue.bonferroni = x$p.value* 17 )) #Bonferroni corrected chi squared pvalue))
}
TCGA.pqMAWC.perchrm$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
TCGA.pqMAWC.perchrm





   ##### Mean number MAWC, AAWC & pq split gain/loss per dataset:   (Figure 1C) ####

# I want to see number of chromosomes that are whole vs. split vs. one armed gain and loss per dataset. 



# MSK
#  count gains and losses (per 2-sided arm) as either whole or arm level gains or losses
MSK.WholeSplit.GainLoss<- data.frame( 
  Type = c("pq Split Gain", "pq Split Loss", "pq Split Gain&Loss", 
           "Whole Chrm Gain", "Whole Chrm Loss",
           "Gain Acrocentric","Loss Acrocentric", "Not Aneuploid"), 
  
  Chrm1 = c(length(which(MergeChrmMSK$Chrm1 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm1 %in% c("00")))  ),
  
  Chrm2 = c(length(which(MergeChrmMSK$Chrm2 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm2 %in% c("00")))  ),
  
  Chrm3 = c(length(which(MergeChrmMSK$Chrm3 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm3 %in% c("00")))  ),
  
  Chrm4 = c(length(which(MergeChrmMSK$Chrm4 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm4 %in% c("00")))  ),
  
  Chrm5 = c(length(which(MergeChrmMSK$Chrm5 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm5 %in% c("00")))  ),
  
  Chrm6 = c(length(which(MergeChrmMSK$Chrm6 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm6 %in% c("00")))  ),
  
  Chrm7 = c(length(which(MergeChrmMSK$Chrm7 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm7 %in% c("00")))  ),
  
  Chrm8 = c(length(which(MergeChrmMSK$Chrm8 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm8 %in% c("00")))  ),
  
  Chrm9 = c(length(which(MergeChrmMSK$Chrm9 %in% c("10",  "01"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("-11","1-1"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("11"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("-1-1"))), 
            0,0,
            length(which(MergeChrmMSK$Chrm9 %in% c("00")))  ),
  
  Chrm10 = c(length(which(MergeChrmMSK$Chrm10 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm10 %in% c("00")))  ),
  
  Chrm11 = c(length(which(MergeChrmMSK$Chrm11 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm11 %in% c("00")))  ),
  
  Chrm12 = c(length(which(MergeChrmMSK$Chrm12 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm12 %in% c("00")))  ),
  
  Chrm13 = c(0,0,0,0,0,
             length(which(MSK_Aneuploidy$X13q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X13q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X13q %in% c("0"))) ), 
  
  Chrm14 = c(0,0,0,0,0,
             length(which(MSK_Aneuploidy$X14q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X14q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X14q %in% c("0"))) ), 
  
  Chrm15 = c(0,0,0,0,0,
             length(which(MSK_Aneuploidy$X15q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X15q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X15q %in% c("0"))) ), 
  
  Chrm16 = c(length(which(MergeChrmMSK$Chrm16 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm16 %in% c("00")))  ),
  
  Chrm17 = c(length(which(MergeChrmMSK$Chrm17 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm17 %in% c("00")))  ),
  
  Chrm18 = c(length(which(MergeChrmMSK$Chrm18 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm18 %in% c("00")))  ),
  
  Chrm19 = c(length(which(MergeChrmMSK$Chrm19 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm19 %in% c("00")))  ),
  
  Chrm20 = c(length(which(MergeChrmMSK$Chrm20 %in% c("10",  "01"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("-11","1-1"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("11"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("-1-1"))), 
             0,0,
             length(which(MergeChrmMSK$Chrm20 %in% c("00")))  ),
  
  Chrm21 = c(0,0,0,0,0,
             length(which(MSK_Aneuploidy$X21q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X21q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X21q %in% c("0"))) ), 
  Chrm22 = c(0,0,0,0,0,
             length(which(MSK_Aneuploidy$X22q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X22q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X22q %in% c("0"))) ) 
)

MSK.WholeSplit.GainLoss$Type

rowSums(MSK.WholeSplit.GainLoss[,2:23])
# 30731  31574  39552  43322   8102  16929 835015
# [1]  25358  26201   5373  19776  21661   8102  16929 443650



# TCGA
#  count gains and losses (per 2-sided arm) as either whole or arm level gains or losses
TCGA.WholeSplit.GainLoss<- data.frame( 
  Type = c("pq Split Gain", "pq Split Loss", "pq Split Gain&Loss",
           "Whole Chrm Gain", "Whole Chrm Loss",
           "Gain Acrocentric","Loss Acrocentric", 
           "Not Aneuploid"), 
  
  Chrm1 = c(length(which(MergeChrmTCGA$Chrm1 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("-10",  "0-1" ))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm1 %in% c("00"))) ), 
  
  Chrm2 = c(length(which(MergeChrmTCGA$Chrm2 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm2 %in% c("00"))) ), 
  
  Chrm3 = c(length(which(MergeChrmTCGA$Chrm3 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("-10",  "0-1" ))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm3 %in% c("00"))) ), 
  
  Chrm4 = c(length(which(MergeChrmTCGA$Chrm4 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("-10", "0-1" ))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm4 %in% c("00"))) ), 
  
  Chrm5 = c(length(which(MergeChrmTCGA$Chrm5 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("-10",  "0-1" ))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm5 %in% c("00"))) ), 
  
  Chrm6 = c(length(which(MergeChrmTCGA$Chrm6 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm6 %in% c("00"))) ), 
  
  Chrm7 = c(length(which(MergeChrmTCGA$Chrm7 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("-10",  "0-1" ))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm7 %in% c("00"))) ), 
  
  Chrm8 = c(length(which(MergeChrmTCGA$Chrm8 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("-10",  "0-1" ))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm8 %in% c("00"))) ), 
  
  Chrm9 = c(length(which(MergeChrmTCGA$Chrm9 %in% c("10", "01"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("-10",  "0-1"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c( "-11",  "1-1"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("11"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("-1-1"))), #
            0,0,
            length(which(MergeChrmTCGA$Chrm9 %in% c("00"))) ), 
  
  Chrm10 = c(length(which(MergeChrmTCGA$Chrm10 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm10 %in% c("00"))) ), 
  
  Chrm11 = c(length(which(MergeChrmTCGA$Chrm11 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm11 %in% c("00"))) ), 
  
  Chrm12 = c(length(which(MergeChrmTCGA$Chrm12 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm12 %in% c("00"))) ), 
  
  Chrm13 = c(0,0,0,0,0,
             length(which(TCGA_AneuploidyNA0$'13q' %in% c("1"))), 
             length(which(TCGA_AneuploidyNA0$'13q' %in% c("-1"))), 
             length(which(TCGA_AneuploidyNA0$'13q' %in% c("0"))) ), 
  
  Chrm14 = c(0,0,0,0,0,
             length(which(TCGA_AneuploidyNA0$'14q' %in% c("1"))), 
             length(which(TCGA_AneuploidyNA0$'14q' %in% c("-1"))), 
             length(which(TCGA_AneuploidyNA0$'14q' %in% c("0"))) ), 
  
  Chrm15 = c(0,0,0,0,0,
             length(which(TCGA_AneuploidyNA0$'15q' %in% c("1"))), 
             length(which(TCGA_AneuploidyNA0$'15q' %in% c("-1"))), 
             length(which(TCGA_AneuploidyNA0$'15q' %in% c("0"))) ), 
  
  Chrm16 = c(length(which(MergeChrmTCGA$Chrm16 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("-10",  "0-1" ))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm16 %in% c("00"))) ), 
  
  Chrm17 = c(length(which(MergeChrmTCGA$Chrm17 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm17 %in% c("00"))) ), 
  
  Chrm18 = c(length(which(MergeChrmTCGA$Chrm18 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm18 %in% c("00"))) ), 
  
  Chrm19 = c(length(which(MergeChrmTCGA$Chrm19 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("-10",  "0-1"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm19 %in% c("00"))) ), 
  
  Chrm20 = c(length(which(MergeChrmTCGA$Chrm20 %in% c("10", "01"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("-10",  "0-1" ))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c( "-11",  "1-1"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("11"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("-1-1"))), #
             0,0,
             length(which(MergeChrmTCGA$Chrm20 %in% c("00"))) ), 
  
  Chrm21 = c(0,0,0,0,0,
             length(which(TCGA_AneuploidyNA0$'21q' %in% c("1"))), 
             length(which(TCGA_AneuploidyNA0$'21q' %in% c("-1"))), 
             length(which(TCGA_AneuploidyNA0$'21q' %in% c("0"))) ), 
  Chrm22 = c(0,0,0,0,0,
             length(which(TCGA_AneuploidyNA0$'22q' %in% c("1"))), 
             length(which(TCGA_AneuploidyNA0$'22q' %in% c("-1"))), 
             length(which(TCGA_AneuploidyNA0$'22q' %in% c("0"))) ) 
)

TCGA.WholeSplit.GainLoss$Type

rowSums(TCGA.WholeSplit.GainLoss[,2:23])
# 18757  24647  22262  26244   3510   9942 304996
# [1]  11743  17633   7014  11131  13122   3510   9942 157389


## Now plot data as bargraph
## calculate percent aneuploid per type across chromosomes

Count.AneuploidyType<- data.frame(Type= TCGA.WholeSplit.GainLoss$Type[1:7], 
                                  MSK = 100*rowSums(MSK.WholeSplit.GainLoss[1:7,2:23])/sum(MSK.WholeSplit.GainLoss[,2:23]), 
                                  TCGA= 100*rowSums(TCGA.WholeSplit.GainLoss[1:7,2:23])/sum(TCGA.WholeSplit.GainLoss[,2:23]))
mCount.AneuploidyType<- melt(Count.AneuploidyType)
mCount.AneuploidyType$Type<- factor(mCount.AneuploidyType$Type, levels = c("Gain Acrocentric", "Whole Chrm Gain", "pq Split Gain",
                                                                           "Loss Acrocentric", "Whole Chrm Loss", "pq Split Loss",  "pq Split Gain&Loss"))

pdf("Fig1C.pdf", width = 6, height = 4)
plot(
ggplot(mCount.AneuploidyType, aes(x=variable, y= value, fill= Type))+
  geom_col(position="dodge")+
  scale_fill_manual(values= c("firebrick4", "firebrick3", "firebrick1", "steelblue4", "steelblue3", "steelblue1", "mediumorchid3") )+
  ylab("Percent of chromosomes (%)")+ 
  theme_classic()
)
dev.off()
# plot.Percent.Whole.Split.Acrocentric.PerDataset.pdf
# 6x4
# Figure 1C



#Percent aneuploid: 
sum(mCount.AneuploidyType$value[1:7]) #MSK= 22
sum(mCount.AneuploidyType$value[1:2]) #MSK= 9
sum(mCount.AneuploidyType$value[8:14])#TCGA= 32
sum(mCount.AneuploidyType$value[8:9]) #TCGA= 13


rowSums(MSK.WholeSplit.GainLoss[1:6,2:23])
rowSums(TCGA.WholeSplit.GainLoss[1:6,2:23])



   ##### Percent of genome aneuploid (math) #####

MSK_Aneuploidy$AneuScore<- rowSums(abs(MSK_Aneuploidy[,3:41]))

MSK.table<-data.frame(loss=numeric(), 
                      neutral = numeric(), 
                      gain= numeric())
for (i in 3:41) {
  MSK.table<- rbind(MSK.table, table(subset(MSK_Aneuploidy, ! AneuScore ==0)[,i])) 
}
colSums(MSK.table)
#.   Loss  Neural   Gain
#   91825  835015   78385  (all chromosomes including non aneuploid tumors)
#   91825  704482   78385  (aneuploid tumors only)
(91825+78385)/(91825+704482+78385)
# ~ 19% of MSK chromosomes arms are aneuploid 
# aneuploid tumors have an average of 19.5% of their genome aneuploid

length(subset(MSK_Aneuploidy, ! AneuScore ==0)$SAMPLE_ID)
length(MSK_Aneuploidy$SAMPLE_ID)
# 22428/25775 = 87.0% of samples in MSK are aneuploid to some degree





TCGA.table<-data.frame(loss=numeric(), 
                      neutral = numeric(), 
                      gain= numeric())
for (i in 14:52) {
  TCGA.table<- rbind(TCGA.table, table(subset(TCGA_AneuploidyNA0, ! `AneuploidyScore(AS)` == 0 )[,i])) 
}
colSums(TCGA.table)
# Loss Neural Gain
# 60833 304996  44529(all chromosomes including non aneuploid tumors)
# 60833 257143  44529 (aneuploid tumors only)
(60833 + 44529)/(60833 +257143 + 44529)
# ~ 25.7% of all TCGA chromosomes arms are aneuploid 
# aneuploid tumors have an average of 29.1%  of their genome aneuploid 
length(subset(TCGA_AneuploidyNA0, ! `AneuploidyScore(AS)` ==0)$Sample)
length(TCGA_AneuploidyNA0$Sample)
# 9295/10522 = 88.3% of samples in TCGA are aneuploid to some degree



#### Correlate pq Split, MAWC, AAWC, aneuploidy score and pqsplit:MAWC ratio  (Sup Fig 1C-F) ####

# Count aneuploidy 
# count split & whole chromosomes 


## TCGA 
TCGA_Aneu.Split<- TCGA_AneuploidyNA0
TCGA_Aneu.Split<- merge(TCGA_Aneu.Split, MergeChrmTCGA, by.x="Sample", by.y="Sample")
TCGA_Aneu.Split$SumAneu <- rowSums(abs(TCGA_Aneu.Split[,14:52]), na.rm=TRUE)




# Does percent splitting correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= SumAneu, y= Aneu.SplitChrm))+
  geom_point()+
  ylab("Number of pq Split chromosomes")+
  xlab("Aneuploidy Score")+
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.TCGA.pqSplit.TotanAneu.pdf


x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$PercentSplit*17)
x$p.value
# Cor = 0.6560531
# p-value = 0


# Does MAWC correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= TCGA_Aneu.Split$SumAneu, y= TCGA_Aneu.Split$Aneu.WholeChrm))+
  geom_point()+
  ylab("Number of MAWC")+
  xlab("Aneuploidy Score")+
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.TCGA.MAWC.TotanAneu.pdf
x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$Aneu.WholeChrm)
x$p.value
x
# Cor = 0.8373236
# p-value = 0



# Does ratio pq Split/MAWC correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= SumAneu, 
                            y= log2(Aneu.SplitChrm/Aneu.WholeChrm), 
                            #color = factor(Genome_doublings) 
                            ))+
  geom_point()+ 
  #scale_color_manual(values = c("black", "blue", "cyan"))+
  labs(x= "Total aneuploid arms", 
       y=  "log2(pq Split:MAWC Ratio)")+ 
  geom_smooth(method="lm", col="red") +
  #scale_y_log10()+
  theme_classic()
# plot.TCGA.RatioSplitMAWC.TotanAneu.pdf
# 4x4
TCGA_Aneu.Split$log2Ratio <- log2(TCGA_Aneu.Split$Aneu.SplitChrm/TCGA_Aneu.Split$Aneu.WholeChrm)
TCGA_Aneu.Split$log2Ratio[is.infinite(TCGA_Aneu.Split$log2Ratio)] <- NA
cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$log2Ratio)$p.value
# p= 2.827606e-48, cor=-0.186


TCGA_Aneu.Split$log10Ratio<- log10(TCGA_Aneu.Split$Aneu.SplitChrm/ TCGA_Aneu.Split$Aneu.WholeChrm)
TCGA_Aneu.Split[sapply(TCGA_Aneu.Split, is.infinite)] <- NA
TCGA_Aneu.Split$log10Ratio[TCGA_Aneu.Split$log10Ratio == 0] <- NA
TCGA_Aneu.Split$RatioSplitWhole[TCGA_Aneu.Split$log10Ratio == 0] <- NA

x<- cor.test(TCGA_Aneu.Split$SumAneu, 
             TCGA_Aneu.Split$log10Ratio)
x$p.value
x
# Cor = -0.2438228
# p-value = 4.181002e-72




## MSK 
MSK_Aneu.Split<- MSK_Aneuploidy
MSK_Aneu.Split<- merge(MSK_Aneu.Split, MergeChrmMSK, by.x="SAMPLE_ID", by.y="SAMPLE_ID")
MSK_Aneu.Split$SumAneu <- rowSums(abs(MSK_Aneu.Split[,3:41]), na.rm=TRUE)

# Does  MAWC correlate with pq split? 
pdf("FigS1C_MAWC.pqsplit.pdf", width = 5, height = 4)
plot(
  ggplot(MSK_Aneu.Split, aes(x= Aneu.SplitChrm, y= Aneu.WholeChrm))+
    geom_point()+
    ylab("Number of MAWC")+
    xlab("Number of pq split")+
    geom_smooth(method="lm", col="black") +
    theme_classic()
)
dev.off()
# plot.MSK.MAWC.pqSplit.pdf
x<- cor.test(MSK_Aneu.Split$Aneu.SplitChrm, MSK_Aneu.Split$Aneu.WholeChrm)
x$p.value
x
# Cor = 0.139568
# p-value = 2.875588e-112
# Sup. Figure 1C


# Does TOTAL splitting correlate with aneu score? 
pdf("FigS1D.pdf", width = 5, height = 4)
plot(
ggplot(MSK_Aneu.Split, aes(x= SumAneu, y= Aneu.SplitChrm))+
  geom_point()+
  ylab("Number of pq split chromosomes")+
  xlab("Aneuploidy Score")+
  geom_smooth(method="lm", col="black") +
  theme_classic()
)
dev.off()
# plot.MSK.SplitCOUNT.TotanAneu.pdf
# Sup. Figure 1D
x<- cor.test(MSK_Aneu.Split$SumAneu, MSK_Aneu.Split$Aneu.SplitChrm)
x$p.value
x
# Cor = 0.5966738
# p-value = 0 


# Does TOTAL MAWC correlate with  aneu score? 
pdf("Fig.S1E_MSK.MAWC.TotalAneuploid.pdf", width = 5, height = 4)
plot(
ggplot(MSK_Aneu.Split, aes(x= SumAneu, y= Aneu.WholeChrm))+
  geom_point()+
  ylab("Number of MAWC")+
  xlab("Aneuploidy Score")+
  geom_smooth(method="lm", col="black") +
  theme_classic()
)
dev.off()
# plot.MSK.MAWC.TotanAneu.pdf
x<- cor.test(MSK_Aneu.Split$SumAneu, MSK_Aneu.Split$Aneu.WholeChrm)
x$p.value
x
# Cor = 0.853794
# p-value = 0 
# Sup. Figure 1E


# Does TOTAL AAWC correlate with aneu score? 
pdf("FigS1F_aneuScore.AAWC.pdf", width = 5, height = 4)
plot(
ggplot(MSK_Aneuploid, aes(x= SumAneu, y= SumAAWC))+
  geom_point()+
  ylab("Number of AAWC")+
  xlab("Aneuploidy Score")+
  geom_smooth(method="lm", col="black") +
  theme_classic()
)
dev.off()
# plot.MSK.AAWC.TotanAneu.pdf
# Sup. Figure 1F
x<- cor.test(MSK_Aneuploid$SumAneu, MSK_Aneuploid$SumAAWC)
x$p.value
x
# Cor = 0.6689323
# p-value = 0 



   ##### Fraction of Genome Altered                                 (Figure S2B) #####
# Fraction of genome altered: is here defined as the percent of the genome (not including X & Y) that is aneuploid. 
# take length of chromosome arm, divided by length of genome (not X or Y) to get fraction of genome per arm 
# multiple each aneuploid chromosome by it's fraction, sum to get the total fraction of genome altered per tumor. 
# fraction of genome based on female genome length (2X no Y), from NIH Genome Data Viewer  (GRCh38.p14)

FractionofGenome<- data.frame(ChromosomeArm<- c("1p", "1q", "2p", "2q", "3p", "3q", 
                                                "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q",  "8p", "8q",  "9p", "9q", 
                                                "10p",  "10q", "11p", "11q", "12p", "12q", "13p","13q", "14p", "14q", "15p","15q", 
                                                "16p", "16q", "17p", "17q", "18p","18q", "19p", "19q", "20p","20q",
                                                "21p", "21q", "22p","22q", "Xp", "Xq", "Yp", "Yq"), 
                             FractionofGenome<- c(0.0407, 0.0414, 0.0310, 0.0489, 0.0300, 0.0354, 
                                                  0.0165, 0.0463, 0.0161, 0.0438, 0.0198, 0.0366, 0.0198, 0.0327, 0.0149, 0.0330, 0.0142, 0.0314, 
                                                  0.0131, 0.0310, 0.0177, 0.0269, 0.0117, 0.0322, 0.0058, 0.0319, 0.0057, 0.0296, 0.0063, 0.0274, 
                                                  0.0122, 0.0176, 0.0083, 0.0192, 0.0061, 0.0204, 0.0086, 0.0107, 0.0093, 0.0120, 
                                                  0.0040, 0.0114, 0.0049, 0.0118, 0.0202, 0.0313, 0.0034, 0.0154))
TCGA_FGA<- TCGA_AneuploidyNA0[, c("Sample","1p", "1q", "2p", "2q", "3p", "3q", 
                              "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q",  "8p", "8q",  "9p", "9q", 
                              "10p",  "10q", "11p", "11q", "12p", "12q","13q",  "14q", "15q", 
                              "16p", "16q", "17p", "17q", "18p","18q", "19p", "19q", "20p","20q",
                              "21q", "22q" )]
TCGA_FGA[, 2:40]<- abs(TCGA_FGA[,2:40])


# weights in the same order as the arm columns
arms <- setdiff(names(TCGA_FGA), "Sample") # get list of chromosome arms
w <- FractionofGenome$FractionofGenome[match(arms, FractionofGenome$ChromosomeArm)] # Matrix of chromosome arm and fraction of genome
names(w) <- arms 
mat <- as.matrix(TCGA_FGA[, arms])
TCGA_FGA$FGA <- as.vector(mat %*% w) #multiplies each sample's row by the weight vector and sums it, which is the same as rowSums(sweep(mat, 2, w, "*")).

TCGA_Aneu.Split$log2Ratio <- log2(TCGA_Aneu.Split$Aneu.SplitChrm/TCGA_Aneu.Split$Aneu.WholeChrm)
TCGA_Aneu.Split<- merge(TCGA_Aneu.Split, TCGA_FGA[,c("Sample", "FGA")], by.x="Sample", by.y= "Sample" )

# Does ratio pq Split/MAWC correlate with aneuploidy score? 
pdf("FigS2B_TCGA.FGA.ratio.pdf", width = 5, height = 4)
plot(
  ggplot(TCGA_Aneu.Split, aes(x= FGA, y= log2(Aneu.SplitChrm/Aneu.WholeChrm)))+
    geom_point()+ 
    labs(x= "FGA", 
         y=  "pq Split:MAWC Ratio")+ 
    geom_smooth(method="lm", col="red") +
    #scale_y_log10()+
    theme_classic()
)
dev.off()
# Figure S2B
# plot.TCGA.RatioSplitMAWC.TotanAneu.pdf
# 4x4 
TCGA_Aneu.Split$log2Ratio[is.infinite(TCGA_Aneu.Split$log2Ratio)] <- NA
cor.test(TCGA_Aneu.Split$FGA, TCGA_Aneu.Split$log2Ratio)
# p=1.408497e-50 , cor= -0.1908754




### MSK FGA
MSK_FGA<- MSK_Aneuploid[, c("SAMPLE_ID","X1p", "X1q", "X2p", "X2q", "X3p", "X3q", 
                                  "X4p",  "X4q",  "X5p",  "X5q",  "X6p",  "X6q",  "X7p",  "X7q",  "X8p", "X8q", "X9p", "X9q", 
                                  "X10p", "X10q", "X11p", "X11q", "X12p", "X12q", "X13q", "X14q", "X15q", 
                                  "X16p", "X16q", "X17p", "X17q", "X18p", "X18q", "X19p", "X19q", "X20p","X20q",
                                  "X21q", "X22q" )]
MSK_FGA[, 2:40]<- abs(MSK_FGA[,2:40])

# weights in the same order as the arm columns
arms_raw <- setdiff(names(MSK_FGA), "SAMPLE_ID")      # "X1p", "X1q", ...
arms     <- sub("^X", "", arms_raw)                # "1p", "1q", ...
w <- FractionofGenome$FractionofGenome[match(arms, FractionofGenome$ChromosomeArm)] # Matrix of chromosome arm and fraction of genome
names(w) <- arms_raw 
mat <- as.matrix(MSK_FGA[, arms_raw])
MSK_FGA$FGA <- as.vector(mat %*% w) #multiplies each sample's row by the weight vector and sums it, which is the same as rowSums(sweep(mat, 2, w, "*")).

MSK_Aneu.Split$log2Ratio <- log2(MSK_Aneu.Split$Aneu.SplitChrm/MSK_Aneu.Split$Aneu.WholeChrm)
MSK_Aneu.Split<- merge(MSK_Aneu.Split, MSK_FGA[,c("SAMPLE_ID", "FGA")], by.x="SAMPLE_ID", by.y= "SAMPLE_ID" )

# Does ratio pq Split/MAWC correlate with aneuploidy score? 
pdf("FigS2B_MSK.FGA.ratio.pdf", width = 5, height = 4)
plot(
  ggplot(MSK_Aneu.Split, aes(x= FGA, y= log2(Aneu.SplitChrm/Aneu.WholeChrm)))+
    geom_point()+ 
    labs(x= "FGA", 
         y=  "pq Split:MAWC Ratio")+ 
    geom_smooth(method="lm", col="red") +
    #scale_y_log10()+
    theme_classic()
)
dev.off()
# Figure S2B
# plot.MSK.FGA.RatioSplitMAWC.pdf
# 4x4 
MSK_Aneu.Split$log2Ratio[is.infinite(MSK_Aneu.Split$log2Ratio)] <- NA
cor.test(MSK_Aneu.Split$FGA, MSK_Aneu.Split$log2Ratio)$p.value
# p=5.812764e-141 , cor= -0.2158915





   ##### Correlate survival with pq Split, MAWC, AAWC, AS.          (Figure 1D)#####
MSK.Aneu.Survival<- merge(MSK_Info, MSK_Aneu.Split[,c("PATIENT_ID", "Aneu.WholeChrm", "Aneu.SplitChrm", "CountAcro", "SumAneu")], 
                          by.x="Patient ID", by.y="PATIENT_ID")

cor.test(MSK.Aneu.Survival$`Overall Survival (Months)`, MSK.Aneu.Survival$Aneu.SplitChrm, method = c("pearson"))
cor.test(MSK.Aneu.Survival$`Overall Survival (Months)`, MSK.Aneu.Survival$Aneu.WholeChrm, method = c("pearson"))
cor.test(MSK.Aneu.Survival$`Overall Survival (Months)`, MSK.Aneu.Survival$CountAcro, method = c("pearson"))
cor.test(MSK.Aneu.Survival$`Overall Survival (Months)`, MSK.Aneu.Survival$SumAneu, method = c("pearson"))

MSK.Aneu.Survival2<- data.frame(Correlation= c("number of pq Split", "number of MAWC", "number of AAWC", "Aneuploidy Score"),
                                Corr.coef= c(-0.05057352, -0.0119809, -0.02276119, -0.03345831), 
                                p.value= c(5.237e-16, 0.05497, 0.0002661, 8.288e-08))


ggplot(MSK.Aneu.Survival2, aes(x=Corr.coef, y=-log2(p.value) ))+
  geom_point()+
  geom_text(aes(label = Correlation), nudge_x = 0.01)+
  theme_classic()
# plot.Corr.Survival.AneuTypes.pdf




   ##### Correlate aneuScore with pqSplit/MAWC ratio (color by WGD):  #####

# Count aneuploidy 
# count split & whole chromosomes 


## TCGA 
MergeChrmTCGA$Aneu.WholeChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Whole)
MergeChrmTCGA$Aneu.SplitChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Split)
MergeChrmTCGA$Eu.notAn <- apply(MergeChrmTCGA[, 1:17], 1, count_Eu)

MergeChrmTCGA$PercentOnANSplit<- MergeChrmTCGA$Aneu.SplitChrm/(MergeChrmTCGA$Aneu.SplitChrm + MergeChrmTCGA$Aneu.WholeChrm)
MergeChrmTCGA$PercentSplit<- MergeChrmTCGA$Aneu.SplitChrm/17
MergeChrmTCGA$PercentWhole<- MergeChrmTCGA$Aneu.WholeChrm/17
MergeChrmTCGA$RatioSplitWhole<- MergeChrmTCGA$Aneu.SplitChrm/MergeChrmTCGA$Aneu.WholeChrm

TCGA_Aneu.Split<- TCGA_AneuploidyNA0
TCGA_Aneu.Split<- merge(TCGA_Aneu.Split, MergeChrmTCGA, by.x="Sample", by.y="Sample")
TCGA_Aneu.Split$SumAneu <- rowSums(abs(TCGA_Aneu.Split[,14:52]), na.rm=TRUE)

TCGA_Aneu.Split


# Does percent splitting correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= SumAneu, y= RatioSplitWhole, color = as.factor(Genome_doublings)))+
  geom_point()+
  #geom_density_2d()+
  ylab("pq Split:MAWC ratio")+
  xlab("Total aneuploid arms")+ 
  scale_color_manual(values = c("grey30", "gold3", "red3"))+ 
  geom_smooth(data= subset(TCGA_Aneu.Split, Genome_doublings==0), 
              aes(x= SumAneu, y= RatioSplitWhole ), method="lm", col="black") +
  geom_smooth(data= subset(TCGA_Aneu.Split, Genome_doublings==1), 
              aes(x= SumAneu, y= RatioSplitWhole ), method="lm", col="gold3") +
  geom_smooth(data= subset(TCGA_Aneu.Split, Genome_doublings==2), 
              aes(x= SumAneu, y= RatioSplitWhole ), method="lm", col="red3") +
  scale_y_log10()+
  theme_classic()
# plot.TCGA.Split.TotanAneu_DG.pdf

x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$RatioSplitWhole)
x$p.value
# Cor = -0.2661493
# p-value = 2.750415e-148


TCGA_Aneu.Split$log10Ratio<- log10(TCGA_Aneu.Split$RatioSplitWhole)
TCGA_Aneu.Split[sapply(TCGA_Aneu.Split, is.infinite)] <- NA
TCGA_Aneu.Split$log10Ratio[TCGA_Aneu.Split$log10Ratio == 0] <- NA
TCGA_Aneu.Split$RatioSplitWhole[TCGA_Aneu.Split$log10Ratio == 0] <- NA

x<- cor.test(subset(TCGA_Aneu.Split, Genome_doublings==0)$SumAneu, 
             subset(TCGA_Aneu.Split, Genome_doublings==0)$log10Ratio)
x$p.value
x
# Cor = -0.1577999
# p-value = 1.832e-13

# Genome duplication
x<- cor.test(subset(TCGA_Aneu.Split, Genome_doublings==1)$SumAneu, 
             subset(TCGA_Aneu.Split, Genome_doublings==1)$log10Ratio)
x$p.value
# Cor = -0.3544921
# p-value = 4.582716e-80

# double genome duplication
x<- cor.test(subset(TCGA_Aneu.Split, Genome_doublings==2)$SumAneu, 
             subset(TCGA_Aneu.Split, Genome_doublings==2)$log10Ratio)
x$p.value
# Cor = -0.5005868
# p-value = 4.284399e-29





# Does percent splitting correlate with aneuploidy score? 
ggplot(subset(TCGA_Aneu.Split, Genome_doublings!=0), aes(x= SumAneu, y= RatioSplitWhole))+
  geom_point()+
  ylab("pq Split:MAWC ratio")+
  xlab("Total aneuploid arms")+ 
  geom_smooth(data= subset(TCGA_Aneu.Split, Genome_doublings!=0), 
              aes(x= SumAneu, y= RatioSplitWhole ), method="lm", col="red1") +
  scale_y_log10()+
  theme_classic()
# plot.TCGA.Split.TotanAneu_DG.pdf



# Does percent splitting correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= SumAneu, y= 100*PercentOnANSplit ))+
  geom_point()+
  ylab("Percent of aneuploid \nmeso-chromosomes pq split (%)")+
  xlab("Total aneuploid arms")+ 
  geom_smooth(data= subset(TCGA_Aneu.Split, Genome_doublings==0), aes(x= SumAneu, y= 100*PercentOnANSplit ), method="lm", col="red1") +
  geom_smooth(data= subset(TCGA_Aneu.Split, Genome_doublings!=0), aes(x= SumAneu, y= 100*PercentOnANSplit ), method="lm", col="red4") +
  theme_classic()
# plot.TCGA.Split.TotanAneu.pdf

x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$PercentSplit)
x$p.value
# Cor = -0.2661493
# p-value = 2.750415e-148



x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$PercentWhole)
# Cor = -0.3273004
# p-value = 3.149759e-224







## MSK 

MergeChrmMSK$PercentOnANSplit<- MergeChrmMSK$Aneu.SplitChrm/(MergeChrmMSK$Aneu.SplitChrm + MergeChrmMSK$Aneu.WholeChrm)
MergeChrmMSK$PercentSplit<- MergeChrmMSK$Aneu.SplitChrm/17
MergeChrmMSK$PercentWhole<- MergeChrmMSK$Aneu.WholeChrm/17
MergeChrmMSK$RatioSplitWhole<- MergeChrmMSK$Aneu.SplitChrm/MergeChrmMSK$Aneu.WholeChrm

MSK_Aneu.Split<- MSK_Aneuploidy
MSK_Aneu.Split<- merge(MSK_Aneu.Split, MergeChrmMSK, by.x="SAMPLE_ID", by.y="SAMPLE_ID")
MSK_Aneu.Split$SumAneu <- rowSums(abs(MSK_Aneu.Split[,3:41]), na.rm=TRUE)


# Does percent splitting correlate with aneuploidy score? 
ggplot(MSK_Aneu.Split, aes(x=SumAneu, y= RatioSplitWhole))+
  geom_point()+
  scale_y_log10()+
  ylab("pq Split:MAWC ratio")+
  xlab("Total aneuploid arms")+
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.MSK.Split.TotanAneu.pdf

MSK_Aneu.Split[sapply(MSK_Aneu.Split, is.infinite)] <- NA
x<- cor.test(MSK_Aneu.Split$SumAneu, MSK_Aneu.Split$RatioSplitWhole)
x$p.value
# Cor = 0.06715115
# p-value = 1.040219e-17


#### pq split co-factors (Figure 2): #####
   ##### pq split: TP53 status (MSK & TCGA)                         (Figure 2A)  #### 

# DOES TP53 INFLUENCE P-Q ARM SPLITTING 

# TCGA Per Tumor type analysis: 

TCGA_Group<- list(TP53WT = TCGA_TP53WT, 
                  TP53Mut = TCGA_TP53Mut )

# TCGA chromosome arm data
TCGA.Split.P53<- data.frame(Category= character(), 
                            Number.Split = as.numeric(),
                            Number.Whole =as.numeric(), 
                            Number.NotAneuploid = as.numeric(), 
                            Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(TCGA_AneuploidyNA0, Sample %in% TCGA_Group[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                       paste0(SubsetType$'2p', SubsetType$'2q'), 
                       paste0(SubsetType$'3p', SubsetType$'3q'), 
                       paste0(SubsetType$'4p', SubsetType$'4q'),
                       paste0(SubsetType$'5p', SubsetType$'5q'),
                       paste0(SubsetType$'6p', SubsetType$'6q'),
                       paste0(SubsetType$'7p', SubsetType$'7q'),
                       paste0(SubsetType$'8p', SubsetType$'8q'),
                       paste0(SubsetType$'9p', SubsetType$'9q'),
                       paste0(SubsetType$'10p', SubsetType$'10q'),
                       paste0(SubsetType$'11p', SubsetType$'11q'),
                       paste0(SubsetType$'12p', SubsetType$'12q'),
                       paste0(SubsetType$'16p', SubsetType$'16q'),
                       paste0(SubsetType$'17p', SubsetType$'17q'),
                       paste0(SubsetType$'18p', SubsetType$'18q'),
                       paste0(SubsetType$'19p', SubsetType$'19q'),
                       paste0(SubsetType$'20p', SubsetType$'20q')  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  TCGA.Split.P53<- rbind(TCGA.Split.P53, data.frame(Category= names(TCGA_Group)[i], 
                                                    Number.Split= Sum.Split, 
                                                    Number.Whole = Sum.Whole, 
                                                    Number.NotAneuploid = Sum.Eu, 
                                                    Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.P53
#   Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   TP53WT        16164        14074               84002         53.45592
#2  TP53Mut        19914         9974               33352         66.62875

chisq.test(data.frame(c(16164, 14074), c(19914,9974)))$p.value # TP53 WT Primary to Metastasis: p= 3.216957e-238




# MSK  Per TP53 analysis: 

# Split MSK into metastasis and Primary datasets


MSK_Group<- list(TP53WT = MSK_TP53WT,  
                 TP53Mut = MSK_TP53Mut)

# TCGA chromosome arm data
MSK.Split.P53<- data.frame(Category= character(), 
                           Number.Split = as.numeric(),
                           Number.Whole =as.numeric(), 
                           Number.NotAneuploid = as.numeric(), 
                           Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Group[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$X1p, SubsetType$X1q), 
                       paste0(SubsetType$X2p, SubsetType$X2q), 
                       paste0(SubsetType$X3p, SubsetType$X3q), 
                       paste0(SubsetType$X4p, SubsetType$X4q),
                       paste0(SubsetType$X5p, SubsetType$X5q),
                       paste0(SubsetType$X6p, SubsetType$X6q),
                       paste0(SubsetType$X7p, SubsetType$X7q),
                       paste0(SubsetType$X8p, SubsetType$X8q),
                       paste0(SubsetType$X9p, SubsetType$X9q),
                       paste0(SubsetType$X10p, SubsetType$X10q),
                       paste0(SubsetType$X11p, SubsetType$X11q),
                       paste0(SubsetType$X12p, SubsetType$X12q),
                       paste0(SubsetType$X16p, SubsetType$X16q),
                       paste0(SubsetType$X17p, SubsetType$X17q),
                       paste0(SubsetType$X18p, SubsetType$X18q),
                       paste0(SubsetType$X19p, SubsetType$X19q),
                       paste0(SubsetType$X20p, SubsetType$X20q)  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  MSK.Split.P53<- rbind(MSK.Split.P53, data.frame(Category= names(MSK_Group)[i], 
                                                  Number.Split= Sum.Split, 
                                                  Number.Whole = Sum.Whole, 
                                                  Number.NotAneuploid = Sum.Eu, 
                                                  Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

MSK.Split.P53
#  Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   TP53WT        23024        18973              184528         54.82296
#2  TP53Mut        33908        22464              155278         60.15043

chisq.test(data.frame(c(23024,18973), c(33908,22464)))$p.value # TP53 WT to TP53Mut: p= 7.657064e-63





## Plot ### 

Split.P53<- rbind(TCGA.Split.P53, MSK.Split.P53)
Split.P53$Dataset<- c("TCGA", "TCGA","MSK","MSK")
Split.P53$ID<- paste0(Split.P53$Category,"_", Split.P53$Dataset)
Split.P53$ID<- factor(Split.P53$ID, 
                      levels= c("TP53WT_MSK", "TP53Mut_MSK", 
                                "TP53WT_TCGA", "TP53Mut_TCGA" ))


Split.P53$y<-1
Split.P53$ratio<- Split.P53$Number.Split/Split.P53$Number.Whole

#Split.P53
pdf("Fig2A_MSKP53.Ratio.pdf", width = 5, height = 4)
plot(
ggplot(Split.P53, 
       aes(x=ID, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(1,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.TP53.MSK.TCGA.SplitWholeRatio_Tile.pdf
# Figure 2A

# Total 
Split.P53$WCA<- 17*Split.P53$Number.Whole/(Split.P53$Number.Split+Split.P53$Number.Whole+Split.P53$Number.NotAneuploid)
Split.P53$pqSplit<- 17*Split.P53$Number.Split/(Split.P53$Number.Split+Split.P53$Number.Whole+Split.P53$Number.NotAneuploid)

Split.P53.melt<- melt(Split.P53[c(7,10,11)])


ggplot(Split.P53.melt, aes(x=ID, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30,40))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color="grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Percent of all chromosome arms")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TP53.MSK.TCGA.PercentpqWCA.pdf
# 6x4

pdf("Fig2A_MSK.TP53_count.pdf", width = 5, height = 4)
plot(
ggplot(subset(Split.P53.melt, ID %in% c("TP53WT_MSK", "TP53Mut_MSK")), aes(x=ID, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30,40))+
  geom_hline(yintercept=c(0,1,2,3,4), color="grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Percent of\nall chromosome arms")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.TP53.MSK.TCGA.PercentpqWCA_MSK.pdf
# 6x4
# Figure 2A


pdf("Fig2B_TCGA.TP53.pdf", width = 5, height = 4)
plot(
ggplot(subset(Split.P53.melt, ID %in% c("TP53WT_TCGA", "TP53Mut_TCGA")), aes(x=ID, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30,40))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color="grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Percent of\nall chromosome arms")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.TP53.MSK.TCGA.PercentpqWCA_TCGA.pdf
# 6x4
# Figure 2A



#Split.P53
# TCGA
x<- chisq.test(data.frame(c(16164, 14074, 84002), c(19914,9974,33352))) # <2.2E-16
x$p.value

# TCGA
chisq.test(data.frame(c(23024, 18973, 184528), c(33908,22464,155278)))$p.value # <2.2E-16




   ##### pq split: Indels                                           (Figure 2A) #### 
# calculate the number of indel mutations in the mutation files, per cell line. 
# calculations are done in "Themes, Functions, Parameters"

table(TCGA.indel$Freq==0)
ggplot(TCGA.indel, aes(x=Freq))+
  geom_density()+
  xlim(0,30)
# 0, 1-3, 4+

table(MSK.indel$Freq==0)
ggplot(MSK.indel, aes(x=Freq))+
  geom_density()+
  xlim(0,30)




# TCGA Per Tumor type analysis: 

indel0<- subset(TCGA.indel, Freq ==0 )$Var1
#indel1.3<- subset(TCGA.indel, Freq <3 & Freq >0)$Var1
indelHigh<- subset(TCGA.indel, Freq >0 )$Var1

TCGA_Group_indel<- list(Noindel = indel0, 
                        #indel.Low = indel1.3, 
                        indel.High = indelHigh )

# TCGA chromosome arm data
TCGA.Split.indel<- data.frame(Category= character(), 
                              Number.Split = as.numeric(),
                              Number.Whole =as.numeric(), 
                              Number.NotAneuploid = as.numeric(), 
                              Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(TCGA_AneuploidyNA0, Sample %in% TCGA_Group_indel[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                       paste0(SubsetType$'2p', SubsetType$'2q'), 
                       paste0(SubsetType$'3p', SubsetType$'3q'), 
                       paste0(SubsetType$'4p', SubsetType$'4q'),
                       paste0(SubsetType$'5p', SubsetType$'5q'),
                       paste0(SubsetType$'6p', SubsetType$'6q'),
                       paste0(SubsetType$'7p', SubsetType$'7q'),
                       paste0(SubsetType$'8p', SubsetType$'8q'),
                       paste0(SubsetType$'9p', SubsetType$'9q'),
                       paste0(SubsetType$'10p', SubsetType$'10q'),
                       paste0(SubsetType$'11p', SubsetType$'11q'),
                       paste0(SubsetType$'12p', SubsetType$'12q'),
                       paste0(SubsetType$'16p', SubsetType$'16q'),
                       paste0(SubsetType$'17p', SubsetType$'17q'),
                       paste0(SubsetType$'18p', SubsetType$'18q'),
                       paste0(SubsetType$'19p', SubsetType$'19q'),
                       paste0(SubsetType$'20p', SubsetType$'20q')  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  TCGA.Split.indel<- rbind(TCGA.Split.indel, data.frame(Category= names(TCGA_Group_indel)[i], 
                                                        Number.Split= Sum.Split, 
                                                        Number.Whole = Sum.Whole, 
                                                        Number.NotAneuploid = Sum.Eu, 
                                                        Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.indel
#    Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1    Noindel         1396         1395               14175         50.01791
#2 indel.High        32265        20745               94635         60.86587

# low to high
chisq.test(data.frame(c(1396, 1395), c(32265,20745)))$p.value 
# p= 4.289613e-30

1396/1395 #1.000717 pq split / MAWC ratio TCGA low
32265/20745 # 1.555315 pq split / MAWC ratio TCGA high




# MSK  indel: 
# Split MSK into none low mediam indel: 
MSKindel0<- subset(MSK.indel,  Freq ==0 )$Var1
#MSKindel1.3<- subset(MSK.indel, Freq <3 & Freq >0 )$Var1
MSKindelHigh<- subset(MSK.indel,  Freq >0 )$Var1


MSK_Group_indel<- list(Noindel = MSKindel0, 
                       #indel.Low = MSKindel1.3, 
                       indel.High = MSKindelHigh )


# TCGA chromosome arm data
MSK.Split.indel<- data.frame(Category= character(), 
                             Number.Split = as.numeric(),
                             Number.Whole =as.numeric(), 
                             Number.NotAneuploid = as.numeric(), 
                             Percent_Split= as.numeric())

for (i in 1:2){ 
  SubsetType<- subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Group_indel[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$X1p, SubsetType$X1q), 
                       paste0(SubsetType$X2p, SubsetType$X2q), 
                       paste0(SubsetType$X3p, SubsetType$X3q), 
                       paste0(SubsetType$X4p, SubsetType$X4q),
                       paste0(SubsetType$X5p, SubsetType$X5q),
                       paste0(SubsetType$X6p, SubsetType$X6q),
                       paste0(SubsetType$X7p, SubsetType$X7q),
                       paste0(SubsetType$X8p, SubsetType$X8q),
                       paste0(SubsetType$X9p, SubsetType$X9q),
                       paste0(SubsetType$X10p, SubsetType$X10q),
                       paste0(SubsetType$X11p, SubsetType$X11q),
                       paste0(SubsetType$X12p, SubsetType$X12q),
                       paste0(SubsetType$X16p, SubsetType$X16q),
                       paste0(SubsetType$X17p, SubsetType$X17q),
                       paste0(SubsetType$X18p, SubsetType$X18q),
                       paste0(SubsetType$X19p, SubsetType$X19q),
                       paste0(SubsetType$X20p, SubsetType$X20q)  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  MSK.Split.indel<- rbind(MSK.Split.indel, data.frame(Category= names(MSK_Group_indel)[i], 
                                                      Number.Split= Sum.Split, 
                                                      Number.Whole = Sum.Whole, 
                                                      Number.NotAneuploid = Sum.Eu, 
                                                      Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

MSK.Split.indel
#       Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1    Noindel        21990        15947              134358         57.96452
#2 indel.High        33650        23893              190997         58.47801

chisq.test(data.frame(c(21990,15947), c(33650,23893)))$p.value 
#p= 0.1169139

21990/15947 # 1.378943
33650/23893 # 1.408362



## Plot ### 
Split.indel<- rbind(TCGA.Split.indel, MSK.Split.indel)
Split.indel$Dataset<- c("TCGA", "TCGA", "MSK", "MSK")
Split.indel$ID<- paste0(Split.indel$Category,"_", Split.indel$Dataset)
Split.indel$ID<- factor(Split.indel$ID, 
                        levels= c("Noindel_MSK", "indel.Low_MSK", "indel.High_MSK", 
                                  "Noindel_TCGA", "indel.Low_TCGA", "indel.High_TCGA" ))


Split.indel$y<-1
Split.indel$ratio<- Split.indel$Number.Split/Split.indel$Number.Whole

pdf("Fig2B_TCGA.MSK.Indel_ratio.pdf", width = 5, height = 4)
plot(
ggplot(Split.indel, 
       aes(x=ID, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(1,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.TP53.MSK.TCGA.indel.pdf
# Figure 2B
#"yellow2" "green1" "green4" "red2" "red4" "#F8766D"    "#00BFC4" "cyan2" "magenta" "purple" "blue"  

 
# Total
Split.indel$PercentWCA<- 17*(Split.indel$Number.Whole/(Split.indel$Number.Whole+Split.indel$Number.Split + Split.indel$Number.NotAneuploid))
Split.indel$PercentSplit<- 17*(Split.indel$Number.Split/(Split.indel$Number.Whole+Split.indel$Number.Split + Split.indel$Number.NotAneuploid))

Split.indel.melt<- melt(Split.indel[c(c("ID", "PercentWCA", "PercentSplit"))])


ggplot( Split.indel.melt, 
        aes(x=ID, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per indel")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TCGA.MSK.indel.pdf
# 6x4

pdf("Fig2B_MSK.Indel_count.pdf", width = 5, height = 4)
plot(
ggplot( subset(Split.indel.melt, ID %in% c("Noindel_MSK", "indel.High_MSK")), 
        aes(x=ID, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per indel")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.TCGA.MSK.indel_MSK.pdf
# 6x4
# Figure 2B

pdf("Fig2B_Indel.TCGA_count.pdf", width = 5, height = 4)
plot(
ggplot( subset(Split.indel.melt, ID %in% c("Noindel_TCGA", "indel.High_TCGA")), 
        aes(x=ID, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per indel")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.TCGA.MSK.indel_MSK.pdf
# 6x4
# Figure 2B


   ##### pq split: Metastasis  (MSK)                                (Figure 2A) ####

# MSK  Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")


MSK_Group<- list("Metastasis" = subset(MSK_Info,  `Sample Type` == "Metastasis")$`Sample ID`,
                 "Primary" = subset(MSK_Info,  `Sample Type` == "Primary" )$`Sample ID` )
table(MSK_Info$`Sample Type`) # metastasis = 10143, primary= 15632
10143/(15632+10143) # 39.4% # (metastasis/primary tumor sample type) = 39.4% of samples are metastasis
table(MSK_Info$`Metastatic patient`) # false= 4229, true = 21546, 
21546/(21546+4229) # 83.6% of patients are metastatic 


# TCGA chromosome arm data
MSK.Split.Metastasis<- data.frame(Category= character(), 
                                  Number.Split = as.numeric(),
                                  Number.Whole =as.numeric(), 
                                  Number.NotAneuploid = as.numeric(), 
                                  Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Group[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$X1p, SubsetType$X1q), 
                       paste0(SubsetType$X2p, SubsetType$X2q), 
                       paste0(SubsetType$X3p, SubsetType$X3q), 
                       paste0(SubsetType$X4p, SubsetType$X4q),
                       paste0(SubsetType$X5p, SubsetType$X5q),
                       paste0(SubsetType$X6p, SubsetType$X6q),
                       paste0(SubsetType$X7p, SubsetType$X7q),
                       paste0(SubsetType$X8p, SubsetType$X8q),
                       paste0(SubsetType$X9p, SubsetType$X9q),
                       paste0(SubsetType$X10p, SubsetType$X10q),
                       paste0(SubsetType$X11p, SubsetType$X11q),
                       paste0(SubsetType$X12p, SubsetType$X12q),
                       paste0(SubsetType$X16p, SubsetType$X16q),
                       paste0(SubsetType$X17p, SubsetType$X17q),
                       paste0(SubsetType$X18p, SubsetType$X18q),
                       paste0(SubsetType$X19p, SubsetType$X19q),
                       paste0(SubsetType$X20p, SubsetType$X20q)  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  MSK.Split.Metastasis<- rbind(MSK.Split.Metastasis, data.frame(Category= names(MSK_Group)[i], 
                                                                Number.Split= Sum.Split, 
                                                                Number.Whole = Sum.Whole, 
                                                                Number.NotAneuploid = Sum.Eu, 
                                                                Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

MSK.Split.Metastasis
#    Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1 Metastasis        27088        17525              127818         60.71773
#2    Primary        29844        23912              211988         55.51752

chisq.test(data.frame(c(27088, 17525), c(29844,23912)))$p.value #  Primary & pri-met to Metastasis: p= 1.021695e-60
# 1.021695e-60





## Plot ### 
MSK.Split.Metastasis$Category<- factor(MSK.Split.Metastasis$Category, levels= c("Primary", "Metastasis"))
MSK.Split.Metastasis$y<-1
MSK.Split.Metastasis$ratio<- MSK.Split.Metastasis$Number.Split/MSK.Split.Metastasis$Number.Whole

pdf("Fig2A_MSK.Met.ratio.pdf", width = 5, height = 4)
plot(
ggplot(MSK.Split.Metastasis, 
       aes(x=Category, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(1,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.PriMet.MSK.SplitWholeRatio_Tile.pdf
# 6x4
# Figure 2C

# Chi-Squared test: 
# MSK: p= 1.021695e-60


# Total
MSK.Split.Metastasis$PercentWCA<- 17*(MSK.Split.Metastasis$Number.Whole/(MSK.Split.Metastasis$Number.Whole+MSK.Split.Metastasis$Number.Split + MSK.Split.Metastasis$Number.NotAneuploid))
MSK.Split.Metastasis$PercentSplit<- 17*(MSK.Split.Metastasis$Number.Split/(MSK.Split.Metastasis$Number.Whole+MSK.Split.Metastasis$Number.Split + MSK.Split.Metastasis$Number.NotAneuploid))

MSK.Split.Metastasis.melt<- melt(MSK.Split.Metastasis[c(1,8,9)])
pdf("Fig2A_MSK.Met.count.pdf", width = 5, height = 4)
plot(
ggplot( MSK.Split.Metastasis.melt, 
        aes(x=Category, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per tumor")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.PriMet.MSK.PercentpqWCA.pdf
# 6x4



   ##### pq split: MSI   (MSK, TCGA)                                (Figure 2A) ####

table(MSK_Info$`MSI Type`)
MSK_MSI_Group<- list("Stable" = subset(MSK_Info,  `MSI Type` == "Stable")$`Sample ID`, # MSI score <10, mean 0.5
                 "Indeterminate" = subset(MSK_Info,  `MSI Type` == "Indeterminate" )$`Sample ID`, #  MSI score <10, mean 4
                 "Instable" = subset(MSK_Info,  `MSI Type` == "Instable" )$`Sample ID` ) #  MSI score >10


# MSK chromosome arm data
MSK.Split.MSI<- data.frame(Category= character(), 
                                  Number.Split = as.numeric(),
                                  Number.Whole =as.numeric(), 
                                  Number.NotAneuploid = as.numeric(), 
                                  Percent_Split= as.numeric())


for (i in 1:3){ 
  SubsetType<- subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_MSI_Group[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$X1p, SubsetType$X1q), 
                       paste0(SubsetType$X2p, SubsetType$X2q), 
                       paste0(SubsetType$X3p, SubsetType$X3q), 
                       paste0(SubsetType$X4p, SubsetType$X4q),
                       paste0(SubsetType$X5p, SubsetType$X5q),
                       paste0(SubsetType$X6p, SubsetType$X6q),
                       paste0(SubsetType$X7p, SubsetType$X7q),
                       paste0(SubsetType$X8p, SubsetType$X8q),
                       paste0(SubsetType$X9p, SubsetType$X9q),
                       paste0(SubsetType$X10p, SubsetType$X10q),
                       paste0(SubsetType$X11p, SubsetType$X11q),
                       paste0(SubsetType$X12p, SubsetType$X12q),
                       paste0(SubsetType$X16p, SubsetType$X16q),
                       paste0(SubsetType$X17p, SubsetType$X17q),
                       paste0(SubsetType$X18p, SubsetType$X18q),
                       paste0(SubsetType$X19p, SubsetType$X19q),
                       paste0(SubsetType$X20p, SubsetType$X20q)  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  MSK.Split.MSI<- rbind(MSK.Split.MSI, data.frame(Category= names(MSK_MSI_Group)[i], 
                                                                Number.Split= Sum.Split, 
                                                                Number.Whole = Sum.Whole, 
                                                                Number.NotAneuploid = Sum.Eu, 
                                                                Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

MSK.Split.MSI
#        Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1        Stable        48251        35819              287873         57.39384
#2 Indeterminate         2398         1407                8333         63.02234
#3      Instable          401          562                9628         41.64071
chisq.test(data.frame(c(48251, 35819), c(2398,1407)))$p.value #  Stable vs indeterminate p=7.095088e-12
chisq.test(data.frame(c(48251, 35819), c(401,562)))$p.value #  Stable vs instable p = 1.222681e-22





## Plot ### 
MSK.Split.MSI$Category<- factor(MSK.Split.MSI$Category, levels= c("Stable", "Indeterminate", "Instable"))
MSK.Split.MSI$y<-1
MSK.Split.MSI$ratio<- MSK.Split.MSI$Number.Split/MSK.Split.MSI$Number.Whole

pdf("Fig2A_MSK.MSI.Ratio.pdf", width = 6, height = 4)
plot(
ggplot(MSK.Split.MSI, 
       aes(x=Category, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(0.6,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.MSI.MSK.SplitWholeRatio_Tile.pdf
# 6x4
# Figure 2A

# Chi-Squared test: 
# MSK: p= 1.021695e-60


# Total
MSK.Split.MSI$PercentWCA<- 17*(MSK.Split.MSI$Number.Whole/(MSK.Split.MSI$Number.Whole+MSK.Split.MSI$Number.Split + MSK.Split.MSI$Number.NotAneuploid))
MSK.Split.MSI$PercentSplit<- 17*(MSK.Split.MSI$Number.Split/(MSK.Split.MSI$Number.Whole+MSK.Split.MSI$Number.Split + MSK.Split.MSI$Number.NotAneuploid))

MSK.Split.MSI.melt<- melt(MSK.Split.MSI[c(1,8,9)])
pdf("Fig2A_MSK.MSI.count.pdf", width = 5, height = 4)
plot(
ggplot( MSK.Split.MSI.melt, 
        aes(x=Category, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per tumor")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.MSI.MSK.PercentpqWCA.pdf
# 6x4

#  Stable vs indeterminate  p = 7.095088e-12
#  Stable vs instable       p = 1.222681e-22





### TCGA MSI 

TCGA_MSI<- list(Stable = subset(TCGA_Sample, MSI_SENSOR_SCORE ==0 )$SAMPLE_ID, 
                Intermediate = subset(TCGA_Sample, MSI_SENSOR_SCORE >0 & MSI_SENSOR_SCORE <10)$SAMPLE_ID, 
                Instable = subset(TCGA_Sample, MSI_SENSOR_SCORE >10)$SAMPLE_ID )


# TCGA chromosome arm data
TCGA.Split.MSI<- data.frame(Category= character(), 
                            Number.Split = as.numeric(),
                            Number.Whole =as.numeric(), 
                            Number.NotAneuploid = as.numeric(), 
                            Percent_Split= as.numeric())

for (i in 1:3){ 
  SubsetType<- subset(TCGA_AneuploidyNA0, Sample %in% TCGA_MSI[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                       paste0(SubsetType$'2p', SubsetType$'2q'), 
                       paste0(SubsetType$'3p', SubsetType$'3q'), 
                       paste0(SubsetType$'4p', SubsetType$'4q'),
                       paste0(SubsetType$'5p', SubsetType$'5q'),
                       paste0(SubsetType$'6p', SubsetType$'6q'),
                       paste0(SubsetType$'7p', SubsetType$'7q'),
                       paste0(SubsetType$'8p', SubsetType$'8q'),
                       paste0(SubsetType$'9p', SubsetType$'9q'),
                       paste0(SubsetType$'10p', SubsetType$'10q'),
                       paste0(SubsetType$'11p', SubsetType$'11q'),
                       paste0(SubsetType$'12p', SubsetType$'12q'),
                       paste0(SubsetType$'16p', SubsetType$'16q'),
                       paste0(SubsetType$'17p', SubsetType$'17q'),
                       paste0(SubsetType$'18p', SubsetType$'18q'),
                       paste0(SubsetType$'19p', SubsetType$'19q'),
                       paste0(SubsetType$'20p', SubsetType$'20q')  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  TCGA.Split.MSI<- rbind(TCGA.Split.MSI, data.frame(Category= names(TCGA_MSI)[i], 
                                                    Number.Split= Sum.Split, 
                                                    Number.Whole = Sum.Whole, 
                                                    Number.NotAneuploid = Sum.Eu, 
                                                    Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}


# MSI: 
TCGA.Split.MSI$Category<- factor(TCGA.Split.MSI$Category, 
                                 levels= c("Stable", "Intermediate", "Instable" ))


TCGA.Split.MSI$y<-1
TCGA.Split.MSI$ratio<- TCGA.Split.MSI$Number.Split/TCGA.Split.MSI$Number.Whole
pdf("Fig2A_TCGA.MSI_ratio.pdf", width = 6, height = 4)
plot(
ggplot(TCGA.Split.MSI, 
       aes(x=Category, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(0.7,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.MSI.TCGA_Tile_TCGA.pdf
# 6x4
# Figure 2D

# Chi-Squared test: 
# TCGA: none vs int
# TCGA: none vs high



# Total
TCGA.Split.MSI$PercentWCA<- 17*(TCGA.Split.MSI$Number.Whole/(TCGA.Split.MSI$Number.Whole+TCGA.Split.MSI$Number.Split + TCGA.Split.MSI$Number.NotAneuploid))
TCGA.Split.MSI$PercentSplit<- 17*(TCGA.Split.MSI$Number.Split/(TCGA.Split.MSI$Number.Whole+TCGA.Split.MSI$Number.Split + TCGA.Split.MSI$Number.NotAneuploid))

TCGA.Split.MSI.melt<- melt(TCGA.Split.MSI[c(1,8,9)])
pdf("Fig2A_TCGA.MSI.Count.pdf", width = 6, height = 4)
plot(
ggplot( TCGA.Split.MSI.melt, 
        aes(x=Category, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per tumor")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.MSI.TCGA.PercentpqWCA.pdf
# 6x4
#Figure 2D
TCGA.Split.MSI

#       Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split y     ratio PercentWCA PercentSplit
#1       Stable         6057         4029               35406         60        1 1.5033507  1.5056054    2.2634529
#2 Intermediate        27626        17541               68461         61        1 1.5749387  2.6243268    4.1331538
#3     Instable          245          289                4600         45        1 0.8477509  0.9569536    0.8112583
chisq.test(data.frame(c(6057, 4029), c(27626, 17541)))$p.value #    None to Intermediate: p= 0.03979704
chisq.test(data.frame(c(6057, 4029), c(245, 289)))$p.value     #    None to High: p= 1.097391e-10





   ##### pq split: Tumor Grade (TCGA)                               (Figure 2A) #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between  TCGA and MSK

# TCGA Per Tumor type analysis: 
# TCGA HAS VERY LIMITED METASTATIC SAMPLES AND MOST OF THEM ARE FROM ONLY ONE TISSUE TYPE. NOT REPRESENTATIVE. 


TCGA_Group<- list(G1.Low = subset(TCGA_Sample, GRADE %in% c( "G1", "Low Grade"))$SAMPLE_ID, 
                  G2.G3 = subset(TCGA_Sample, GRADE %in% c("G2", "G3"))$SAMPLE_ID, 
                  G4.High = subset(TCGA_Sample, GRADE %in% c("G4", "High Grade"))$SAMPLE_ID )


# TCGA chromosome arm data
TCGA.Split.Grade<- data.frame(Category= character(), 
                                   Number.Split = as.numeric(),
                                   Number.Whole =as.numeric(), 
                                   Number.NotAneuploid = as.numeric(), 
                                   Percent_Split= as.numeric())

for (i in 1:3){ 
  SubsetType<- subset(TCGA_AneuploidyNA0, Sample %in% TCGA_Group[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                       paste0(SubsetType$'2p', SubsetType$'2q'), 
                       paste0(SubsetType$'3p', SubsetType$'3q'), 
                       paste0(SubsetType$'4p', SubsetType$'4q'),
                       paste0(SubsetType$'5p', SubsetType$'5q'),
                       paste0(SubsetType$'6p', SubsetType$'6q'),
                       paste0(SubsetType$'7p', SubsetType$'7q'),
                       paste0(SubsetType$'8p', SubsetType$'8q'),
                       paste0(SubsetType$'9p', SubsetType$'9q'),
                       paste0(SubsetType$'10p', SubsetType$'10q'),
                       paste0(SubsetType$'11p', SubsetType$'11q'),
                       paste0(SubsetType$'12p', SubsetType$'12q'),
                       paste0(SubsetType$'16p', SubsetType$'16q'),
                       paste0(SubsetType$'17p', SubsetType$'17q'),
                       paste0(SubsetType$'18p', SubsetType$'18q'),
                       paste0(SubsetType$'19p', SubsetType$'19q'),
                       paste0(SubsetType$'20p', SubsetType$'20q')  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  TCGA.Split.Grade<- rbind(TCGA.Split.Grade, data.frame(Category= names(TCGA_Group)[i], 
                                                                  Number.Split= Sum.Split, 
                                                                  Number.Whole = Sum.Whole, 
                                                                  Number.NotAneuploid = Sum.Eu, 
                                                                  Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}


# Grade: 
TCGA.Split.Grade$Category<- factor(TCGA.Split.Grade$Category, 
                                   levels= c("G1.Low", "G2.G3", "G4.High" ))


TCGA.Split.Grade$y<-1
TCGA.Split.Grade$ratio<- TCGA.Split.Grade$Number.Split/TCGA.Split.Grade$Number.Whole

pdf("Fig2A_TCGA.grade.ratio.pdf", width = 6, height = 4)
plot(
ggplot(TCGA.Split.Grade, 
       aes(x=Category, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(1,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.PriMet.TCGA.SplitWholeRatio_Tile.pdf
# 6x4
# Figure 2D

# Chi-Squared test: 
# TCGA: (G1.Low to G2/G3)   p= 0.03411529
# TCGA: (G1.Low to G4.High) p= 0.0002954468



# Total
TCGA.Split.Grade$PercentWCA<- 17*(TCGA.Split.Grade$Number.Whole/(TCGA.Split.Grade$Number.Whole+TCGA.Split.Grade$Number.Split + TCGA.Split.Grade$Number.NotAneuploid))
TCGA.Split.Grade$PercentSplit<- 17*(TCGA.Split.Grade$Number.Split/(TCGA.Split.Grade$Number.Whole+TCGA.Split.Grade$Number.Split + TCGA.Split.Grade$Number.NotAneuploid))

Split.Metastasis.melt<- melt(TCGA.Split.Grade[c(1,8,9)])

pdf("Fig2A_TCGA.grade.Count.pdf", width = 5, height = 4)
plot(
ggplot( Split.Metastasis.melt, 
        aes(x=Category, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per tumor")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.PriMet.MSK.TCGA.PercentpqWCA.pdf
# 6x4
#Figure 2D

TCGA.Split.Grade
#Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   G1.Low          761          478                4184         61.42050
#2    G2.G3        12375         6829               38562         64.43970
#3  G4.High         2535         1243                4382         67.09899
chisq.test(data.frame(c(761, 478), c(12375,6829)))$p.value #    G1low to G2/G3: p= 0.03411529
chisq.test(data.frame(c(761, 478), c(2535,1243)))$p.value #   G1Low to G4High: p= 0.0002954468






   ##### pq split: Tumor Stage (TCGA)                               (Figure 2A) #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between  TCGA and MSK

# TCGA Per Tumor type analysis: 
# TCGA HAS VERY LIMITED METASTATIC SAMPLES AND MOST OF THEM ARE FROM ONLY ONE TISSUE TYPE. NOT REPRESENTATIVE. 

TCGA_Stage<- list(StageI = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c( "STAGE 0", "STAGE I", "STAGE IA", "STAGE IB", "STAGE IS"))$PATIENT_ID, 
                  StageII = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE I/II (NOS)", "STAGE II", "STAGE IIA", "STAGE IIB", "STAGE IIC"))$PATIENT_ID, 
                  StageIII = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE III", "STAGE IIIA", "STAGE IIIB", "STAGE IIIC"))$PATIENT_ID, 
                  StageIV = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE IV", "STAGE IVA", "STAGE IVB", "STAGE IVC"))$PATIENT_ID)

TCGA_AneuploidyNA0$PATIENT_ID<- sub("-[^-]*$", "", TCGA_AneuploidyNA0$Sample)

# TCGA chromosome arm data
TCGA.Split.Stage<- data.frame(Category= character(), 
                                   Number.Split = as.numeric(),
                                   Number.Whole =as.numeric(), 
                                   Number.NotAneuploid = as.numeric(), 
                                   Percent_Split= as.numeric())

for (i in 1:4){ 
  SubsetType<- subset(TCGA_AneuploidyNA0, PATIENT_ID %in% TCGA_Stage[[i]] )
  TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                       paste0(SubsetType$'2p', SubsetType$'2q'), 
                       paste0(SubsetType$'3p', SubsetType$'3q'), 
                       paste0(SubsetType$'4p', SubsetType$'4q'),
                       paste0(SubsetType$'5p', SubsetType$'5q'),
                       paste0(SubsetType$'6p', SubsetType$'6q'),
                       paste0(SubsetType$'7p', SubsetType$'7q'),
                       paste0(SubsetType$'8p', SubsetType$'8q'),
                       paste0(SubsetType$'9p', SubsetType$'9q'),
                       paste0(SubsetType$'10p', SubsetType$'10q'),
                       paste0(SubsetType$'11p', SubsetType$'11q'),
                       paste0(SubsetType$'12p', SubsetType$'12q'),
                       paste0(SubsetType$'16p', SubsetType$'16q'),
                       paste0(SubsetType$'17p', SubsetType$'17q'),
                       paste0(SubsetType$'18p', SubsetType$'18q'),
                       paste0(SubsetType$'19p', SubsetType$'19q'),
                       paste0(SubsetType$'20p', SubsetType$'20q')  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  TCGA.Split.Stage<- rbind(TCGA.Split.Stage, data.frame(Category= names(TCGA_Stage)[i], 
                                                                  Number.Split= Sum.Split, 
                                                                  Number.Whole = Sum.Whole, 
                                                                  Number.NotAneuploid = Sum.Eu, 
                                                                  Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.Stage
#   Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   StageI         6245         4898               22653         56.04415
#2  StageII         8889         5418               20747         62.13043
#3 StageIII         6489         4588               16582         58.58084
#4  StageIV         3613         2086                8088         63.39709
chisq.test(data.frame(c(6245, 4898), c(8889,5418)))$p.value # 1.140514e-22  Stage I vs II: 2.438092e-22
chisq.test(data.frame(c(6245, 4898), c(6489,4588)))$p.value # 0.0001396644  Stage I vs III: 0.0001418962
chisq.test(data.frame(c(6245, 4898), c(3613,2086)))$p.value # 5.798285e-20  Stage I vs IV: 2.019691e-19

## Plot ### 

TCGA.Split.Stage$Category<- factor(TCGA.Split.Stage$Category, 
                             levels= c("StageI", "StageII", 
                                       "StageIII","StageIV" ))


TCGA.Split.Stage$y<-1
TCGA.Split.Stage$ratio<- TCGA.Split.Stage$Number.Split/TCGA.Split.Stage$Number.Whole

pdf("Fig2A_TCGA.stage.ratio.pdf", width = 5, height = 4)
plot(
ggplot(TCGA.Split.Stage, aes(x=Category, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(1,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.TCGA.Stage_Tile.pdf
# 6x4
#TCGA.Split.Stage$ratio

# Total
TCGA.Split.Stage$PercentWCA<- 17*(TCGA.Split.Stage$Number.Whole/(TCGA.Split.Stage$Number.Whole+TCGA.Split.Stage$Number.Split + TCGA.Split.Stage$Number.NotAneuploid))
TCGA.Split.Stage$PercentSplit<- 17*(TCGA.Split.Stage$Number.Split/(TCGA.Split.Stage$Number.Whole+TCGA.Split.Stage$Number.Split + TCGA.Split.Stage$Number.NotAneuploid))

TCGA.Split.Stage.melt<- melt(TCGA.Split.Stage[c(1,8,9)])

pdf("Fig2A_TCGA.stage.count.pdf", width = 5, height = 4)
plot(
ggplot( TCGA.Split.Stage.melt, 
        aes(x=Category, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per stage")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.TCGA.Stage.pdf
# 6x4





   ##### pq split: Genome Doubling (TCGA)                           (Figure 2A) #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation  TCGA


# TCGA Genome Doubling analysis: 
TCGA.Split.GD<- data.frame(Category= character(), 
                           Number.Split = as.numeric(),
                           Number.Whole =as.numeric(), 
                           Number.NotAneuploid = as.numeric(), 
                           Percent_Split= as.numeric())

SubsetType<- subset(TCGA_AneuploidyNA0, Genome_doublings == 0 )
TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                     paste0(SubsetType$'2p', SubsetType$'2q'), 
                     paste0(SubsetType$'3p', SubsetType$'3q'), 
                     paste0(SubsetType$'4p', SubsetType$'4q'),
                     paste0(SubsetType$'5p', SubsetType$'5q'),
                     paste0(SubsetType$'6p', SubsetType$'6q'),
                     paste0(SubsetType$'7p', SubsetType$'7q'),
                     paste0(SubsetType$'8p', SubsetType$'8q'),
                     paste0(SubsetType$'9p', SubsetType$'9q'),
                     paste0(SubsetType$'10p', SubsetType$'10q'),
                     paste0(SubsetType$'11p', SubsetType$'11q'),
                     paste0(SubsetType$'12p', SubsetType$'12q'),
                     paste0(SubsetType$'16p', SubsetType$'16q'),
                     paste0(SubsetType$'17p', SubsetType$'17q'),
                     paste0(SubsetType$'18p', SubsetType$'18q'),
                     paste0(SubsetType$'19p', SubsetType$'19q'),
                     paste0(SubsetType$'20p', SubsetType$'20q')  )
Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))

TCGA.Split.GD<- rbind(TCGA.Split.GD, data.frame(Category= "No Doubling", 
                                                Number.Split= Sum.Split, 
                                                Number.Whole = Sum.Whole, 
                                                Number.NotAneuploid = Sum.Eu, 
                                                Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
# Now add GD >0
SubsetType<- subset(TCGA_AneuploidyNA0, Genome_doublings != 0 )
TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                     paste0(SubsetType$'2p', SubsetType$'2q'), 
                     paste0(SubsetType$'3p', SubsetType$'3q'), 
                     paste0(SubsetType$'4p', SubsetType$'4q'),
                     paste0(SubsetType$'5p', SubsetType$'5q'),
                     paste0(SubsetType$'6p', SubsetType$'6q'),
                     paste0(SubsetType$'7p', SubsetType$'7q'),
                     paste0(SubsetType$'8p', SubsetType$'8q'),
                     paste0(SubsetType$'9p', SubsetType$'9q'),
                     paste0(SubsetType$'10p', SubsetType$'10q'),
                     paste0(SubsetType$'11p', SubsetType$'11q'),
                     paste0(SubsetType$'12p', SubsetType$'12q'),
                     paste0(SubsetType$'16p', SubsetType$'16q'),
                     paste0(SubsetType$'17p', SubsetType$'17q'),
                     paste0(SubsetType$'18p', SubsetType$'18q'),
                     paste0(SubsetType$'19p', SubsetType$'19q'),
                     paste0(SubsetType$'20p', SubsetType$'20q')  )
Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))

TCGA.Split.GD<- rbind(TCGA.Split.GD, data.frame(Category= "Genome_Doubling", 
                                                Number.Split= Sum.Split, 
                                                Number.Whole = Sum.Whole, 
                                                Number.NotAneuploid = Sum.Eu, 
                                                Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))



#TCGA.Split.GD
#Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1     No Doubling        14239         8036               93325         63.92368
#32 Genome_Doubling        22151        16217               24906         57.73301

chisq.test(data.frame(c(14239, 8036), c(22151,16217)))$p.value #   TCGA GD: p= 8.113979e-51




## Plot ### 

TCGA.Split.GD$Category<- factor(TCGA.Split.GD$Category, 
                                   levels= c("No Doubling", 
                                             "Genome_Doubling" ))


TCGA.Split.GD$y<-1
TCGA.Split.GD$ratio<- TCGA.Split.GD$Number.Split/TCGA.Split.GD$Number.Whole

pdf("Fig2A_TCGA.GD.ratio.pdf", width = 5, height = 4)
plot(
ggplot(TCGA.Split.GD, aes(x=Category, y=y, fill=(Number.Split/Number.Whole)))+
  geom_tile()+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(1,2.1),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  xlab("")+
  ylab("pq Split:MAWC ratio")+
  theme_classic()
)
dev.off()
# plot.TCGA.GD_Tile.pdf
# 6x4
TCGA.Split.GD$ratio

# Total
TCGA.Split.GD$PercentWCA<- 17*(TCGA.Split.GD$Number.Whole/(TCGA.Split.GD$Number.Whole+TCGA.Split.GD$Number.Split + TCGA.Split.GD$Number.NotAneuploid))
TCGA.Split.GD$PercentSplit<- 17*(TCGA.Split.GD$Number.Split/(TCGA.Split.GD$Number.Whole+TCGA.Split.GD$Number.Split + TCGA.Split.GD$Number.NotAneuploid))

TCGA.Split.GD.melt<- melt(TCGA.Split.GD[c(1,8,9)])

pdf("Fig2A_TCGA.GD.count.pdf", width = 5, height = 4)
plot(
ggplot( TCGA.Split.GD.melt, 
        aes(x=Category, y=value, fill=variable))+
  #geom_hline(yintercept=c(0,10,20,30))+
  geom_hline(yintercept=c(0,1,2,3,4,5,6), color= "grey50")+
  geom_bar(position= "dodge", stat="identity")+
  xlab("")+
  ylab("Average number of chromosomes type per stage")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
) 
dev.off()
# plot.TCGA.GD.pdf
# 6x4
# Figure 2F


#### Logistic Regression models: Data Prep #####

### data prep  for MSK 

MergeChrmMSK<- data.frame(
  Sample = MSK_Aneuploidy$SAMPLE_ID,
  Chrm1 = paste0(MSK_Aneuploidy$X1p, MSK_Aneuploidy$X1q),
  Chrm2 = paste0(MSK_Aneuploidy$X2p, MSK_Aneuploidy$X2q),
  Chrm3 = paste0(MSK_Aneuploidy$X3p, MSK_Aneuploidy$X3q),
  Chrm4 = paste0(MSK_Aneuploidy$X4p, MSK_Aneuploidy$X4q),
  Chrm5 = paste0(MSK_Aneuploidy$X5p, MSK_Aneuploidy$X5q),
  Chrm6 = paste0(MSK_Aneuploidy$X6p, MSK_Aneuploidy$X6q),
  Chrm7 = paste0(MSK_Aneuploidy$X7p, MSK_Aneuploidy$X7q),
  Chrm8 = paste0(MSK_Aneuploidy$X8p, MSK_Aneuploidy$X8q),
  Chrm9 = paste0(MSK_Aneuploidy$X9p, MSK_Aneuploidy$X9q),
  Chrm10 = paste0(MSK_Aneuploidy$X10p, MSK_Aneuploidy$X10q),
  Chrm11 = paste0(MSK_Aneuploidy$X11p, MSK_Aneuploidy$X11q),
  Chrm12 = paste0(MSK_Aneuploidy$X12p, MSK_Aneuploidy$X12q),
  Chrm16 = paste0(MSK_Aneuploidy$X16p, MSK_Aneuploidy$X16q),
  Chrm17 = paste0(MSK_Aneuploidy$X17p, MSK_Aneuploidy$X17q),
  Chrm18 = paste0(MSK_Aneuploidy$X18p, MSK_Aneuploidy$X18q),
  Chrm19 = paste0(MSK_Aneuploidy$X19p, MSK_Aneuploidy$X19q), 
  Chrm20 = paste0(MSK_Aneuploidy$X20p, MSK_Aneuploidy$X20q)
)

MergeChrmMSK_PercentSplit<- MergeChrmMSK

for (i in 1:length(MergeChrmMSK_PercentSplit$Chrm1)){ 
  for (w in 2:18){
    if (MergeChrmMSK[i,w] %in% c("11", "-1-1") ){ #label whole chrm gains/losses
      MergeChrmMSK_PercentSplit[i,w] <- "Whole"
    } else if (MergeChrmMSK[i,w] %in% c("00") ){#label neutral non-aneuploid 
      MergeChrmMSK_PercentSplit[i,w] <- "Neutral"
    } else if (MergeChrmMSK[i,w] %in% c("10", "-10", "1-1", "-11", "01", "0-1") ){ #label split 
      MergeChrmMSK_PercentSplit[i,w] <- "Split"
    } else {
      MergeChrmMSK_PercentSplit[i,w] <- "NA"
    }
  }
} # 


MergeChrmMSK_PercentSplit$NumNeutral<-NA 
MergeChrmMSK_PercentSplit$NumWhole<-NA 
MergeChrmMSK_PercentSplit$NumSplit<-NA 
MergeChrmMSK_PercentSplit$SplitofAneu<-NA 
MergeChrmMSK_PercentSplit$PercentSplit<-NA 
MergeChrmMSK_PercentSplit$PercentWhole<-NA 


for (i in 1:length(MergeChrmMSK_PercentSplit$Sample)){
  MergeChrmMSK_PercentSplit$NumNeutral[i] <- sum(MergeChrmMSK_PercentSplit[i,2:18] == "Neutral") # Neutral
  MergeChrmMSK_PercentSplit$NumWhole[i] <- sum(MergeChrmMSK_PercentSplit[i,2:18] == "Whole") # whole chrm 
  MergeChrmMSK_PercentSplit$NumSplit[i] <- sum(MergeChrmMSK_PercentSplit[i,2:18] == "Split") #  split chromosome
  MergeChrmMSK_PercentSplit$SplitofAneu[i] <-  MergeChrmMSK_PercentSplit$NumSplit[i]/ (MergeChrmMSK_PercentSplit$NumWhole[i] + MergeChrmMSK_PercentSplit$NumSplit[i]) 
  MergeChrmMSK_PercentSplit$PercentSplit[i] <-  MergeChrmMSK_PercentSplit$NumSplit[i]/ (MergeChrmMSK_PercentSplit$NumWhole[i] + MergeChrmMSK_PercentSplit$NumSplit[i] + MergeChrmMSK_PercentSplit$NumNeutral[i]) 
  MergeChrmMSK_PercentSplit$PercentWhole[i] <-  MergeChrmMSK_PercentSplit$NumWhole[i]/ (MergeChrmMSK_PercentSplit$NumWhole[i] + MergeChrmMSK_PercentSplit$NumSplit[i] + MergeChrmMSK_PercentSplit$NumNeutral[i]) 
}


# Merge Percent splitting with data about the sample
# now do Logistic regression
# Per chromosome
# and make an average across chromosomes
MSK.AllSamples <- unique(MergeChrmMSK_PercentSplit$Sample)

genes <- c("TP53", "PIK3CA", "LRP1B", "KRAS", "APC",
           "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A",
           "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP",
           "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP",
           "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5",
           "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR")

# keep only deleterious mutations in the genes of interest
# (and only samples that are in the analysis set)
MSK_Mutation2 <- subset(MSK_Mutation,
                        Hugo_Symbol %in% genes &
                          !(Variant_Classification %in% ignoreMutations) &
                          Tumor_Sample_Barcode %in% MSK.AllSamples)

# sample x gene count table, with all samples and genes forced as levels
# so samples without mutations get a row of zeros and column order is fixed
mut_counts <- table(
  factor(MSK_Mutation2$Tumor_Sample_Barcode, levels = MSK.AllSamples),
  factor(MSK_Mutation2$Hugo_Symbol,          levels = genes)
)

# convert counts to 0/1 presence (replaces unique() + %in% + if statements)
MSK_Mutations3 <- data.frame(
  TumorID = MSK.AllSamples,
  (unclass(mut_counts) > 0) * 1L,
  row.names = NULL,
  check.names = FALSE
)

colSums(MSK_Mutations3[2:length(MSK_Mutations3)])
# MSK has no mutations for LRP1B, FAT4, PDE4DIP, TRRAP and UBR5

MSK_Aneuploid$SumAneuploid<- rowSums(abs(MSK_Aneuploid[,3:41]))
colnames(MSK_Aneuploid)
colnames(MSK_Info)


# Get sample ID, metastasis, cancer type, 
MSK_LM.Split<- merge(MergeChrmMSK_PercentSplit, MSK_Info[,c("Sample ID","Cancer Type", "Sample Type", "MSI Type")], by.x="Sample", by.y="Sample ID")
MSK_LM.Split<- merge(MSK_LM.Split, MSK_Aneuploid[,c("SAMPLE_ID","SumAneuploid")], by.x="Sample", by.y="SAMPLE_ID")


MSK_LM.Split2<- merge(MSK_LM.Split, MSK_Mutations3, 
                      by.x="Sample", by.y="TumorID")

MSK_LM.Split2$Metastasis<- MSK_LM.Split2$"Sample Type" == "Metastasis"


# Get number of indels: 
ListIndelHigh<- subset(MSK.indel, Freq>0)$Var1
MSK_LM.Split2$indel<- MSK_LM.Split2$Sample %in% ListIndelHigh

# Add MSI? 
MSK_LM.Split2$MSI<- MSK_LM.Split2$`MSI Type`

# find a cell line without aneuploidy to set as reference for other tissues. 
subset(MSK_LM.Split2, SumAneuploid == 0)
#MSK_LM.Split2$`Cancer Type`[196]<- c("Reference") # sample with no aneuploidy 

table(MSK_LM.Split2$`Cancer Type`)
MSK_LM.Split2$`Cancer Type` <- factor(MSK_LM.Split2$`Cancer Type`, 
                                      levels= c("Reference",  "Breast Cancer" ,    "Endometrial Cancer" ,     "Bladder Cancer",                      
                                                "Hepatobiliary Cancer"                    , "Esophagogastric Cancer"  ,                "Ovarian Cancer" ,                 
                                                "Non-Small Cell Lung Cancer"                , "Uterine Sarcoma"      ,                 "Germ Cell Tumor"        ,              
                                                "Small Cell Lung Cancer"   ,             "Colorectal Cancer"   ,                  "Gastrointestinal Stromal Tumor"    ,   
                                                "Pancreatic Cancer"       ,              "Prostate Cancer"     ,                  "Thyroid Cancer"           ,            
                                                "Anal Cancer"              ,             "Skin Cancer, Non-Melanoma"   ,          "Renal Cell Carcinoma"   ,              
                                                "Head and Neck Cancer"      ,            "Salivary Gland Cancer"     ,            "Cervical Cancer"        ,              
                                                "Mesothelioma"             ,             "Melanoma"                  ,            "Soft Tissue Sarcoma"    ,              
                                                "Appendiceal Cancer"       ,             "Small Bowel Cancer"        ,            "Gastrointestinal Neuroendocrine Tumor"
                                      ))# Set thyroid cancer as reference because it has low aneuploidy

# samples in MSK-MET merged data MSK_LM.Split2 == 25, 775 (all) 





####
### Data prep for  TCGA: 
MergeChrmTCGA_PercentSplit<- data.frame(
  Sample = TCGA_AneuploidyNA0$Sample, 
  Chrm1 = paste0(TCGA_AneuploidyNA0$'1p', TCGA_AneuploidyNA0$'1q'),
  Chrm2 = paste0(TCGA_AneuploidyNA0$'2p', TCGA_AneuploidyNA0$'2q'),
  Chrm3 = paste0(TCGA_AneuploidyNA0$'3p', TCGA_AneuploidyNA0$'3q'),
  Chrm4 = paste0(TCGA_AneuploidyNA0$'4p', TCGA_AneuploidyNA0$'4q'),
  Chrm5 = paste0(TCGA_AneuploidyNA0$'5p', TCGA_AneuploidyNA0$'5q'),
  Chrm6 = paste0(TCGA_AneuploidyNA0$'6p', TCGA_AneuploidyNA0$'6q'),
  Chrm7 = paste0(TCGA_AneuploidyNA0$'7p', TCGA_AneuploidyNA0$'7q'),
  Chrm8 = paste0(TCGA_AneuploidyNA0$'8p', TCGA_AneuploidyNA0$'8q'),
  Chrm9 = paste0(TCGA_AneuploidyNA0$'9p', TCGA_AneuploidyNA0$'9q'),
  Chrm10 = paste0(TCGA_AneuploidyNA0$'10p', TCGA_AneuploidyNA0$'10q'),
  Chrm11 = paste0(TCGA_AneuploidyNA0$'11p', TCGA_AneuploidyNA0$'11q'),
  Chrm12 = paste0(TCGA_AneuploidyNA0$'12p', TCGA_AneuploidyNA0$'12q'),
  Chrm16 = paste0(TCGA_AneuploidyNA0$'16p', TCGA_AneuploidyNA0$'16q'),
  Chrm17 = paste0(TCGA_AneuploidyNA0$'17p', TCGA_AneuploidyNA0$'17q'),
  Chrm18 = paste0(TCGA_AneuploidyNA0$'18p', TCGA_AneuploidyNA0$'18q'),
  Chrm19 = paste0(TCGA_AneuploidyNA0$'19p', TCGA_AneuploidyNA0$'19q'),
  Chrm20 = paste0(TCGA_AneuploidyNA0$'20p', TCGA_AneuploidyNA0$'20q')
)

MergeChrmTCGA_PercentSplit2<- MergeChrmTCGA_PercentSplit

for (i in 1:length(MergeChrmTCGA_PercentSplit2$Sample)){ 
  for (w in 2:18){
    if (MergeChrmTCGA_PercentSplit[i,w] %in% c("11", "-1-1") ){ #label whole chrm gains/losses
      MergeChrmTCGA_PercentSplit2[i,w] <- "Whole"
    } else if (MergeChrmTCGA_PercentSplit[i,w] %in% c("00") ){#label neutral non-aneuploid 
      MergeChrmTCGA_PercentSplit2[i,w] <- "Neutral"
    } else if (MergeChrmTCGA_PercentSplit[i,w] %in% c("10", "-10", "1-1", "-11", "01", "0-1") ){ #label split 
      MergeChrmTCGA_PercentSplit2[i,w] <- "Split"
    } else {
      MergeChrmTCGA_PercentSplit2[i,w] <- "NA"
    }
  }
} # 


MergeChrmTCGA_PercentSplit2$NumNeutral<-NA 
MergeChrmTCGA_PercentSplit2$NumWhole<-NA 
MergeChrmTCGA_PercentSplit2$NumSplit<-NA 
MergeChrmTCGA_PercentSplit2$SplitofAneu<-NA 
MergeChrmTCGA_PercentSplit2$PercentSplit<-NA 
MergeChrmTCGA_PercentSplit2$PercentWhole<-NA 

for (i in 1:length(MergeChrmTCGA_PercentSplit2$Sample)){
  MergeChrmTCGA_PercentSplit2$NumNeutral[i] <- sum(MergeChrmTCGA_PercentSplit2[i,2:18] == "Neutral") # Neutral
  MergeChrmTCGA_PercentSplit2$NumWhole[i] <- sum(MergeChrmTCGA_PercentSplit2[i,2:18] == "Whole") # whole chrm 
  MergeChrmTCGA_PercentSplit2$NumSplit[i] <- sum(MergeChrmTCGA_PercentSplit2[i,2:18] == "Split") #  split chromosome
  MergeChrmTCGA_PercentSplit2$SplitofAneu[i] <-  MergeChrmTCGA_PercentSplit2$NumSplit[i]/ (MergeChrmTCGA_PercentSplit2$NumWhole[i] + MergeChrmTCGA_PercentSplit2$NumSplit[i]) 
  MergeChrmTCGA_PercentSplit2$PercentSplit[i] <-  MergeChrmTCGA_PercentSplit2$NumSplit[i]/ (MergeChrmTCGA_PercentSplit2$NumWhole[i] + MergeChrmTCGA_PercentSplit2$NumSplit[i] + MergeChrmTCGA_PercentSplit2$NumNeutral[i]) 
  MergeChrmTCGA_PercentSplit2$PercentWhole[i] <-  MergeChrmTCGA_PercentSplit2$NumWhole[i]/ (MergeChrmTCGA_PercentSplit2$NumWhole[i] + MergeChrmTCGA_PercentSplit2$NumSplit[i] + MergeChrmTCGA_PercentSplit2$NumNeutral[i]) 
} # Sample = 10,522


# Merge Percent splitting with data about the sample
# now do Logistic regression per chromosome and make an average across chromosomes

genes <- c("TP53", "PIK3CA", "LRP1B", "KRAS", "APC",
           "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A",
           "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP",
           "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP",
           "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5",
           "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR")

# only deleterious mutations in the genes of interest
TCGA_Mutation2 <- subset(TCGA_Mutation,
                         Hugo_Symbol %in% genes &
                           !(Variant_Classification %in% ignoreMutations))

TCGA.Samples <- unique(TCGA_AneuploidyNA0$Sample)

# sample x gene count table with fixed gene order
mut_counts <- table(
  factor(TCGA_Mutation2$Tumor_Sample_Barcode, levels = TCGA.Samples),
  factor(TCGA_Mutation2$Hugo_Symbol,          levels = genes)
)

# counts -> 0/1 presence
TCGA_Mutations3 <- data.frame(
  TumorID = TCGA.Samples,
  (unclass(mut_counts) > 0) * 1L,
  row.names = NULL,
  check.names = FALSE
) #TumorID = 10,522


TCGA_LM.Split<- merge(MergeChrmTCGA_PercentSplit2, TCGA_Sample[,c("PATIENT_ID", "SAMPLE_ID", "CANCER_TYPE", "GRADE", "SAMPLE_TYPE", "MSI_SENSOR_SCORE") ], 
                      by.x="Sample", by.y="SAMPLE_ID")
TCGA_LM.Split<- merge(TCGA_LM.Split, TCGA_AneuploidyNA0[,c("Sample", "AneuploidyScore(AS)", "Genome_doublings")], by.x="Sample", by.y="Sample")
TCGA_LM.Split<- merge(TCGA_LM.Split, TCGA_Patient[,c("PATIENT_ID", "AJCC_PATHOLOGIC_TUMOR_STAGE")], by.x="PATIENT_ID", by.y="PATIENT_ID")
# samples: 10,440 (lost 100 samples??)

TCGA_LM.Split2<- merge(TCGA_LM.Split, TCGA_Mutations3, by.x="Sample", by.y="TumorID")
TCGA_LM.Split2$Doubling<- TCGA_LM.Split2$Genome_doublings != 0 # 1+ is labeled "TRUE" , no doubling is "FALSE"
TCGA_LM.Split2$G4High<- TCGA_LM.Split2$GRADE %in% c("G4", "High Grade")
TCGA_LM.Split2<- merge(TCGA_LM.Split2, TCGA_Patient [c("PATIENT_ID", "AJCC_PATHOLOGIC_TUMOR_STAGE")])
TCGA_LM.Split2$StageHigh<- TCGA_LM.Split2$AJCC_PATHOLOGIC_TUMOR_STAGE  %in% c("STAGE III", "STAGE IIIA", "STAGE IIIB", "STAGE IIIC", "STAGE IV", "STAGE IVA","STAGE IVB", "STAGE IVC")


# Add indels: 
TCGA.IndelHigh<- subset(TCGA.indel, Freq>0)$Var1
TCGA_LM.Split2$indel<- TCGA_LM.Split2$Sample %in% TCGA.IndelHigh


# Add MSI: 
TCGA_LM.Split2<- TCGA_LM.Split2 %>% 
  mutate(MSI = case_when(
    MSI_SENSOR_SCORE == 0 ~ "Stable",
    MSI_SENSOR_SCORE > 0 & MSI_SENSOR_SCORE <10 ~ "Intermediate",
    MSI_SENSOR_SCORE >= 10 ~ "Instable",
    TRUE        ~ "NA"  # Catch-all/Else condition
  ))
TCGA_LM.Split2$MSI<- factor(TCGA_LM.Split2$MSI, levels= c("NA", "Stable", "Intermediate", "Instable"))


# subset(TCGA_LM.Split2, AneuploidyScore.AS. == 0)
#TCGA_LM.Split2$CANCER_TYPE[990]<- c("Reference") #TCGA-19-1385-01 Glioblastoma sample with no aneuploidy

TCGA_LM.Split2$CANCER_TYPE <- factor(TCGA_LM.Split2$CANCER_TYPE, 
                                     levels= c("Reference",  "Adrenocortical Carcinoma" ,    "Bladder Cancer" ,     "Breast Cancer",                      
                                               "Cervical Cancer"                    , "Cholangiocarcinoma"  ,                "Colorectal Cancer" ,                 
                                               "Endometrial Cancer"                ,  "Esophagogastric Cancer",              "Glioblastoma"       ,                
                                               "Glioma"                          ,    "Head and Neck Cancer"  ,              "Hepatobiliary Cancer",               
                                               "Leukemia"                          ,  "Mature B-Cell Neoplasms",             "Melanoma"   ,                        
                                               "Miscellaneous Neuroepithelial Tumor", "Non-Seminomatous Germ Cell Tumor",    "Non-Small Cell Lung Cancer" ,
                                               "Ocular Melanoma"                ,     "Ovarian Epithelial Tumor"  ,          
                                               "Pancreatic Cancer"  ,                
                                               "Pheochromocytoma"              ,      "Pleural Mesothelioma"     ,           "Prostate Cancer" ,                   
                                               "Renal Clear Cell Carcinoma"   ,       "Renal Non-Clear Cell Carcinoma"  ,    "Sarcoma"    ,                        
                                               "Seminoma"                    ,        "Thymic Epithelial Tumor",  "Thyroid Cancer" ))# Set thyroid cancer as reference because it has low aneuploidy




   #####  MSK: pq split                                             (Figure 2G) ####

LogisticModelPerChrmMSK_Split<- data.frame()
LMPPerChrmMSK_Split<- data.frame()

for (i in c(2:18)){ # Per chromosome arm
  Logistic<- glm(MSK_LM.Split2[,i]=="Split" ~ relevel(`Cancer Type`, ref = "Pancreatic Cancer") + #cancer types
                
                APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
                FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
                NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
                
                indel+ # Does sample have indels? FALSE= No indel, TRUE= has 1+ indels
                MSI + 
                Metastasis  # is it a metastasis? 
              
              , data = MSK_LM.Split2, 
              na.action = na.exclude , 
              family = "binomial"
  )
  LogisticModelPerChrmMSK_Split<- rbind(LogisticModelPerChrmMSK_Split, (coef(Logistic))) # Get Odds Ratio , not coefficient
  
  LMPPerChrmMSK_Split<- rbind(LMPPerChrmMSK_Split, coef(summary(Logistic))[,4]) #this is Pr(<|t|), pvalue for t estimate. 
}
# using "reference" as the tumor type comparison factor, a cell line with no pq split

colnames(LogisticModelPerChrmMSK_Split) <- c("Intercept", 
                                           "Breast Cancer" ,  "Endometrial Cancer" , "Bladder Cancer",                      
                                           "Hepatobiliary Cancer"                    , 
                                           "Esophagogastric Cancer"  ,                "Ovarian Cancer" ,                 
                                           "Non-Small Cell Lung Cancer"                , "Uterine Sarcoma"      ,                 "Germ Cell Tumor"        ,              
                                           "Small Cell Lung Cancer"   ,             "Colorectal Cancer"   ,                  "Gastrointestinal Stromal Tumor"    ,   
                                           #"Pancreatic Cancer"       ,              
                                           "Prostate Cancer"     ,                  "Thyroid Cancer"           ,            
                                           "Anal Cancer"              ,             "Skin Cancer, Non-Melanoma"   ,          "Renal Cell Carcinoma"   ,              
                                           "Head and Neck Cancer"      ,            "Salivary Gland Cancer"     ,            "Cervical Cancer"        ,              
                                           "Mesothelioma"             ,             "Melanoma"                  ,            "Soft Tissue Sarcoma"    ,              
                                           "Appendiceal Cancer"       ,             "Small Bowel Cancer"        ,            "Gastrointestinal Neuroendocrine Tumor",
                                           
                                           "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                           "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                           "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                           "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                           "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                           "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                           
                                           "Indel",
                                           "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                                           "Metastasis")
LogisticModelPerChrmMSK_Split<- rbind(LogisticModelPerChrmMSK_Split, colMeans(LogisticModelPerChrmMSK_Split))
rownames(LogisticModelPerChrmMSK_Split) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                           "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                           "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20", "Mean")
plot.MSK.LMSplit<- data.frame(t(LogisticModelPerChrmMSK_Split))
plot.MSK.LMSplit$Factor<- factor(rownames(plot.MSK.LMSplit), 
                                 level= rownames(plot.MSK.LMSplit))


# format p-values
colnames(LMPPerChrmMSK_Split) <- c("Intercept", 
                                   "Breast Cancer" , "Endometrial Cancer" ,   "Bladder Cancer",                      
                                   "Hepatobiliary Cancer"                    , 
                                   "Esophagogastric Cancer"  ,                "Ovarian Cancer" ,                 
                                   "Non-Small Cell Lung Cancer"                , "Uterine Sarcoma"      ,                 "Germ Cell Tumor"        ,              
                                   "Small Cell Lung Cancer"   ,             "Colorectal Cancer"   ,                  "Gastrointestinal Stromal Tumor"    ,   
                                   #"Pancreatic Cancer"       ,              
                                   "Prostate Cancer"     ,                  "Thyroid Cancer"           ,            
                                   "Anal Cancer"              ,             "Skin Cancer, Non-Melanoma"   ,          "Renal Cell Carcinoma"   ,              
                                   "Head and Neck Cancer"      ,            "Salivary Gland Cancer"     ,            "Cervical Cancer"        ,              
                                   "Mesothelioma"             ,             "Melanoma"                  ,            "Soft Tissue Sarcoma"    ,              
                                   "Appendiceal Cancer"       ,             "Small Bowel Cancer"        ,            "Gastrointestinal Neuroendocrine Tumor",
                                   
                                   "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                   "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                   "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                   "KRAS", "MED12", "MTOR", "NF1", 
                                   "NOTCH1", "PIK3CA",  "PTEN", "PTPRT", 
                                   "RB1",  "ZFHX3", "TP53", 
                                   
                                   "Indel", 
                                   "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                                   "Metastasis")
rownames(LMPPerChrmMSK_Split) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                   "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                   "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20")
LMPPerChrmMSK_Split<- data.frame(t(LMPPerChrmMSK_Split))
LMPPerChrmMSK_Split$Factor<- factor(rownames(LMPPerChrmMSK_Split), 
                                    level= rownames(LMPPerChrmMSK_Split))

plot.MSK.LMSplit$Type<- c("Intercept", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", #"Tissue Type", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          
                          "Indel", 
                          "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                          "Metastasis"
)


#Plot heatmap of pqsplit effects: 
plot.MSK.LMSplit.melt<-melt(plot.MSK.LMSplit[,c(1:17,19)], na.rm=TRUE)
pvalues.MSK.LMSplit.melt<-melt(LMPPerChrmMSK_Split[,c(1:18)], na.rm=TRUE)
plot.MSK.LMSplit.melt$pvalue<- pvalues.MSK.LMSplit.melt$value

# sort tissue type by clustering them: 
#col<- colorRampPalette(c("blue", "white", "red"))(20)
#heatmap(x = as.matrix(plot.MSK.LMSplit[c(2:28), c(1:17)]), col = col)

plot.MSK.LMSplit.melt$Factor<- factor(plot.MSK.LMSplit.melt$Factor, 
                                      levels = c("Intercept", 
                                                 "Bladder Cancer","Ovarian Cancer", "Non-Small Cell Lung Cancer", "Melanoma", 
                                                 "Esophagogastric Cancer",   
                                                 #"Pancreatic Cancer",  
                                                 "Hepatobiliary Cancer", 
                                                 "Mesothelioma", 
                                                 "Small Bowel Cancer", "Colorectal Cancer",  "Gastrointestinal Stromal Tumor" , "Endometrial Cancer", 
                                                 "Skin Cancer, Non-Melanoma", "Prostate Cancer", 
                                                 "Gastrointestinal Neuroendocrine Tumor" ,  "Thyroid Cancer", "Appendiceal Cancer", "Salivary Gland Cancer", 
                                                 "Breast Cancer",  "Uterine Sarcoma", "Soft Tissue Sarcoma", 
                                                 "Germ Cell Tumor", 
                                                 "Small Cell Lung Cancer", "Cervical Cancer", 
                                                 "Anal Cancer",  "Head and Neck Cancer", "Renal Cell Carcinoma", 
                                                 
                                                 "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                                 "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                                 "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                                 "KRAS", "MED12", "MTOR", "NF1", 
                                                 "NOTCH1", "PIK3CA",  "PTEN", "PTPRT", 
                                                 "RB1",  "ZFHX3", "TP53", 
                                                 
                                                 "Indel",
                                                 "MSI_Stable", "MSI_Intermediate", "MSI_Instable",
                                                 "Metastasis"))

pdf("Fig2B.pdf", width = 10, height = 6)
plot(
ggplot(plot.MSK.LMSplit.melt, aes(x=Factor, y=variable, fill= (value)))+
  geom_tile()+
  geom_point(data=subset(plot.MSK.LMSplit.melt, value>0 & pvalue<5.1E-5), aes(x=Factor, y=variable), shape = 17 )+
  geom_point(data=subset(plot.MSK.LMSplit.melt, value<0 & pvalue<5.1E-5), aes(x=Factor, y=variable), shape = 25 )+
  scale_y_discrete(limits = rev)+
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  ylab("Chromosome")+
  xlab("pq split factor (MSK)")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,
                       name="LM coeffcient") +
  theme_classic()
)
dev.off() 
#Heatmap
# plot.Heatmap.pqSplit.LOR.MSK_SortTissue_shape_pancreatic.pdf
# 17 by 58 tests. bonferroni correction: 0.05/(17*58)= p < 5.1E-5
# 10x6
# reference= "Pancreatic Cancer"




   #####  MSK: Whole Chrm ####

### Count WHOLE chromosome aneuploidy for MSK 
LogisticModelPerChrmMSK_Whole<- data.frame()

for (i in c(2:18)){ # Per chromosome arm
  Logistic<- glm(MSK_LM.Split2[,i]=="Whole" ~ relevel(`Cancer Type`, ref = "Pancreatic Cancer") + #cancer types
                
                APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
                FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
                NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
                
                indel + 
                MSI+ 
                Metastasis  # Is it a high grade tumor? 
              
              , data = MSK_LM.Split2, 
              na.action = na.exclude, 
              family = "binomial"
  )
  LogisticModelPerChrmMSK_Whole<- rbind(LogisticModelPerChrmMSK_Whole, (coef(Logistic)))
}
# using "reference" as the tumor type comparison factor


colnames(LogisticModelPerChrmMSK_Whole) <- c("Intercept", 
                                           "Breast Cancer" ,    "Endometrial Cancer" ,     "Bladder Cancer",                      
                                           "Hepatobiliary Cancer" , 
                                           "Esophagogastric Cancer"  ,                "Ovarian Cancer" ,                 
                                           "Non-Small Cell Lung Cancer"                , "Uterine Sarcoma"      ,                 "Germ Cell Tumor"        ,              
                                           "Small Cell Lung Cancer"   ,             "Colorectal Cancer"   ,                  "Gastrointestinal Stromal Tumor"    ,   
                                           #"Pancreatic Cancer"       ,              
                                           "Prostate Cancer"     ,                  "Thyroid Cancer"           ,            
                                           "Anal Cancer"              ,             "Skin Cancer, Non-Melanoma"   ,          "Renal Cell Carcinoma"   ,              
                                           "Head and Neck Cancer"      ,            "Salivary Gland Cancer"     ,            "Cervical Cancer"        ,              
                                           "Mesothelioma"             ,             "Melanoma"                  ,            "Soft Tissue Sarcoma"    ,              
                                           "Appendiceal Cancer"       ,             "Small Bowel Cancer"        ,            "Gastrointestinal Neuroendocrine Tumor",
                                           
                                           "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                           "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                           "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                           "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                           "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                           "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                           
                                           "Indel", 
                                           "MSI_Intermediate", "MSI_Instable", 
                                           "Metastasis")

LogisticModelPerChrmMSK_Whole<- rbind(LogisticModelPerChrmMSK_Whole, colMeans(LogisticModelPerChrmMSK_Whole))
rownames(LogisticModelPerChrmMSK_Whole) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                           "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                           "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20", "Mean")


plot.MSK.LMWhole<- data.frame(t(LogisticModelPerChrmMSK_Whole))
plot.MSK.LMWhole$Factor<- factor(rownames(plot.MSK.LMWhole), 
                                 level= rownames(plot.MSK.LMWhole))
plot.MSK.LMWhole$Type<- c("Intercept", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                          "Tissue Type", "Tissue Type", #"Tissue Type", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                          "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                          "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                          
                          "Indel", 
                          "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                          "Metastasis"
)

# Plot the average (absolute) effect of each factor: 
plot.MSK.LMWholeMean<- plot.MSK.LMWhole
plot.MSK.LMWholeMean$AbsMean<- rowMeans((plot.MSK.LMWholeMean[,1:17]))

ggplot(plot.MSK.LMWholeMean, aes(x=Factor, y=AbsMean, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Logistic odds ratio:\nMSK Whole Chromosome Aneuploid Count: Absolute Mean")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.Whole.LOR.AbsMean.MSK_color.pdf
# 8x4
# reference= "Pancreatic Cancer"



   #####  MSK: all chrm                                             (Figure 2H, 2I, 2J) ####
# mean Split= 2.1, median = 2 
LMpqMSK<- glm(MSK_LM.Split2$PercentSplit > (2/17) ~ relevel(`Cancer Type`, ref = "Pancreatic Cancer") + #cancer types. > 2 (median)
               
               APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
               FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
               NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
               
               indel+
               MSI  +
               Metastasis  # Is it a high grade tumor? 
             
             , data = MSK_LM.Split2, 
             na.action = na.exclude, 
             family = "binomial"
)
LM.MSK.pq<- data.frame(factor=c("Intercept", 
                                "Breast Cancer" ,    "Endometrial Cancer" ,     "Bladder Cancer",                      
                                "Hepatobiliary Cancer", 
                                "Esophagogastric Cancer"  ,                "Ovarian Cancer" ,                 
                                "Non-Small Cell Lung Cancer"                , "Uterine Sarcoma"      ,                 "Germ Cell Tumor"        ,              
                                "Small Cell Lung Cancer"   ,             "Colorectal Cancer"   ,                  "Gastrointestinal Stromal Tumor"    ,   
                                # "Pancreatic Cancer"       ,              
                                "Prostate Cancer"     ,                  "Thyroid Cancer"           ,            
                                "Anal Cancer"              ,             "Skin Cancer, Non-Melanoma"   ,          "Renal Cell Carcinoma"   ,              
                                "Head and Neck Cancer"      ,            "Salivary Gland Cancer"     ,            "Cervical Cancer"        ,              
                                "Mesothelioma"             ,             "Melanoma"                  ,            "Soft Tissue Sarcoma"    ,              
                                "Appendiceal Cancer"       ,             "Small Bowel Cancer"        ,            "Gastrointestinal Neuroendocrine Tumor",
                                
                                "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                "KRAS",  "MED12", "MTOR", "NF1", 
                                "NOTCH1", "PIK3CA",  "PTEN", "PTPRT", 
                                "RB1", "ZFHX3", "TP53", 
                                
                                "Indel", 
                                "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                                "Metastasis"), 
                       type=c("Intercept", 
                              "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                              "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                              "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                              "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                              "Tissue Type", "Tissue Type", #"Tissue Type", 
                              "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                              "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                              "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                              "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                              "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                              
                              "Indel", 
                              "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                              "Metastasis"
                       ),
                       coefficient= (coef(summary(LMpqMSK)))[,1], 
                       p.value = coef(summary(LMpqMSK))[,4])

pdf("Fig2C.pdf", width = 5, height = 4)
plot(
ggplot(LM.MSK.pq, aes(x=coefficient, y= -log2(p.value), 
                      label= factor, 
                      color= type))+
  geom_vline(xintercept = 0)+
  geom_hline(yintercept = 0)+  
  geom_point()+
  #geom_text(hjust=0, vjust=0)+
  scale_color_manual(values=c("#E76BF3", "gold2", "darkorange2", "black","black","black","#0072B2", "grey50"))+
  geom_hline(yintercept = -log2(0.05/986), color="grey70")+
  ylab("-log2(pvalue)")+
  xlab("Logistic Odds Ratio:\nMSK percent pq split")+
  theme_classic()
)
dev.off()
#Figure 2C pq split]
# LOR.MSK.pqsplit_pancreatic.pdf
# ref= Pancreatic Cancer
subset(LM.MSK.pq, p.value< 0.05/986 & coefficient>0)

## Now for whole chrm: 
# mean #MAWC = 1.5, median MAWC = 1
LMpqWCA.MSK<- glm(MSK_LM.Split2$PercentWhole > (2/17) ~ relevel(`Cancer Type`, ref = "Hepatobiliary Cancer") + #cancer types
                   
                   APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
                   FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
                   NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
                   
                   indel + 
                   MSI  + 
                   Metastasis  # Is it a high grade tumor? 
                 
                 , data = MSK_LM.Split2, 
                 na.action = na.exclude, 
                 family = "binomial"
)
LM.MSK.WCA<- data.frame(factor=c("Intercept", 
                                 "Breast Cancer" ,    "Endometrial Cancer" ,     "Bladder Cancer",                      
                                 "Hepatobiliary Cancer" , 
                                 "Esophagogastric Cancer"  ,                "Ovarian Cancer" ,                 
                                 "Non-Small Cell Lung Cancer"                , "Uterine Sarcoma"      ,                 "Germ Cell Tumor"        ,              
                                 "Small Cell Lung Cancer"   ,             "Colorectal Cancer"   ,                  "Gastrointestinal Stromal Tumor"    ,   
                                 #"Pancreatic Cancer"       ,              
                                 "Prostate Cancer"     ,                  "Thyroid Cancer"           ,            
                                 "Anal Cancer"              ,             "Skin Cancer, Non-Melanoma"   ,          "Renal Cell Carcinoma"   ,              
                                 "Head and Neck Cancer"      ,            "Salivary Gland Cancer"     ,            "Cervical Cancer"        ,              
                                 "Mesothelioma"             ,             "Melanoma"                  ,            "Soft Tissue Sarcoma"    ,              
                                 "Appendiceal Cancer"       ,             "Small Bowel Cancer"        ,            "Gastrointestinal Neuroendocrine Tumor",
                                 
                                 "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                 "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                 "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                 "KRAS",  "MED12", "MTOR", "NF1", 
                                 "NOTCH1", "PIK3CA",  "PTEN", "PTPRT", 
                                 "RB1", "ZFHX3", "TP53", 
                                 
                                 "Indel", 
                                 "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                                 "Metastasis"), 
                        type=c("Intercept", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", # "Tissue Type", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               
                               "Indel", 
                               "MSI_Intermediate", "MSI_Instable", "MSI_Stable", 
                               "Metastasis"
                        ),
                        coefficient= (coef(summary(LMpqWCA.MSK)))[,1], 
                        p.value = coef(summary(LMpqWCA.MSK))[,4])

pdf("Fig2D.pdf", width = 5, height = 4)
plot(
ggplot(LM.MSK.WCA, aes(x=coefficient, y= -log2(p.value), 
                       label= factor, 
                       color= type))+
  geom_vline(xintercept = 0)+
  geom_hline(yintercept = 0)+
  geom_point()+
  #geom_text(hjust=0, vjust=0)+
  scale_color_manual(values=c("#E76BF3", "gold2", "darkorange2", "black","black","black", "#0072B2", "grey50"))+
  geom_hline(yintercept = -log2(0.05/986), color="grey70")+
  ylab("-log2(pvalue)")+
  xlab("Logistic Odds Ratio:\nMSK percent WCA")+
  theme_classic()
)
dev.off()
# LOR.MSK.WCA_pancreatic.pdf
# reference= Pancreatic Cancer
subset(LM.MSK.WCA, p.value< 0.05/986 & coefficient>0)


# coefficient whole vs split: 
pdf("Fig2E.pdf", width = 5, height = 4)
plot(
ggplot(LM.MSK.WCA, aes(x=LM.MSK.pq$coefficient, y=coefficient, label= factor, color= type))+
  geom_hline(yintercept = 0)+
  geom_vline(xintercept = 0)+
  geom_point()+
  ylim(-2, 2)+
  xlim(-2, 2)+
  #geom_text(hjust=0, vjust=0)+
  scale_color_manual(values=c("#E76BF3", "gold2", "darkorange2", "black","black","black", "#0072B2", "grey50"))+
  ylab("Logistic Odds Ratio:\n MSK Whole Chrm Aneuploid ")+
  xlab("Logistic Odds Ratio:\n MSK pq-Split Aneuploid")+
  theme_classic()
)
dev.off()
# plot.LOR.WCA.pqSplit.AbsMean.MSK_Pancreatic.pdf
# 8x4


# old colors: "#F8766D" "#A3A500" "#00BF7D" "#00B0F6" "#E76BF3"



   ##### TCGA: pq split                                             (Sup Fig 2C) ####

LogisticModelPerChrmTCGA_Split<- data.frame()
LMPPerChrmTCGA_Split<- data.frame()

Chromosomes<- c("Chrm1","Chrm2","Chrm3","Chrm4","Chrm5","Chrm6","Chrm7","Chrm8","Chrm9","Chrm10",
                "Chrm11","Chrm12","Chrm16","Chrm17","Chrm18","Chrm19","Chrm20")

for (i in Chromosomes){ # Per chromosome arm
  Logistic<- glm(TCGA_LM.Split2[,i]=="Split" ~ relevel(CANCER_TYPE, ref = "Pancreatic Cancer") + #cancer types
                
                APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
                FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
                NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
                
                indel+
                  MSI+ # What is MSI level? NA, Stable, Intermediate, Instable
                G4High + # Is it a high grade tumor? 
                StageHigh+ # Tumor stage = 3 or 4? 
                Doubling  # Genome doubling != 0 
              
              , data = TCGA_LM.Split2, 
              na.action = na.exclude, 
              family = "binomial"
  )
  LogisticModelPerChrmTCGA_Split<- rbind(LogisticModelPerChrmTCGA_Split, Logistic$coefficients)
  LMPPerChrmTCGA_Split<- rbind(LMPPerChrmTCGA_Split, coef(summary(Logistic))[,4]) #this is Pr(<|t|), pvalue for t estimate. 
  
}
# using "reference" as the tumor type comparison factor

colnames(LogisticModelPerChrmTCGA_Split) <- c("Intercept", "Adrenocortical Carcinoma", 
                                            "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                            "Cholangiocarcinoma", "Colorectal Cancer", 
                                            "Endometrial Cancer", "Esophagogastric Cancer", 
                                            "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                            "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                            "Miscellaneous Neuroepithelial Tumor", 
                                            "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                            "Ocular Melanoma", "Ovarian Epithelial Tumor", 
                                            #"Pancreatic Cancer",
                                            "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                            "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                            "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                            
                                            "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                            "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                            "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                            "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                            "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                            "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                            
                                            "Indel", 
                                            "MSI_Stable","MSI_Intermediate","MSI_Instable",
                                            "HighTumorGrade", 
                                            "HighTumorStage",
                                            "WGD")

LogisticModelPerChrmTCGA_Split<- rbind(LogisticModelPerChrmTCGA_Split, colMeans(LogisticModelPerChrmTCGA_Split))
rownames(LogisticModelPerChrmTCGA_Split) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                            "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                            "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20", "Mean")


plot.TCGA.LMSplit<- data.frame(t(LogisticModelPerChrmTCGA_Split))
plot.TCGA.LMSplit$Factor<- factor(rownames(plot.TCGA.LMSplit), 
                                  level= rownames(plot.TCGA.LMSplit))
plot.TCGA.LMSplit$Type<- c("Intercept", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", #"Tissue Type", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           
                           "Indel", 
                           "MSI_Stable","MSI_Intermediate","MSI_Instable",
                           "Tumor Grade",
                           "Tumor Stage",
                           "Genome Doubling"
)



# format p-values
colnames(LMPPerChrmTCGA_Split) <- c("Intercept", "Adrenocortical Carcinoma", 
                                   "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                   "Cholangiocarcinoma", "Colorectal Cancer", 
                                   "Endometrial Cancer", "Esophagogastric Cancer", 
                                   "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                   "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                   "Miscellaneous Neuroepithelial Tumor", 
                                   "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                   "Ocular Melanoma", "Ovarian Epithelial Tumor", 
                                   #"Pancreatic Cancer",
                                   "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                   "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                   "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                   
                                   "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                   "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                   "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                   "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                   "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                   "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                   
                                   "Indel", 
                                   "MSI_Stable","MSI_Intermediate","MSI_Instable",
                                   "HighTumorGrade", 
                                   "HighTumorStage", 
                                   "WGD")
rownames(LMPPerChrmTCGA_Split) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                   "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                   "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20")
LMPPerChrmTCGA_Split<- data.frame(t(LMPPerChrmTCGA_Split))
LMPPerChrmTCGA_Split$Factor<- factor(rownames(LMPPerChrmTCGA_Split), 
                                    level= rownames(LMPPerChrmTCGA_Split))




#Plot a specific chromosomes: 
ggplot(plot.TCGA.LMSplit, aes(x=Factor, y=Chrm1, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Logistic model coefficient: TCGA pq split Count: Chrm10")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.Split.LMcoefficient.SplitChrm16.TCGA_color_indel.pdf
# 8x4


#Plot heatmap of pqsplit effects: 
plot.TCGA.LMSplit.melt<-melt(plot.TCGA.LMSplit[,c(1:17,19)], na.rm=TRUE)
LMPPerChrmTCGA_Split.melt<- melt(LMPPerChrmTCGA_Split)
plot.TCGA.LMSplit.melt$pvalue<- LMPPerChrmTCGA_Split.melt$value

# Order the tissue types by clustering them by lm coefficients per chromosome
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(plot.TCGA.LMSplit[c(2:31), c(1:17)]), col = col)

plot.TCGA.LMSplit.melt$Factor<- factor(plot.TCGA.LMSplit.melt$Factor, 
                                       levels = c("Intercept", 
                                                  
                                                  "Esophagogastric Cancer",  "Endometrial Cancer", "Colorectal Cancer",  "Prostate Cancer", 
                                                  "Mature B-Cell Neoplasms", "Pleural Mesothelioma", 
                                                  #"Pancreatic Cancer", 
                                                  "Sarcoma", "Melanoma", "Non-Seminomatous Germ Cell Tumor", 
                                                  
                                                  "Seminoma","Adrenocortical Carcinoma", 
                                                  "Renal Non-Clear Cell Carcinoma", "Thyroid Cancer", "Leukemia", 
                                                  "Glioblastoma", "Glioma",  
                                                  "Ocular Melanoma",  
                                                  "Pheochromocytoma","Thymic Epithelial Tumor", "Renal Clear Cell Carcinoma", 
                                                  "Miscellaneous Neuroepithelial Tumor", 
                                                  
                                                  "Bladder Cancer","Ovarian Epithelial Tumor","Non-Small Cell Lung Cancer", 
                                                  "Head and Neck Cancer", "Cervical Cancer", "Cholangiocarcinoma",
                                                  "Breast Cancer", "Hepatobiliary Cancer", 
                                                  
                                                  
                                                  "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                                  "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                                  "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                                  "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                                  "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                                  "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                                  
                                                  "Indel", 
                                                  "MSI_Stable","MSI_Intermediate","MSI_Instable",
                                                  "HighTumorGrade", 
                                                  "HighTumorStage",
                                                  "WGD")) 


ggplot(plot.TCGA.LMSplit.melt, aes(x=Factor, y=variable, fill= value))+
  geom_tile()+
  geom_point(data=subset(plot.TCGA.LMSplit.melt, value>0 & pvalue<5.1E-5), aes(x=Factor, y=variable), shape = 17 )+
  geom_point(data=subset(plot.TCGA.LMSplit.melt, value<0 & pvalue<5.1E-5), aes(x=Factor, y=variable), shape = 25 )+
  scale_y_discrete(limits = rev)+
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  ylab("Chromosome")+
  xlab("pq split factor (TCGA)")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(2.6,-5), 
                       name="LM coeffcient") +
  theme_classic()
# plot.Heatmap.pqSplit.Logistic.TCGA_TumorSort_shape2_Pancreatic.pdf
# 10x8

subset(plot.TCGA.LMSplit.melt, value< -3.6)


   ##### TCGA: Whole Chrm ####

### Count whole chromosome aneuploidy for TCGA 
Chromosomes<- c("Chrm1","Chrm2","Chrm3","Chrm4","Chrm5","Chrm6","Chrm7","Chrm8","Chrm9","Chrm10",
                "Chrm11","Chrm12","Chrm16","Chrm17","Chrm18","Chrm19","Chrm20")

LogisticModelPerChrmTCGA_Whole<- data.frame()
for (i in Chromosomes){ # Per chromosome arm
  Logistic<- glm(TCGA_LM.Split2[,i]=="Whole" ~ relevel(CANCER_TYPE, ref = "Pancreatic Cancer") + #cancer types
                
                APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
                FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
                NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
                
                indel+
                  MSI + 
                G4High + # Is it a high grade tumor? 
                StageHigh+
                Doubling  # Genome doubling != 0 
              
              , data = TCGA_LM.Split2, 
              na.action = na.exclude, 
              family = "binomial"
  )$coefficients
  LogisticModelPerChrmTCGA_Whole<- rbind(LogisticModelPerChrmTCGA_Whole, Logistic)
}
# using "reference" as the tumor type comparison factor

colnames(LogisticModelPerChrmTCGA_Whole) <- c("Intercept", "Adrenocortical Carcinoma", 
                                            "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                            "Cholangiocarcinoma", "Colorectal Cancer", 
                                            "Endometrial Cancer", "Esophagogastric Cancer", 
                                            "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                            "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                            "Miscellaneous Neuroepithelial Tumor", 
                                            "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                            "Ocular Melanoma", "Ovarian Epithelial Tumor", 
                                            #"Pancreatic Cancer",
                                            "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                            "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                            "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                            
                                            "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                            "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                            "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                            "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                            "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                            "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                            
                                            "Indel",
                                            "MSI_Stable", "MSI_Intermediate", "MSI_Instable", 
                                            "HighTumorGrade", 
                                            "HighTumorStage", 
                                            "WGD")

LogisticModelPerChrmTCGA_Whole<- rbind(LogisticModelPerChrmTCGA_Whole, colMeans(LogisticModelPerChrmTCGA_Whole))
rownames(LogisticModelPerChrmTCGA_Whole) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                            "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                            "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20", "Mean")


plot.TCGA.LMWhole<- data.frame(t(LogisticModelPerChrmTCGA_Whole))
plot.TCGA.LMWhole$Factor<- factor(rownames(plot.TCGA.LMWhole), 
                                  level= rownames(plot.TCGA.LMWhole))
plot.TCGA.LMWhole$Type<- c("Intercept", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", #"Tissue Type", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                           
                           "Indel",
                           "MSI_Stable", "MSI_Intermediate", "MSI_Instable", 
                           "Tumor Grade",
                           "Tumor Stage",
                           "Genome Doubling"
)

#Plot a specific chromosomes: 
ggplot(plot.TCGA.LMWhole, aes(x=Factor, y=Chrm1, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Logistic model coefficient: TCGA Whole chrm aneuploid Count: Chrm10")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.Split.LMcoefficient.WCA.Chrm16.TCGA_color.pdf
# 8x4


# Plot the average (absolute) effect of each factor: 
plot.TCGA.LMWholeMean<- plot.TCGA.LMWhole
plot.TCGA.LMWholeMean$AbsMean<- rowMeans((plot.TCGA.LMWholeMean[,1:17]))

ggplot(plot.TCGA.LMWholeMean, aes(x=Factor, y=AbsMean, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Logistic model coefficient:\n TCGA Whole Chrm Aneuploid Count: Absolute Mean")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.WCA.LMcoefficient.AbsMean.TCGA_color.pdf
# 10x10




   ##### TCGA: all chrm                                             (Sup Fig 2D-F) ####
# Split TCGAL: mean = 3.3, median = 3
LMpq<- glm(TCGA_LM.Split2$PercentSplit > (2/17) ~ relevel(CANCER_TYPE, ref = "Pancreatic Cancer") + #cancer types. >3 pq split!
            
            APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
            FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
            NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
            
            indel+
             MSI + 
            G4High + # Is it a high grade tumor? 
            StageHigh+ 
            Doubling  # Genome doubling != 0 
          
          , data = TCGA_LM.Split2, 
          na.action = na.exclude, 
          family = "binomial"
)
LM.TCGA.pq<- data.frame(factor=c("Intercept", "Adrenocortical Carcinoma", 
                                 "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                 "Cholangiocarcinoma", "Colorectal Cancer", 
                                 "Endometrial Cancer", "Esophagogastric Cancer", 
                                 "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                 "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                 "Miscellaneous Neuroepithelial Tumor", 
                                 "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                 "Ocular Melanoma", "Ovarian Epithelial Tumor", 
                                 #"Pancreatic Cancer",
                                 "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                 "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                 "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                 
                                 "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                 "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                 "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                 "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                 "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                 "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                 
                                 "Indel",
                                 "MSI_Stable", "MSI_Intermediate", "MSI_Instable", 
                                 "HighTumorGrade", 
                                 "HighTumorStage", 
                                 "WGD"), 
                        type=c("Intercept", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", #"Tissue Type", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               
                               "Indel",
                               "MSI_Stable", "MSI_Intermediate", "MSI_Instable", 
                               "Tumor Grade",
                               "Tumor Stage",
                               "Genome Doubling"
                        ),
                        coefficient=coef(summary(LMpq))[,1], 
                        p.value = coef(summary(LMpq))[,4])

ggplot(LM.TCGA.pq, aes(x=coefficient, y= -log2(p.value), 
                       label= factor, 
                       color= type))+
  geom_point()+
  #geom_text(hjust=0, vjust=0)+
  geom_vline(xintercept = 0)+
  geom_hline(yintercept = 0)+
  scale_color_manual(values=c("darkorange2", "#E76BF3", "gold2", "black", "black", "black", "#0072B2","grey50", "green2","green4"))+
  geom_hline(yintercept = -log2(0.05/986), color="grey70")+
  ylab("-log2(pvalue)")+
  xlim(-6,4)+
  xlab("Logistic Model Coefficient:\nTCGA percent pq split")+
  theme_classic()
# LM.TCGA.pqSplit_GT2_Pancreatic.pdf

subset(LM.TCGA.pq, coefficient>0 & p.value<0.05/986 )


## Now for whole chrm: 
# MAWC TCGA: mean = 2.1, median = 1
LMpqWCA<- glm(TCGA_LM.Split2$PercentWhole > (2/17) ~ relevel(CANCER_TYPE, ref = "Pancreatic Cancer") + #cancer types
               
            APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
            FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
            NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
            
            indel+
              MSI+ 
            G4High + # Is it a high grade tumor? 
            StageHigh+
              
            Doubling  # Genome doubling != 0 
            
          , data = TCGA_LM.Split2, 
          na.action = na.exclude, 
          family = "binomial"
)
LM.TCGA.WCA<- data.frame(factor=c("Intercept", "Adrenocortical Carcinoma", 
                                 "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                 "Cholangiocarcinoma", "Colorectal Cancer", 
                                 "Endometrial Cancer", "Esophagogastric Cancer", 
                                 "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                 "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                 "Miscellaneous Neuroepithelial Tumor", 
                                 "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                 "Ocular Melanoma", "Ovarian Epithelial Tumor", 
                                 #"Pancreatic Cancer",
                                 "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                 "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                 "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                 
                                 "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                 "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                 "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                 "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                 "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                 "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                 
                                 "Indel",
                                 "MSI_Stable", "MSI_Intermediate", "MSI_Instable", 
                                 "HighTumorGrade", 
                                 "HighTumorStage", 
                                 "WGD"), 
                        type=c("Intercept", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                               "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", #"Tissue Type", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               
                               "Indel",
                               "MSI", "MSI", "MSI",  
                               "Tumor Grade",
                               "Tumor Stage",
                               "Genome Doubling"
                        ),
                        coefficient=coef(summary(LMpqWCA))[,1], 
                        p.value = coef(summary(LMpqWCA))[,4])

ggplot(LM.TCGA.WCA, aes(x=coefficient, y= -log2(p.value), 
                       label= factor, 
                       color= type))+
  geom_point()+
  #geom_text(hjust=0, vjust=0)+
  geom_vline(xintercept = 0)+
  geom_hline(yintercept = 0)+
  scale_color_manual(values=c("darkorange2", "#E76BF3", "gold2", "black", "black", "black", "#0072B2","grey50", "green2","green4"))+
  geom_hline(yintercept = -log2(0.05/986), color="grey70")+
  xlim(-4,4)+
  ylab("-log2(pvalue)")+
  xlab("Logistic Model Coefficient:\nTCGA percent WCA")+
  theme_classic()
# LM.TCGA.WCA_GT2_Pancreatic.pdf

subset(LM.TCGA.WCA, coefficient>0 & p.value<0.05/986 )



ggplot(LM.TCGA.WCA, aes(x=LM.TCGA.pq$coefficient, y=coefficient, color= type))+
  geom_hline(yintercept = 0)+
  geom_vline(xintercept = 0)+  
  geom_point()+
  scale_color_manual(values=c("darkorange2", "#E76BF3", "gold2", "black", "black", "black", "#0072B2","grey50", "green2","green4"))+
  ylab("Logistic model coefficient:\n TCGA Whole Chrm Aneuploid")+
  xlab("Logistic model coefficient:\n TCGA pq-Split Aneuploid")+
  xlim(-6,4)+
  ylim(-6,4)+
  theme_classic()
# plot.LMcoefficient.WCA.pqSplit.AbsMean.TCGA_logistic_Pancreatic.pdf
# 8x4




#### Number and ratio pq split & MAWC per cancer type               (Figure 3A, Sup Fig 3A) ######

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 




# TCGA Per Tumor type analysis: 
TCGA_Aneu_Info<- merge(x=TCGA_AneuploidyNA0, y=TCGA_Sample, by.x="Sample", by.y="SAMPLE_ID")
# only look at OncotreeLineage subtypes with at least 10 samples
TCGATypeList<- data.frame(table(TCGA_Aneu_Info$CANCER_TYPE))
TCGATypeList<- subset(TCGATypeList, Freq >9)

# TCGA chromosome arm data
TCGA.Split.PerType<- data.frame(OncotreeLineage.Subtype= character(), 
                                Number.Split = as.numeric(),
                                Number.Whole =as.numeric(), 
                                Number.NotAneuploid = as.numeric(), 
                                Percent_Split= as.numeric())

for (CancerType in TCGATypeList$Var1){
  SubsetType<- subset(TCGA_Aneu_Info, CANCER_TYPE == CancerType)
  TwoArmChrmPloidy<- c(paste0(SubsetType$'1p', SubsetType$'1q'), 
                       paste0(SubsetType$'2p', SubsetType$'2q'), 
                       paste0(SubsetType$'3p', SubsetType$'3q'), 
                       paste0(SubsetType$'4p', SubsetType$'4q'),
                       paste0(SubsetType$'5p', SubsetType$'5q'),
                       paste0(SubsetType$'6p', SubsetType$'6q'),
                       paste0(SubsetType$'7p', SubsetType$'7q'),
                       paste0(SubsetType$'8p', SubsetType$'8q'),
                       paste0(SubsetType$'9p', SubsetType$'9q'),
                       paste0(SubsetType$'10p', SubsetType$'10q'),
                       paste0(SubsetType$'11p', SubsetType$'11q'),
                       paste0(SubsetType$'12p', SubsetType$'12q'),
                       paste0(SubsetType$'16p', SubsetType$'16q'),
                       paste0(SubsetType$'17p', SubsetType$'17q'),
                       paste0(SubsetType$'18p', SubsetType$'18q'),
                       paste0(SubsetType$'19p', SubsetType$'19q'),
                       paste0(SubsetType$'20p', SubsetType$'20q')  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  TCGA.Split.PerType<- rbind(TCGA.Split.PerType, data.frame(OncotreeLineage.Subtype= CancerType, 
                                                            Number.Split= Sum.Split, 
                                                            Number.Whole = Sum.Whole, 
                                                            Number.NotAneuploid = Sum.Eu, 
                                                            Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole), 
                                                            RelativeSplitWhole = (Sum.Split-Sum.Whole)/(Sum.Split+Sum.Whole),
                                                            split.total = (Sum.Split)/(Sum.Split+Sum.Whole+Sum.Eu), 
                                                            whole.total = (Sum.Whole)/(Sum.Split+Sum.Whole+Sum.Eu) ))
}



# MSK Per Tumor type analysis: 
MSK_Aneu_Info<- merge(x=MSK_Aneuploidy, y=MSK_Info, by.x="SAMPLE_ID", by.y="Sample ID")
# only look at OncotreeLineage subtypes with at least 10 samples
MSKTypeList<- data.frame(table(MSK_Aneu_Info$`Cancer Type`))
MSKTypeList<- subset(MSKTypeList, Freq >9)

# MSK chromosome arm data
MSK.Split.PerType<- data.frame()

for (CancerType in MSKTypeList$Var1){
  SubsetType<- subset(MSK_Aneu_Info, `Cancer Type` == CancerType)
  TwoArmChrmPloidy<- c(paste0(SubsetType$X1p, SubsetType$X1q), 
                       paste0(SubsetType$X2p, SubsetType$X2q), 
                       paste0(SubsetType$X3p, SubsetType$X3q), 
                       paste0(SubsetType$X4p, SubsetType$X4q),
                       paste0(SubsetType$X5p, SubsetType$X5q),
                       paste0(SubsetType$X6p, SubsetType$X6q),
                       paste0(SubsetType$X7p, SubsetType$X7q),
                       paste0(SubsetType$X8p, SubsetType$X8q),
                       paste0(SubsetType$X9p, SubsetType$X9q),
                       paste0(SubsetType$X10p, SubsetType$X10q),
                       paste0(SubsetType$X11p, SubsetType$X11q),
                       paste0(SubsetType$X12p, SubsetType$X12q),
                       paste0(SubsetType$X16p, SubsetType$X16q),
                       paste0(SubsetType$X17p, SubsetType$X17q),
                       paste0(SubsetType$X18p, SubsetType$X18q),
                       paste0(SubsetType$X19p, SubsetType$X19q),
                       paste0(SubsetType$X20p, SubsetType$X20q)  )
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  MSK.Split.PerType<- rbind(MSK.Split.PerType, data.frame(OncotreeLineage.Subtype= CancerType, 
                                                          Number.Split= Sum.Split, 
                                                          Number.Whole = Sum.Whole, 
                                                          Number.NotAneuploid = Sum.Eu, 
                                                          Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole), 
                                                          RelativeSplitWhole = (Sum.Split-Sum.Whole)/(Sum.Split+Sum.Whole), 
                                                          split.total = (Sum.Split)/(Sum.Split+Sum.Whole+Sum.Eu), 
                                                          whole.total = (Sum.Whole)/(Sum.Split+Sum.Whole+Sum.Eu)
  ))
}


#Plot percent arm separation per cancer


TCGA.Split.PerType<- TCGA.Split.PerType[order(TCGA.Split.PerType$Percent_An_Split),]
TCGA.Split.PerType$OncotreeLineage.Subtype<- factor(TCGA.Split.PerType$OncotreeLineage.Subtype, 
                                                    levels= TCGA.Split.PerType$OncotreeLineage.Subtype)

ggplot(TCGA.Split.PerType, aes(x=OncotreeLineage.Subtype, y=RelativeSplitWhole))+
  geom_hline(yintercept=c(0))+
  geom_bar(stat="identity")+
  xlab("TCGA OncotreeLineage Sub-Type")+
  ylab("Relative Difference Split-Whole")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(-1,1)+
  theme_classic()
# plot.ChrmSplit.TCGA.PerType.pdf
# 7x4.5
# Sup Fig 3A

#In TCGA, 15 cancer types have less than 50% pq split
# Renal Non-Clear Cell Carcinoma only has 11% splittting. 
# Adrenocortical Carcinoma and Glioblastoma both have less than 25% arm separation


MSK.Split.PerType<- MSK.Split.PerType[order(MSK.Split.PerType$Percent_An_Split),]
MSK.Split.PerType$OncotreeLineage.Subtype<- factor(MSK.Split.PerType$OncotreeLineage.Subtype, 
                                                   levels= MSK.Split.PerType$OncotreeLineage.Subtype)

ggplot(MSK.Split.PerType, aes(x=OncotreeLineage.Subtype, y=RelativeSplitWhole))+
  geom_hline(yintercept=c(0))+
  geom_bar(stat="identity")+
  xlab("MSK OncotreeLineage Sub-Type")+
  ylab("Relative Difference Split-Whole")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(-1,1)+
  theme_classic()
# plot.ChrmSplit.MSK.PerType.pdf
# 7x4.5


# Plot all three in graphs: 
TCGA.Split.PerType$Dataset<- "TCGA"
MSK.Split.PerType$Dataset<- "MSK"
# "#00BA38", high pq split
# "#619CFF" low, pq split, whole chrm gains

#MAWC= "#00BFC4", ps Split="#F8766D"

pdf("FigS2A.pdf", width = 8, height = 5)
plot(
ggplot(TCGA.Split.PerType, aes(x=OncotreeLineage.Subtype, y=Dataset, fill= Number.Split/Number.Whole))+
  geom_tile()+
  xlab("")+  ylab("")+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(0.1,5),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  theme_classic()
)
dev.off()
# plot.heatmap.PercentSplit.TCGA.pdf
# 8x5
# Sup. Figure 3A

pdf("FigS3A.pdf", width = 8, height = 5)
plot(
ggplot(MSK.Split.PerType, aes(x=OncotreeLineage.Subtype, y=Dataset, fill= Number.Split/Number.Whole))+
  geom_tile()+
  xlab("")+
  ylab("")+
  scale_fill_gradient2(low="#F8766D", mid = "white", high="#00BFC4", 
                       midpoint=0,  limits=c(0.5,2.5),
                       trans = "log10",
                       name="pq Split:MAWC ratio") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.heatmap.PercentSplit.MSK.pdf
# 8x5
# Figure 3A


TCGA.tissue2<- melt(TCGA.Split.PerType[,c(1,7,8)])
TCGA.tissue2$variable<- gsub("split.total","pq Split", TCGA.tissue2$variable)
TCGA.tissue2$variable<- gsub("whole.total","MAWC", TCGA.tissue2$variable)

pdf("FigS3A.pdf", width = 5, height = 4)
plot(
  ggplot(TCGA.tissue2, aes(x=OncotreeLineage.Subtype, y=value*17, fill= variable))+
  geom_bar(position= "dodge", stat="identity",)+
  xlab("")+
  ylab("Average number of\naneuploid chromosomes")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.FractionAneuploid.TCGA.pdf
# 8x5
# Sup. Figure 3A
TCGA.pqMAWC.pertissue<- data.frame (ratioSplitWhole = numeric(), 
                                    pvalue.bonferroni = numeric())
for (i in 1:length(TCGA.Split.PerType$OncotreeLineage.Subtype)){
  x<- chisq.test( data.frame( TCGA.Split.PerType[i, 2:3], colMeans(TCGA.Split.PerType[,2:3]) ))
  TCGA.pqMAWC.pertissue<- rbind (TCGA.pqMAWC.pertissue, data.frame (ratioSplitWhole = TCGA.Split.PerType[i,2]/ TCGA.Split.PerType[i,3], #split to MAWC ratio
                                                                    pvalue.bonferroni = x$p.value* length(TCGA.Split.PerType$OncotreeLineage.Subtype) )) #Bonferroni corrected chi squared pvalue))
}
TCGA.pqMAWC.pertissue$TissueType<- TCGA.Split.PerType$OncotreeLineage.Subtype
TCGA.pqMAWC.pertissue$significant<- TCGA.pqMAWC.pertissue$pvalue.bonferroni<0.05
TCGA.pqMAWC.pertissue

MSK.tissue2<- melt(MSK.Split.PerType[,c(1,7,8)])
MSK.tissue2$variable<- gsub("split.total","pq Split",MSK.tissue2$variable)
MSK.tissue2$variable<- gsub("whole.total","MAWC",MSK.tissue2$variable)

pdf("Fig3A.pdf", width = 5, height = 4)
plot(
  ggplot(MSK.tissue2, aes(x=OncotreeLineage.Subtype, y=value*17, fill= variable))+
  geom_bar(position= "dodge", stat="identity",)+
  xlab("")+
  ylab("Average number of\naneuploid chromosomes")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
)
dev.off()
# plot.FractionAneuploid.MSK.pdf
# 8x5
# Figure 3A
# Chi squared, bonferroni corrected. Is split:MAWC ratio for tissue type different from avergae cancer ratio? 

MSK.pqMAWC.pertissue<- data.frame (ratioSplitWhole = numeric(), 
                                   pvalue.bonferroni = numeric())
for (i in 1:length(MSK.Split.PerType$OncotreeLineage.Subtype)){
  x<- chisq.test( data.frame( MSK.Split.PerType[i, 2:3], colMeans(MSK.Split.PerType[,2:3]) ))
  MSK.pqMAWC.pertissue<- rbind (MSK.pqMAWC.pertissue, data.frame (ratioSplitWhole = MSK.Split.PerType[i,2]/ MSK.Split.PerType[i,3], #split to MAWC ratio
                                                                  pvalue.bonferroni = x$p.value* length(MSK.Split.PerType$OncotreeLineage.Subtype) )) #Bonferroni corrected chi squared pvalue))
}
MSK.pqMAWC.pertissue$TissueType<- MSK.Split.PerType$OncotreeLineage.Subtype
MSK.pqMAWC.pertissue$Significant<- MSK.pqMAWC.pertissue$pvalue.bonferroni<0.05
MSK.pqMAWC.pertissue



#### Karyotypes for all chrm, MAWC and pq split                     (Figure 4F, Sup Fig 4F) #####
# now plot Karyotype for all, whole and split
GainLoss.p.q.MSK<- data.frame()
Chrm<- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
         "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
         "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20")
for (i in Chrm){
  x = c(length(which(MergeChrmMSK[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmMSK[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmMSK[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c("11"))), 
        length(which(MergeChrmMSK[,i] %in% c("-1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c("00"))), 
        
        length(which(MergeChrmMSK[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.MSK<- rbind(GainLoss.p.q.MSK, x)
} ## this calculates number of p gains p losses in whole and split chromsomes
for (i in c(27,28,29,40,41)){
  x = c(0, 
        length(which(MSK_Aneuploid[,i] %in% c( "1"))), 
        0, 
        length(which(MSK_Aneuploid[,i] %in% c("-1"))), 
        length(which(MSK_Aneuploid[,i] %in% c("1"))), 
        length(which(MSK_Aneuploid[,i] %in% c("-1"))), 
        length(which(MSK_Aneuploid[,i] %in% c("0"))), 
        
        length(which(MSK_Aneuploid[,i] %in% c("1","-1"))) ) 
  GainLoss.p.q.MSK<- rbind(GainLoss.p.q.MSK, x)
} ## this calculates number of p gains p losses in whole and split chromsomes


rownames(GainLoss.p.q.MSK)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20, 13,14,15,21,22)
colnames(GainLoss.p.q.MSK)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.MSK$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20, 13,14,15,21,22))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.MSK$Split.MeanP<- (GainLoss.p.q.MSK$Gain.p - GainLoss.p.q.MSK$Loss.p)/(GainLoss.p.q.MSK$Gain.p + GainLoss.p.q.MSK$Loss.p)
GainLoss.p.q.MSK$Split.MeanQ<- (GainLoss.p.q.MSK$Gain.q - GainLoss.p.q.MSK$Loss.q)/(GainLoss.p.q.MSK$Gain.q + GainLoss.p.q.MSK$Loss.q)
GainLoss.p.q.MSK$Whole.Mean<- (GainLoss.p.q.MSK$Gain - GainLoss.p.q.MSK$Loss)/(GainLoss.p.q.MSK$Gain + GainLoss.p.q.MSK$Loss)
GainLoss.p.q.MSK$All.MeanP<- ((GainLoss.p.q.MSK$Gain.p + GainLoss.p.q.MSK$Gain) - (GainLoss.p.q.MSK$Loss.p + GainLoss.p.q.MSK$Loss))/(GainLoss.p.q.MSK$All.Aneuploid + GainLoss.p.q.MSK$Not.Aneuploid)
GainLoss.p.q.MSK$All.MeanQ<- ((GainLoss.p.q.MSK$Gain.q + GainLoss.p.q.MSK$Gain) - (GainLoss.p.q.MSK$Loss.q + GainLoss.p.q.MSK$Loss))/(GainLoss.p.q.MSK$All.Aneuploid + GainLoss.p.q.MSK$Not.Aneuploid)

intermediate3<- GainLoss.p.q.MSK[c(9,10,11,12,13,14)]
intermediate3$Chrm<- factor(intermediate3$Chrm, levels= intermediate3$Chrm)

intermediate3_melt<- melt(intermediate3)
intermediate3_melt$Chrm<- factor(intermediate3_melt$Chrm, levels= c(22,21,20,19,18,17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1) )


intermediate3_meltp<- subset(intermediate3_melt, variable %in% c("Split.MeanP", "Whole.Mean", "All.MeanP") ) 
intermediate3_meltp$Chrm<- paste0(intermediate3_meltp$Chrm, "p")
intermediate3_meltp$variable<- str_replace(intermediate3_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate3_meltp$variable<- str_replace(intermediate3_meltp$variable, "All.MeanP", "All.Mean")
intermediate3_meltq<-subset(intermediate3_melt, variable %in% c("Split.MeanQ", "Whole.Mean", "All.MeanQ") ) 
intermediate3_meltq$Chrm<- paste0(intermediate3_meltq$Chrm, "q")
intermediate3_meltq$variable<- str_replace(intermediate3_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate3_meltq$variable<- str_replace(intermediate3_meltq$variable, "All.MeanQ", "All.Mean")
intermediate3_melt2<-rbind(intermediate3_meltp, intermediate3_meltq)
rownames(intermediate3_melt2) <- NULL
intermediate3_melt2<- intermediate3_melt2[-c(18:22, 40:44, 62:66, 84:88),]
intermediate3_melt2$Chrm<- factor(intermediate3_melt2$Chrm, 
                                  levels= c("22q","21q","20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                            "16q","16p","15q","14q","13q","12q","12p","11q","11p","10q","10p",
                                            "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                            "4q","4p","3q","3p","2q","2p","1q","1p") )

intermediate3_melt2$variable<- factor(intermediate3_melt2$variable, 
                                  levels= c("All.Mean", "Whole.Mean", "Split.Mean") )

pdf("Fig4G.pdf", width = 8, height = 4)
plot(
ggplot(intermediate3_melt2, aes(x=Chrm, y=variable, 
                                fill= value))+
  geom_tile()+
  ggtitle("MSK arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
)
dev.off()
# 5x5 plot.MSK.CNV.Split.Whole.pdf
# Figure 4G
write.csv(GainLoss.p.q.MSK, "SplitChrm_Frequency_MSK.csv")



# Now karyotype per all, MAWC, pq Split: TCGA
TCGA_AneuploidyNA0[, 14:52] <- sapply(TCGA_AneuploidyNA0[, 14:52], as.numeric)

#  TCGA
GainLoss.p.q.TGCA<- data.frame()

for (i in Chrm){
  x = c(length(which(MergeChrmTCGA[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA<- rbind(GainLoss.p.q.TGCA, x)
}
for (i in c(38,39,40,51,52)){
  x = c(0, 
        length(which(TCGA_AneuploidyNA0[,i] ==1 )), 
        0, 
        length(which(TCGA_AneuploidyNA0[,i] == -1)), 
        length(which(TCGA_AneuploidyNA0[,i] == 1 )), 
        length(which(TCGA_AneuploidyNA0[,i] == -1)), 
        length(which(TCGA_AneuploidyNA0[,i] == 0 )), 
        
        length(which(TCGA_AneuploidyNA0[,i] == abs(1) )) ) 
  GainLoss.p.q.TGCA<- rbind(GainLoss.p.q.TGCA, x)
} ## this calculates number of p gains p losses in whole and split chromsomes

rownames(GainLoss.p.q.TGCA)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20, 13,14,15,21,22)
colnames(GainLoss.p.q.TGCA)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20, 13,14,15,21,22))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA$Split.MeanP<-(GainLoss.p.q.TGCA$Gain.p - GainLoss.p.q.TGCA$Loss.p)/(GainLoss.p.q.TGCA$Gain.p + GainLoss.p.q.TGCA$Loss.p)
GainLoss.p.q.TGCA$Split.MeanQ<-(GainLoss.p.q.TGCA$Gain.q - GainLoss.p.q.TGCA$Loss.q)/(GainLoss.p.q.TGCA$Gain.q + GainLoss.p.q.TGCA$Loss.q)
GainLoss.p.q.TGCA$Whole.Mean<-(GainLoss.p.q.TGCA$Gain - GainLoss.p.q.TGCA$Loss)/(GainLoss.p.q.TGCA$Gain + GainLoss.p.q.TGCA$Loss)
GainLoss.p.q.TGCA$All.MeanP<- ((GainLoss.p.q.TGCA$Gain.p + GainLoss.p.q.TGCA$Gain) - (GainLoss.p.q.TGCA$Loss.p + GainLoss.p.q.TGCA$Loss))/(GainLoss.p.q.TGCA$All.Aneuploid + GainLoss.p.q.TGCA$Not.Aneuploid)
GainLoss.p.q.TGCA$All.MeanQ<- ((GainLoss.p.q.TGCA$Gain.q + GainLoss.p.q.TGCA$Gain) - (GainLoss.p.q.TGCA$Loss.q + GainLoss.p.q.TGCA$Loss))/(GainLoss.p.q.TGCA$All.Aneuploid + GainLoss.p.q.TGCA$Not.Aneuploid)

intermediate2<- GainLoss.p.q.TGCA[c(9,10,11,12,13,14)]
intermediate2$Chrm<- factor(intermediate2$Chrm, levels= intermediate2$Chrm)

intermediate2_melt<- melt(intermediate2)
intermediate2_melt$Chrm<- factor(intermediate2_melt$Chrm, levels= c(22,21,20,19,18,17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1) )



intermediate2_meltp<- subset(intermediate2_melt, variable %in% c("Split.MeanP", "Whole.Mean", "All.MeanP") ) 
intermediate2_meltp$Chrm<- paste0(intermediate2_meltp$Chrm, "p")
intermediate2_meltp$variable<- str_replace(intermediate2_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2_meltp$variable<- str_replace(intermediate2_meltp$variable, "All.MeanP", "All.Mean")
intermediate2_meltq<-subset(intermediate2_melt, variable %in% c("Split.MeanQ", "Whole.Mean", "All.MeanQ") ) 
intermediate2_meltq$Chrm<- paste0(intermediate2_meltq$Chrm, "q")
intermediate2_meltq$variable<- str_replace(intermediate2_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate2_meltq$variable<- str_replace(intermediate2_meltq$variable, "All.MeanQ", "All.Mean")
intermediate2_melt2<-rbind(intermediate2_meltp, intermediate2_meltq)
rownames(intermediate2_melt2) <- NULL
intermediate2_melt2<- intermediate2_melt2[-c(18:22,40:44,62:66,84:88),]

intermediate2_melt2$Chrm<- factor(intermediate2_melt2$Chrm, 
                                  levels= c("22q", "21q", "20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                            "16q","16p", "15q", "14q", "13q", "12q","12p","11q","11p","10q","10p",
                                            "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                            "4q","4p","3q","3p","2q","2p","1q","1p") )
intermediate2_melt2$variable<- factor(intermediate2_melt2$variable, 
                                  levels= c("All.Mean", "Whole.Mean", "Split.Mean") )

pdf("FigS4F.pdf", width = 5, height = 4)
plot(
ggplot(intermediate2_melt2, aes(x= Chrm, y=variable, 
                                fill= value))+
  geom_tile()+
  ggtitle("TCGA arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
)
dev.off()
#5x5 plot.TCGA.Split.Whole.pdf
# Sup. Figure 4F


write.csv(GainLoss.p.q.TGCA, "SplitChrm_Frequency_TCGA.csv")





#### Hazard ratio (Cox model): MSK                                  (Figure 1H) ####

MSK_Pateint_Aneu.Split<- merge(MSK_Aneu.Split, MSK_Info[, c(3,9,44,45)], 
                               by.x= "SAMPLE_ID", by.y= "Sample ID")

MSK_Pateint_Aneu.Split <- MSK_Pateint_Aneu.Split %>%
  separate(col = "Overall Survival Status", 
           into = c("OS_CENSOR", "Overall_Survival_Status"), sep = ":") 

# Add TP53 mutation data, cancer type, genome doubling, percent pqSplit and percent WholeChrm into a file for MSK

MSK_Pateint_Aneu.Split$SplitCategory<- NA
for (i in 1:length(MSK_Pateint_Aneu.Split$SplitCategory)){
  if(MSK_Pateint_Aneu.Split$Aneu.SplitChrm[i] == 0){
    MSK_Pateint_Aneu.Split$SplitCategory[i]<- "No pq split"
  } else if (MSK_Pateint_Aneu.Split$Aneu.SplitChrm[i] < 3){
    MSK_Pateint_Aneu.Split$SplitCategory[i]<- "low pq split (1-2)"
  }  else if (MSK_Pateint_Aneu.Split$Aneu.SplitChrm[i] < 7){
    MSK_Pateint_Aneu.Split$SplitCategory[i]<- "mid pq split (3-6)"
  }else{
    MSK_Pateint_Aneu.Split$SplitCategory[i]<- "high pq split (7+)"
  }
}
MSK_Pateint_Aneu.Split$SplitCategory<- factor(MSK_Pateint_Aneu.Split$SplitCategory, 
                                              levels= c("No pq split", "low pq split (1-2)", "mid pq split (3-6)", "high pq split (7+)"))


MSK_Pateint_Aneu.Split$WholeCategory<- NA
for (i in 1:length(MSK_Pateint_Aneu.Split$WholeCategory)){
  if(MSK_Pateint_Aneu.Split$Aneu.WholeChrm[i] == 0){
    MSK_Pateint_Aneu.Split$WholeCategory[i]<- "No MAWC"
  } else if (MSK_Pateint_Aneu.Split$Aneu.WholeChrm[i] < 3){
    MSK_Pateint_Aneu.Split$WholeCategory[i]<- "low MAWC (1-2)"
  } else if (MSK_Pateint_Aneu.Split$Aneu.WholeChrm[i] < 7){
    MSK_Pateint_Aneu.Split$WholeCategory[i]<- "med MAWC (3-6)"
  } else{
    MSK_Pateint_Aneu.Split$WholeCategory[i]<- "high MAWC (7+)"
  }
}
MSK_Pateint_Aneu.Split$WholeCategory<- factor(MSK_Pateint_Aneu.Split$WholeCategory, 
                                              levels= c("No MAWC", "low MAWC (1-2)", "med MAWC (3-6)", "high MAWC (7+)"))

MSK_Pateint_Aneu.Split$AcroCount<- rowSums(abs(MSK_Pateint_Aneu.Split[,c(27,28,29,40,41)]))
MSK_Pateint_Aneu.Split$AcroCategory<- NA
for (i in 1:length(MSK_Pateint_Aneu.Split$AcroCategory)){
  if(MSK_Pateint_Aneu.Split$AcroCount[i] == 0){
    MSK_Pateint_Aneu.Split$AcroCategory[i]<- "No Acro"
  } else if (MSK_Pateint_Aneu.Split$AcroCount[i] < 3){
    MSK_Pateint_Aneu.Split$AcroCategory[i]<- "Low Acro (1-2)"
  }else{
    MSK_Pateint_Aneu.Split$AcroCategory[i]<- "Medium Acro (3-5)"
  }
}
MSK_Pateint_Aneu.Split$AcroCategory<- factor(MSK_Pateint_Aneu.Split$AcroCategory, 
                                             levels= c("No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"))


# MSK_Pateint_Aneu.Split #split chromosome data, cancer type. See above code.
MSK_Hazard<- merge(MSK_Pateint_Aneu.Split, MSK_Info[, c("Patient ID","Age at Sequencing","MSI Type","Sample Type", "Tumor Purity")], 
                   by.x= "PATIENT_ID", by.y= "Patient ID")

MSK_Hazard<- merge(MSK_Hazard, MSK.indel, by.x= "SAMPLE_ID", by.y= "Var1")

# MSK Per Tumor type analysis: 

MSK_Hazard$TP53<- MSK_Hazard$SAMPLE_ID %in% MSK_TP53Mut
MSK_Hazard$OS_CENSOR<- as.numeric(MSK_Hazard$OS_CENSOR)
MSK_Hazard$Metastatic <- MSK_Hazard$`Sample Type` == "Metastasis"
MSK_Hazard$Age2<- MSK_Hazard$`Age at Sequencing` #factors are set from 0 to 1 or TRUE FALSE
MSK_Hazard$numsplit<- MSK_Hazard$PercentSplit*17 
MSK_Hazard$numwhole<- MSK_Hazard$PercentWhole*17 
MSK_Hazard$freqAneuScore<- MSK_Hazard$SumAneu/39
MSK_Hazard$AneuploidyScore<- MSK_Hazard$SumAneu
MSK_Hazard$indelHigh<- MSK_Hazard$Freq >0
MSK_Hazard$MSI<- MSK_Hazard$`MSI Type`
MSK_Hazard$MSI<- factor(MSK_Hazard$MSI, levels = c("Do not report", "Stable", "Indeterminate", "Instable"))


Cox_MSK <- coxph(
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + AneuploidyScore + 
    Metastatic  + TP53 + `Age at Sequencing`  + indelHigh + MSI + `Cancer Type`,
  data = MSK_Hazard)

summary(Cox_MSK)


coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_MSK <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_MSK$Factor<- rownames(coxmodel_df_MSK)
coxmodel_df_MSK$Type<- c("Number pq Split","Number pq Split","Number pq Split", "Number WMCA",  "Number WMCA",  "Number WMCA", 
                         "Number Acro", "Number Acro", "Aneuploidy Score", 
                         "Metastasis", "TP53 mutant", "Age", "High indel", "MSI", "MSI", "MSI", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type" )

ggplot(coxmodel_df_MSK, aes(x=exp(coef), y= -log2(`Pr(>|z|)`), color = Type))+ # times 32 to account for number of tests
  geom_hline(yintercept = 0 )+ 
  geom_vline(xintercept = 1 )+ 
  geom_point()+
  scale_x_log10()+
  xlab("Hazard ratio\ngreater hazard -->")+ 
  ylab("-log2(pvalue)")+ # bonferroni corrected
  geom_text(data= subset(coxmodel_df_MSK, `Pr(>|z|)`< 0.05), aes(label=as.character(Factor)), hjust=0,vjust=0)+
  theme_classic()
# plot.hazard.pvalue.MSK_Category.pdf

pdf("Fig1G_hazardMSK.pdf", width = 5, height = 4)
plot(
ggforest(Cox_MSK, data = MSK_Hazard) #hazard ratio plot
)
dev.off()
# plot.hazardratio.MSK_Category.pdf
# 10x10
# Figure 1H


write.csv(coxmodel_df_MSK, "Hazard.CoxModel.MSK_Total.csv")




AneuScore_Hazard <- coxph(
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ AneuploidyScore + 
    Metastatic  + TP53 + `Age at Sequencing` + indelHigh + MSI + `Cancer Type`,
  data = MSK_Hazard)
ggforest(AneuScore_Hazard, data = MSK_Hazard)

coefs <- as.data.frame(summary(AneuScore_Hazard)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(AneuScore_Hazard)$conf.int) # confidence intervals. lower 95, upper 95
AneuScore_Hazard2 <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
AneuScore_Hazard2$Factor<- rownames(AneuScore_Hazard2)
AneuScore_Hazard2$Type<- c("Aneuploidy Score", 
                           "Metastasis","TP53 mutant", "Age", "indel High", "MSI", "MSI", "MSI", 
                           "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                           "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                           "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                           "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                           "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type" )
AneuScore_Hazard2
write.csv(AneuScore_Hazard2, "Hazard.CoxModel.MSK_AneuScoreOnly.csv")


   ##### Likelihood Ratio Test, c-index #####
### Now to calculate if pq splitting improves survival calculations above aneuploidy score alone: 
# get survival models 
# and calculate c-indexes: 

# covariates only
Covariates_Hazard <- coxph( # pq split
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~  `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
  data = MSK_Hazard)
concordance(Covariates_Hazard)$concordance# c-index:0.5445928

# aneuscore only
AneuScore_Hazard2<-  coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~  AneuploidyScore + 
                             `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
                           data = MSK_Hazard)# AS
concordance(AneuScore_Hazard2)$concordance# c-index: 0.5463881

# pq split only
pqSplitonly_Hazard <- coxph( # pq split
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory +
    `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
  data = MSK_Hazard)
concordance(pqSplitonly_Hazard)$concordance# c-index:0.55457

# whole only
wholeonly_Hazard <- coxph( # MAWC AAWC
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ WholeCategory + AcroCategory +
    `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
  data = MSK_Hazard)
concordance(wholeonly_Hazard)$concordance# c-index:0.5458726

# pq split and whole
pqSplitWhole_Hazard <- coxph( # pq split + MAWC + AAWC
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory +
    `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
  data = MSK_Hazard)
concordance(pqSplitWhole_Hazard)$concordance# c-index:0.5559309

# all
Cox_MSK2 <-  coxph( Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + AneuploidyScore + 
                      `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
                    data = MSK_Hazard)# pq split + MAWC + AAWC + AS
concordance(Cox_MSK2)$concordance # c-index: 0.5559895


# all except pq split
nopqSplit_Hazard <-  coxph( Surv(`Overall Survival (Months)`, OS_CENSOR) ~ WholeCategory + AcroCategory + AneuploidyScore + 
                              `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
                            data = MSK_Hazard)# pq split + MAWC + AAWC + AS
concordance(nopqSplit_Hazard)$concordance # c-index: 0.5516914


# all except MAWC AAWC
noMAWCAAWC_Hazard <-  coxph( Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory  + AneuploidyScore + 
                               `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53),
                             data = MSK_Hazard)# pq split + MAWC + AAWC + AS
concordance(noMAWCAAWC_Hazard)$concordance # c-index: 0.554786



## then calculate LRT:
# Likelihood Ratio Test between different cox models. which one is better at predicting survival? by how much? 

# covariates vs pq split
x<- anova(pqSplitonly_Hazard, Covariates_Hazard,  test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
#Model 1: ~ SplitCategory + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52528                         
#2 -52596 136.22  3  < 2.2e-16 ***
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# p= 2.468596e-29
# X-squared improved by 136.22 points when we added pq split


# covariates vs MAWC AAWC
anova(wholeonly_Hazard, Covariates_Hazard,  test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
#Model 1: ~ WholeCategory + AcroCategory + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52581                         
#2 -52596 29.541  5  1.816e-05 ***
# X-squared improved by 29.541 points when we added MAWC AAWC!


# covariates vs aneuscore
anova(AneuScore_Hazard2, Covariates_Hazard,  test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
# Model 1: ~ AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52581                         
#2 -52596 30.416  1  3.487e-08 ***
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# X-squared improved by 30.416 points when we added aneuploidy score


## covariates vs pq split, & MAWC, AAWC
x<- anova(pqSplitWhole_Hazard, Covariates_Hazard,  test = "LRT")
x
#Analysis of Deviance Table
#Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
# Model 1: ~ SplitCategory + WholeCategory + AcroCategory + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52522                         
#2 -52596 148.02  8  < 2.2e-16 ***
# p= 5.076952e-28
# X-squared improved 148.02 when adding aneuploidy information! 


##  covariates vs all pqsplit/MAWC/AAWC/aneuscore: 
x<- anova( Cox_MSK2, Covariates_Hazard, test = "LRT")
x$`Pr(>|Chi|)`
#Analysis of Deviance Table
# Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
# Model 1: ~ SplitCategory + WholeCategory + AcroCategory + AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52521                         
#2 -52596 149.45  9  < 2.2e-16 ***
# p= 1.146418e-27
# X-squared improved 149.45 when adding aneuploidy information! 



##  all vs no pqsplit: 
anova(Cox_MSK2, nopqSplit_Hazard,  test = "LRT")
# Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
# Model 1: ~ SplitCategory + WholeCategory + AcroCategory + AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ WholeCategory + AcroCategory + AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52521                         
#2 -52555 67.724  3  1.311e-14 ***
# X-squared improved 67.724 when adding aneuploidy info without pq split! 


##  all vs no MAWC AAWC: 
anova(Cox_MSK2, noMAWCAAWC_Hazard,  test = "LRT")
#  Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
# Model 1: ~ SplitCategory + WholeCategory + AcroCategory + AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
# Model 2: ~ SplitCategory + AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
# loglik  Chisq Df Pr(>|Chi|)  
# 1 -52521                       
# 2 -52528 12.083  5    0.03367 *



##  all vs no MAWC AAWC pq split: 
x<- anova(Cox_MSK2, AneuScore_Hazard2,  test = "LRT")
x
#  Cox model: response is  Surv(`Overall Survival (Months)`, OS_CENSOR)
#Model 1: ~ SplitCategory + WholeCategory + AcroCategory + AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#Model 2: ~ AneuploidyScore + `Age at Sequencing` + indelHigh + MSI + strata(`Cancer Type`, Metastatic, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -52521                         
#2 -52581 119.03  8  < 2.2e-16 ***
# p= 5.246369e-22



cox.zph(Cox_MSK2)
#                       chisq df       p
#SplitCategory        8.00818  3 0.04584
#WholeCategory        2.77188  3 0.42815
#AcroCategory         3.27000  2 0.19495
#AneuploidyScore      0.08404  1 0.77189
#`Age at Sequencing`  0.44631  1 0.50409
#indelHigh            0.00341  1 0.95340
#MSI                 17.07275  3 0.00068
#GLOBAL              32.74011 14 0.00314


cox.zph(Covariates_Hazard)
#                       chisq df       p
#`Age at Sequencing`  0.50025  1 0.47939
#indelHigh            0.00184  1 0.96576
#MSI                 17.51406  3 0.00055
#GLOBAL              18.05684  5 0.00288



   ##### MSK: Hazard ratio per tissue type:                         (Figure 3D, 3F)#####

#MSK_Hazard

# Hazard of >2 pq split Per tissuetype: 
MSK_Hazard$highpqsplit<- MSK_Hazard$Aneu.SplitChrm>2

TissueTypes<- c( "Breast Cancer" ,                        "Endometrial Cancer"  ,                  "Mesothelioma"      ,                   
                 "Bladder Cancer" ,                       "Hepatobiliary Cancer" ,                 "Esophagogastric Cancer"   ,            
                 "Ovarian Cancer" ,                       "Non-Small Cell Lung Cancer" ,           "Uterine Sarcoma"       ,               
                 "Germ Cell Tumor"  ,                     "Small Cell Lung Cancer" ,               "Colorectal Cancer"    ,                
                 "Gastrointestinal Stromal Tumor" ,       "Pancreatic Cancer" ,                    "Soft Tissue Sarcoma"   ,               
                 "Thyroid Cancer"  ,                      "Prostate Cancer",                       "Salivary Gland Cancer" ,               
                 "Cervical Cancer" ,                      "Anal Cancer"  ,                         "Skin Cancer, Non-Melanoma" ,           
                 "Renal Cell Carcinoma" ,                 "Head and Neck Cancer"  ,                "Melanoma"     ,                        
                 "Appendiceal Cancer" ,                   "Small Bowel Cancer",                    "Gastrointestinal Neuroendocrine Tumor" )
# not enough samples : 
Hazard.Pertissue.highpq.MSK<- data.frame(Hazard.Split= numeric(), 
                                         p.Split= numeric(), 
                                         CANCER_TYPE= character())
for (i in TissueTypes){
  Cox_MSK <- coxph( Surv(`Overall Survival (Months)`, OS_CENSOR) ~  highpqsplit + 
                      TP53  + `Age at Sequencing` + Metastatic + indelHigh + MSI,
                    data = subset(MSK_Hazard, `Cancer Type` %in% i ) )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  pSplit<- coefs$`Pr(>|z|)`[1]
  
  Hazard.Pertissue.highpq.MSK<- rbind(Hazard.Pertissue.highpq.MSK, data.frame(
    Hazard.Split = ExpCoefSplit, 
    p.Split = pSplit, 
    CANCER_TYPE = i)) 
}
i 

Hazard.Pertissue.highpq.MSK$p.Split.adj<- p.adjust(Hazard.Pertissue.highpq.MSK$p.Split, method = "BH")

pdf("Fig3D.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.Pertissue.highpq.MSK, aes(x=Hazard.Split, y=-log2(p.Split.adj))) +
  geom_point()+
  geom_point(data= subset(Hazard.Pertissue.highpq.MSK, p.Split.adj< (0.05) ), color = "red")+
  scale_x_log10(limits = c(0.5, 2.5))+
  ylim(0,40)+
  xlab("-log2(p-value)")+
  ylab("Hazard ratio of pq split")+
  geom_text(data = subset(Hazard.Pertissue.highpq.MSK, p.Split.adj< (0.05) ), aes(label=as.character(CANCER_TYPE)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.TissueType.pqsplit_MSK.pdf
# Figure 3D
# BH Adjusted


### MAWC per tissue type
# Hazard of >2 MAWC Per tissuetype: 
MSK_Hazard$highMAWC<- MSK_Hazard$Aneu.WholeChrm>2

TissueTypes<- c( "Breast Cancer" ,                        "Endometrial Cancer"  ,                  "Mesothelioma"      ,                   
                 "Bladder Cancer" ,                       "Hepatobiliary Cancer" ,                 "Esophagogastric Cancer"   ,            
                 "Ovarian Cancer" ,                       "Non-Small Cell Lung Cancer" ,           "Uterine Sarcoma"       ,               
                 "Germ Cell Tumor"  ,                     "Small Cell Lung Cancer" ,               "Colorectal Cancer"    ,                
                 "Gastrointestinal Stromal Tumor" ,       "Pancreatic Cancer" ,                    "Soft Tissue Sarcoma"   ,               
                 "Thyroid Cancer"  ,                      "Prostate Cancer",                       "Salivary Gland Cancer" ,               
                 "Cervical Cancer" ,                      "Anal Cancer"  ,                         "Skin Cancer, Non-Melanoma" ,           
                 "Renal Cell Carcinoma" ,                 "Head and Neck Cancer"  ,                "Melanoma"     ,                        
                 "Appendiceal Cancer" ,                   "Small Bowel Cancer",                    "Gastrointestinal Neuroendocrine Tumor" )
# not enough samples : 
Hazard.Pertissue.highMAWC.MSK<- data.frame(Hazard.MAWC= numeric(), 
                                           p.MAWC= numeric(), 
                                           CANCER_TYPE= character())
for (i in TissueTypes){
  Cox_MSK <- coxph( Surv(`Overall Survival (Months)`, OS_CENSOR) ~  highMAWC + 
                      TP53  + Age2 + Metastatic + indelHigh + MSI,
                    data = subset(MSK_Hazard, `Cancer Type` %in% i ) )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefMAWC<- coefs$`exp(coef)`[1]
  pMAWC<- coefs$`Pr(>|z|)`[1]
  
  Hazard.Pertissue.highMAWC.MSK<- rbind(Hazard.Pertissue.highMAWC.MSK, data.frame(
    Hazard.MAWC = ExpCoefMAWC, 
    p.MAWC = pMAWC, 
    CANCER_TYPE = i)) 
}
i 

Hazard.Pertissue.highMAWC.MSK$p.MAWC.adj<- p.adjust(Hazard.Pertissue.highMAWC.MSK$p.MAWC, method = "BH")

pdf("Fig3F.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.Pertissue.highMAWC.MSK, aes(x=(Hazard.MAWC), y=-log2(p.MAWC.adj))) +
  geom_point()+
  geom_point(data= subset(Hazard.Pertissue.highMAWC.MSK, p.MAWC.adj< (0.05) ), color = "red")+
  ylim(0,40)+
  scale_x_log10(limits = c(0.5,2.5))+
  xlab("-log2(p-value)")+
  ylab("Hazard ratio of MAWC")+
  geom_text(data= subset(Hazard.Pertissue.highMAWC.MSK, p.MAWC.adj< (0.05) ), aes(label=as.character(CANCER_TYPE)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.TissueType.MAWC_MSK.pdf
# Figure 3F
# BH adjusted

hazard.HighSplit.HighMAWC.pertissue<- merge(Hazard.Pertissue.highpq.MSK, Hazard.Pertissue.highMAWC.MSK, by.x="CANCER_TYPE", by.y="CANCER_TYPE")

write.csv(hazard.HighSplit.HighMAWC.pertissue, "SD3_MSK.hazard.HighSplit.HighMAWC.pertissue.csv")
# hazard.HighSplit.HighMAWC.pertissue<- read.csv("SD3_MSK.hazard.HighSplit.HighMAWC.pertissue.csv")

ggplot(hazard.HighSplit.HighMAWC.pertissue, aes(y=Hazard.MAWC, x=Hazard.Split)) +
  geom_point()+
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "grey50")+
  geom_point(data= subset(hazard.HighSplit.HighMAWC.pertissue, p.MAWC< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(hazard.HighSplit.HighMAWC.pertissue, p.Split< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(hazard.HighSplit.HighMAWC.pertissue, p.Split< (0.05) & p.MAWC< (0.05)  ), color = "gold2")+
  scale_x_log10(limits = c(0.5,2.5))+
  scale_y_log10(limits = c(0.5,2.5))+
  ylab("Hazard ratio of MAWC")+
  xlab("Hazard ratio of pq split")+
  geom_text(aes(label=as.character(CANCER_TYPE)), hjust=0,vjust=0)
# plot.Hazard.TissueType.SplitMAWC_MSK.pdf



   ##### MSK: Calculate MAWC vs pq split per chromosome  ####
# For each chromosome, label if the chromosome is whole, pq split or neutral. 
# very every chromosome in every sample in MSK: 
# add the label for chromsome type to the end of the MSK dataset.

chrms <- c(1:12, 16:20)   # the chromosomes 13-15 and 21-22 are acrocentric
chrm_cols <- paste0("Chrm", chrms)

# lookup table: code -> label
code_map <- c("00"   = "Neutral",
              "11"   = "Whole Chrm Aneuploid",
              "-1-1" = "Whole Chrm Aneuploid",
              "10"   = "pq split",
              "-10"  = "pq split",
              "01"   = "pq split",
              "0-1"  = "pq split",
              "1-1"  = "pq split",
              "-11"  = "pq split")

recode_chrm <- function(x) unname(code_map[as.character(x)])

split_cols <- lapply(MSK_Pateint_Aneu.Split[, chrm_cols], recode_chrm)
names(split_cols) <- paste0("chrm", chrms, "Split")

MSK_Pateint_Aneu.Split[names(split_cols)] <- split_cols


   ##### MSK: Hazard ratio per chromosome:                          (Figure 4D, 5C) ####
# MSK_Pateint_Aneu.Split #split chromosome data, cancer type. See above code.
MSK_Hazard<- merge(MSK_Pateint_Aneu.Split, MSK_Info[, c("Patient ID","Age at Sequencing","Sample Type", "Sex", "Subtype", "MSI Type")], 
                   by.x= "PATIENT_ID", by.y= "Patient ID")
MSK_Hazard<- merge(MSK_Hazard, MSK.indel, by.x= "SAMPLE_ID", by.y= "Var1")

# MSK Per Tumor type analysis: 

# Prep hazard ratio info: 
MSK_TP53Mut<- unique(subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$"Tumor_Sample_Barcode")
MSK_Hazard$TP53<- MSK_Hazard$SAMPLE_ID %in% MSK_TP53Mut
MSK_Hazard$OS_CENSOR<- as.numeric(MSK_Hazard$OS_CENSOR)
MSK_Hazard$Metastatic <- MSK_Hazard$`Sample Type` == "Metastasis"
MSK_Hazard$Age2 <- MSK_Hazard$`Age at Sequencing`
MSK_Hazard$indelHigh<- MSK_Hazard$Freq >0
MSK_Hazard$MSI<- MSK_Hazard$`MSI Type`


# Hazard ratio per chromosome: 
listofChromosomes<- c("chrm1Split" ,"chrm2Split", "chrm3Split", "chrm4Split","chrm5Split" ,"chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split" , "chrm11Split" ,"chrm12Split","chrm16Split" ,"chrm17Split", "chrm18Split" , "chrm19Split" ,"chrm20Split" )

Hazard.PerChrm<- data.frame(Hazard.Split= numeric(), 
                            Hazard.Whole= numeric(), 
                            p.Split= numeric(), 
                            p.Whole= numeric())

for (i in listofChromosomes){
  Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ MSK_Hazard[,i] + 
                     Metastatic + TP53 + Age2 + indelHigh + MSI + `Cancer Type`,
                   data = MSK_Hazard)
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm<- rbind(Hazard.PerChrm, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)


# Benjamini-Hochberg correction: 
Hazard.PerChrm$p.Split.adj<- p.adjust(Hazard.PerChrm$p.Split, method = "BH")
Hazard.PerChrm$p.MAWC.adj<- p.adjust(Hazard.PerChrm$p.Whole, method = "BH")

pdf("Fig4D_Hazard.Chrm.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.PerChrm, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.90,1.3)+
  #ylim(0.90,1.3)+
  scale_x_log10(limits = c(0.94, 1.3))+ 
  scale_y_log10(limits = c(0.94, 1.3))+ 
  xlab("Hazard ratio of pq split")+
  ylab("Hazard ratio of MAWC")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.PerChrm.Split.Whole_CancerType_Metas_P53_Age_indel.pdf
# Figure 4D

write.csv(Hazard.PerChrm, "Hazard.PerChrm.MSK.csv")





# calculate all chromosomes at once. 
coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ chrm1Split+chrm2Split+chrm3Split+
        chrm4Split+chrm5Split+chrm6Split+chrm7Split+chrm8Split+chrm9Split+chrm10Split+
        chrm11Split+chrm12Split+chrm16Split+chrm17Split+chrm18Split+chrm19Split+
        chrm20Split + 
        Metastatic + TP53 + Age2 + indelHigh + MSI+ `Cancer Type`,
      data = MSK_Hazard)


   ##### MSK: Hazard ratio per chromosome no BRCA:    ####
MSK_Hazard_noBRCA<- subset(MSK_Hazard, !`Cancer Type` %in% c("Breast Cancer"))
# Hazard ratio per chromosome: 
listofChromosomes<- c("chrm1Split" ,"chrm2Split", "chrm3Split", "chrm4Split","chrm5Split" ,"chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split" , "chrm11Split" ,"chrm12Split","chrm16Split" ,"chrm17Split", "chrm18Split" , "chrm19Split" ,"chrm20Split" )

Hazard.PerChrm.noBRCA<- data.frame(Hazard.Split= numeric(), 
                                   Hazard.Whole= numeric(), 
                                   p.Split= numeric(), 
                                   p.Whole= numeric())

for (i in listofChromosomes){
  Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ MSK_Hazard_noBRCA[,i] + 
                     Metastatic + TP53 + Age2 + indelHigh + MSI + `Cancer Type`,
                   data = MSK_Hazard_noBRCA)
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.noBRCA<- rbind(Hazard.PerChrm.noBRCA, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.noBRCA$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)


# Benjamini-Hochberg correction: 
Hazard.PerChrm.noBRCA$p.Split.adj<- p.adjust(Hazard.PerChrm.noBRCA$p.Split, method = "BH")
Hazard.PerChrm.noBRCA$p.MAWC.adj<- p.adjust(Hazard.PerChrm.noBRCA$p.Whole, method = "BH")

ggplot(Hazard.PerChrm.noBRCA, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.noBRCA, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.noBRCA, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.noBRCA, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.95,1.35)+
  #ylim(0.95,1.35)+
  scale_x_log10(limits = c(0.9, 1.3))+ 
  scale_y_log10(limits = c(0.9, 1.3))+ 
  xlab("Hazard ratio of pq split")+
  ylab("Hazard ratio of MAWC")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
# plot.Hazard.PerChrm.Split.Whole_noBRCA.pdf
Hazard.PerChrm.noBRCA$Hazard.Split > Hazard.PerChrm.noBRCA$Hazard.Whole

write.csv(Hazard.PerChrm.noBRCA, "Hazard.PerChrm.MSK.NoBRCA.csv")




### Hazard ratio 16 without breast cancer
#   Metastatic + TP53 + Age2 +

Cox_MSK_NoBRCA <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ chrm16Split + 
                          Metastatic + TP53 + Age2 + indelHigh + MSI + `Cancer Type`, 
                        data = MSK_Hazard_noBRCA)
Cox_MSK_NoBRCA

pdf("Fig5B_noBRCA.Hazard.pdf", width = 10, height = 10)
plot(
ggforest(Cox_MSK_NoBRCA, data = MSK_Hazard_noBRCA)
)
dev.off()
# plot.Hazard.Chrm16.NoBRCA_CANCERTYPE.TP53.Metastasis.age.pdf
# Figure 5B


coefs <- as.data.frame(summary(Cox_MSK_NoBRCA)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK_NoBRCA)$conf.int) # confidence intervals. lower 95, upper 95
Cox_MSK_NoBRCA2<- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
Cox_MSK_NoBRCA2$Factor<- rownames(Cox_MSK_NoBRCA2)
Cox_MSK_NoBRCA2$Type<- c("Chrm 16", "Chrm 16", 
                          "Metastasis", "TP53", "Age", "Indel", "MSI", "MSI", "MSI", 
                         "Cancer Type", "Cancer Type","Cancer Type","Cancer Type","Cancer Type",
                         "Cancer Type", "Cancer Type","Cancer Type","Cancer Type","Cancer Type",
                         "Cancer Type", "Cancer Type","Cancer Type","Cancer Type","Cancer Type",
                         "Cancer Type", "Cancer Type","Cancer Type","Cancer Type","Cancer Type",
                         "Cancer Type", "Cancer Type","Cancer Type","Cancer Type","Cancer Type")

write.csv(Cox_MSK_NoBRCA2, "Hazard.NoBRCA.MSK.csv")



### Hazard ratio 16 without breast cancer, hepato and ovarian
#  "Breast Cancer", "Hepatobiliary Cancer", "Ovarian Cancer"
MSK_Hazard_noBRCA2<- subset(MSK_Hazard, ! `Cancer Type` %in% c( "Breast Cancer", "Hepatobiliary Cancer", "Ovarian Cancer"))
Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ chrm16Split + 
                   Metastatic + Age2 + TP53 + indelHigh + MSI + `Cancer Type`, 
                 data = MSK_Hazard_noBRCA2)
Cox_MSK
ggforest(Cox_MSK)
# plot.Hazard.Chrm1_noBRCA.noOV.noHEPATO.pdf



### Hazard ratio 16 ONLY breast cancer
MSK_Hazard_BRCA<- subset(MSK_Hazard, `Cancer Type` %in% c("Breast Cancer"))
Cox_MSK_16_BRCA <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ chrm16Split + 
                           Metastatic + TP53 + Age2 + indelHigh + MSI + Subtype, 
                         data = MSK_Hazard_BRCA)
Cox_MSK_16_BRCA
ggforest(Cox_MSK_16_BRCA)
# plot.Hazard.Chrm1_BRCA.Subtype.pdf

coefs <- as.data.frame(summary(Cox_MSK_16_BRCA)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK_16_BRCA)$conf.int) # confidence intervals. lower 95, upper 95
Cox_MSK_subtype<- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
Cox_MSK_subtype$Factor<- rownames(Cox_MSK_subtype)
Cox_MSK_subtype$Type<- c("Chrm 16", "Chrm 16", 
                         "Metastasis", "TP53", "Age", "Indel", "MSI", "MSI", "MSI",
                         "Subtype", "Subtype","Subtype","Subtype" )

write.csv(Cox_MSK_subtype, "Hazard.BRCAsubtype.MSK.csv")




   ##### MSK: Hazard ratio per chromosome TP53WT/Mut: ####

## Hazard for pq split category TP53-WT ONLY: 
Cox_MSK_TP53WT <- coxph(
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + SumAneu + 
    Metastatic + `Age at Sequencing` + indelHigh + MSI + `Cancer Type`,
  data = subset(MSK_Hazard, TP53 == FALSE))

ggforest(Cox_MSK_TP53WT, data = subset(MSK_Hazard, TP53 == FALSE)) #hazard ratio plot
# plot.hazardratio.MSK_Category_TP53WT.pdf
# 10x10

coefs <- as.data.frame(summary(Cox_MSK_TP53WT)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK_TP53WT)$conf.int) # confidence intervals. lower 95, upper 95
Cox_MSK_TP53WT2 <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
Cox_MSK_TP53WT2$Factor<- rownames(Cox_MSK_TP53WT2)
Cox_MSK_TP53WT2$Type<- c("Number pq Split","Number pq Split","Number pq Split", "Number WMCA",  "Number WMCA",  "Number WMCA", 
                         "Number Acro", "Number Acro", "Aneuploidy Score", 
                         "Metastasis", "Age", "Indel", "MSI", "MSI", "MSI",
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                         "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type" )

 write.csv(Cox_MSK_TP53WT2, "Hazard.CoxModel.MSK_TP53WT.csv")




## Hazard for pq split category TP53-Mut ONLY: 
Cox_MSK_TP53mut <- coxph(
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + SumAneu + 
    Metastatic + `Age at Sequencing` + indelHigh + MSI + `Cancer Type`,
  data = subset(MSK_Hazard, TP53 == TRUE))

ggforest(Cox_MSK_TP53mut, data = subset(MSK_Hazard, TP53 == TRUE)) #hazard ratio plot
# plot.hazardratio.MSK_Category_TP53mut.pdf
# 10x10

coefs <- as.data.frame(summary(Cox_MSK_TP53mut)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK_TP53mut)$conf.int) # confidence intervals. lower 95, upper 95
Cox_MSK_TP53mut2 <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
Cox_MSK_TP53mut2$Factor<- rownames(Cox_MSK_TP53mut2)
Cox_MSK_TP53mut2$Type<- c("Number pq Split","Number pq Split","Number pq Split", "Number WMCA",  "Number WMCA",  "Number WMCA", 
                          "Number Acro", "Number Acro", "Aneuploidy Score", 
                          "Metastasis", "Age", "Indel", "MSI", "MSI", "MSI",
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type" )

write.csv(Cox_MSK_TP53mut2, "Hazard.CoxModel.MSK_TP53mut.csv")




### Hazard ratio per metacentric chromosomes TP53_WT ONLY: ###


# Hazard ratio per chromosome: TP53WT
chrmsplitcollumns <- c("chrm1Split" ,"chrm2Split","chrm3Split","chrm4Split" ,"chrm5Split" ,
                       "chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split","chrm11Split" ,
                       "chrm12Split","chrm16Split","chrm17Split","chrm18Split" , "chrm19Split","chrm20Split" )

Hazard.PerChrm.TP53WT<- data.frame(Hazard.Split= numeric(), 
                                   Hazard.Whole= numeric(), 
                                   p.Split= numeric(), 
                                   p.Whole= numeric())
for (i in chrmsplitcollumns){
  Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ subset(MSK_Hazard, TP53 == FALSE)[,i] + 
                     Metastatic  + `Age at Sequencing` + MSI  + `Cancer Type`,
                   data = subset(MSK_Hazard, TP53 == FALSE)  )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.TP53WT<- rbind(Hazard.PerChrm.TP53WT, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.TP53WT$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)

Hazard.PerChrm.TP53WT$p.Split.adj<- p.adjust(Hazard.PerChrm.TP53WT$p.Split, method = "BH")
Hazard.PerChrm.TP53WT$p.MAWC.adj<- p.adjust(Hazard.PerChrm.TP53WT$p.Whole, method = "BH")

ggplot(Hazard.PerChrm.TP53WT, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.TP53WT, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.TP53WT, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.TP53WT, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.93,1.35)+
  #ylim(0.93,1.35)+
  scale_x_log10(limits = c(0.93,1.35))+ 
  scale_y_log10(limits = c(0.93,1.35))+ 
  xlab("Hazard ratio of pq split(TP53-WT)")+
  ylab("Hazard ratio of MAWC (TP53-WT)")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
# plot.Hazard.PerChrm.Split.Whole_TP53WT.pdf





### Hazard ratio per metacentric chromosomes TP53_MUTANT ONLY: ###
Hazard.PerChrm.TP53Mut<- data.frame(Hazard.Split= numeric(), 
                                    Hazard.Whole= numeric(), 
                                    p.Split= numeric(), 
                                    p.Whole= numeric())
for (i in chrmsplitcollumns){
  Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ subset(MSK_Hazard, TP53 == TRUE)[,i] + 
                     Metastatic  + `Age at Sequencing` + MSI + `Cancer Type`,
                   data = subset(MSK_Hazard, TP53 == TRUE)  )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.TP53Mut<- rbind(Hazard.PerChrm.TP53Mut, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.TP53Mut$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)

Hazard.PerChrm.TP53Mut$p.Split.adj<- p.adjust(Hazard.PerChrm.TP53Mut$p.Split, method = "BH")
Hazard.PerChrm.TP53Mut$p.MAWC.adj<- p.adjust(Hazard.PerChrm.TP53Mut$p.Whole, method = "BH")


ggplot(Hazard.PerChrm.TP53Mut, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.TP53Mut, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.TP53Mut, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.TP53Mut, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.9,1.35)+
  #ylim(0.9,1.35)+
  scale_x_log10(limits = c(0.9, 1.35))+ 
  scale_y_log10(limits = c(0.9, 1.35))+ 
  xlab("Hazard ratio of pq split (TP53-Mut)")+
  ylab("Hazard ratio of MAWC (TP53-Mut)")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
# plot.Hazard.PerChrm.Split.Whole_CancerType_TP53MutONLY.pdf

# Supplementary data: 
write.csv(Hazard.PerChrm.TP53Mut, "MSK.Hazard.PerChrm.TP53Mut.csv")
write.csv(Hazard.PerChrm.TP53WT, "MSK.Hazard.PerChrm.TP53wt.csv")




   ##### MSK: Hazard ratio per chromosome Metastatic/Primary: ####

## Hazard for pq split category Primary ONLY: 
Cox_MSK_Primary <- coxph(
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + SumAneu + 
    TP53 + `Age at Sequencing` + indelHigh + MSI + `Cancer Type`,
  data = subset(MSK_Hazard, Metastatic == FALSE))

ggforest(Cox_MSK_Primary, data = subset(MSK_Hazard, Metastatic == FALSE)) #hazard ratio plot
# plot.hazardratio.MSK_Category_Primary.pdf
# 10x10

coefs <- as.data.frame(summary(Cox_MSK_Primary)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK_Primary)$conf.int) # confidence intervals. lower 95, upper 95
Cox_MSK_Primary2 <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
Cox_MSK_Primary2$Factor<- rownames(Cox_MSK_Primary2)
Cox_MSK_Primary2$Type<- c("Number pq Split","Number pq Split","Number pq Split", "Number WMCA",  "Number WMCA",  "Number WMCA", 
                          "Number Acro", "Number Acro", "Aneuploidy Score", 
                          "TP53 mutant", "Age", "Indel", "MSI", "MSI", "MSI", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type" )
write.csv(Cox_MSK_Primary2, "Hazard.CoxModel.MSK_Primary.csv")




## Hazard for pq split category Metastatic: 
Cox_MSK_Met <- coxph(
  Surv(`Overall Survival (Months)`, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + SumAneu + 
    TP53 + `Age at Sequencing` + indelHigh + MSI + `Cancer Type`,
  data = subset(MSK_Hazard, Metastatic == TRUE))

ggforest(Cox_MSK_Met, data = subset(MSK_Hazard, Metastatic == TRUE)) #hazard ratio plot
# plot.hazardratio.MSK_Category_TP53mut.pdf
# 10x10

coefs <- as.data.frame(summary(Cox_MSK_Met)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_MSK_Met)$conf.int) # confidence intervals. lower 95, upper 95
Cox_MSK_Met2 <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
Cox_MSK_Met2$Factor<- rownames(Cox_MSK_Met2)
Cox_MSK_Met2$Type<- c("Number pq Split","Number pq Split","Number pq Split", "Number WMCA",  "Number WMCA",  "Number WMCA", 
                      "Number Acro", "Number Acro", "Aneuploidy Score", 
                      "TP53 mutant", "Age", "Indel", "MSI", "MSI", "MSI", 
                      "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                      "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                      "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                      "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                      "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type" )
write.csv(Cox_MSK_Met2, "Hazard.CoxModel.MSK_Metastatic.csv")




### Hazard ratio per chromosomes Primary: ###

MSK_Hazard$Metastatic <- MSK_Hazard$`Sample Type` == "Metastasis"

# Hazard ratio per chromosome: Primary
Hazard.PerChrm.Primary<- data.frame(Hazard.Split= numeric(), 
                                    Hazard.Whole= numeric(), 
                                    p.Split= numeric(), 
                                    p.Whole= numeric())
for (i in 77:93){
  Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ subset(MSK_Hazard, Metastatic == FALSE)[,i] + 
                     Metastatic  + `Age at Sequencing` + indelHigh + MSI+ `Cancer Type`,
                   data = subset(MSK_Hazard, Metastatic == FALSE)  )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.Primary<- rbind(Hazard.PerChrm.Primary, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.Primary$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)

Hazard.PerChrm.Primary$p.Split.adj<- p.adjust(Hazard.PerChrm.Primary$p.Split, method = "BH")
Hazard.PerChrm.Primary$p.MAWC.adj<- p.adjust(Hazard.PerChrm.Primary$p.Whole, method = "BH")


ggplot(Hazard.PerChrm.Primary, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.Primary, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.Primary, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.Primary, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.93,1.35)+
  #ylim(0.93,1.35)+
  scale_x_log10(limits = c(0.8, 2.25))+ 
  scale_y_log10(limits = c(0.8, 2.25))+ 
  xlab("Hazard ratio of pq split (Primary)")+
  ylab("Hazard ratio of MAWC (Primary)")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
# plot.Hazard.PerChrm.Split.Whole_Primary.pdf



# Hazard ratio per chromosome: Metastatic
Hazard.PerChrm.Met<- data.frame(Hazard.Split= numeric(), 
                                Hazard.Whole= numeric(), 
                                p.Split= numeric(), 
                                p.Whole= numeric())
for (i in 77:93){
  Cox_MSK <- coxph(Surv(`Overall Survival (Months)`, OS_CENSOR) ~ subset(MSK_Hazard, Metastatic == TRUE)[,i] + 
                     Metastatic  + `Age at Sequencing` + indelHigh + MSI+  `Cancer Type`,
                   data = subset(MSK_Hazard, Metastatic == TRUE)  )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.Met<- rbind(Hazard.PerChrm.Met, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.Met$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)


Hazard.PerChrm.Met$p.Split.adj<- p.adjust(Hazard.PerChrm.Met$p.Split, method = "BH")
Hazard.PerChrm.Met$p.MAWC.adj<- p.adjust(Hazard.PerChrm.Met$p.Whole, method = "BH")


ggplot(Hazard.PerChrm.Met, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.Met, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.Met, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.Met, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.93,1.35)+
  #ylim(0.93,1.35)+
  scale_x_log10(limits = c(0.83, 1.3))+ 
  scale_y_log10(limits = c(0.83, 1.3))+ 
  xlab("Hazard ratio of pq split (Met)")+
  ylab("Hazard ratio of MAWC (Met)")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
# plot.Hazard.PerChrm.Split.Whole_Metastatic.pdf



# Supplementary data: 
write.csv(Hazard.PerChrm.Met,     "MSK.Hazard.PerChrm.Metastatic.csv")
write.csv(Hazard.PerChrm.Primary, "MSK.Hazard.PerChrm.Primary.csv")




#### Hazard ratio (Cox model): TCGA                                 (Sup Fig 1E) ####

# Add TP53 mutation data, cancer type, genome doubling, percent pqSplit and percent WholeChrm into a file for TCGA
# Merge data to get more info and about patients
TCGA_Patient_Aneu.Split<- merge(TCGA_Aneu.Split, TCGA_Sample[, c("SAMPLE_ID","PATIENT_ID", "CANCER_TYPE", "SAMPLE_TYPE", "MSI_SENSOR_SCORE")], 
                                by.x= "Sample", by.y= "SAMPLE_ID")

TCGA_Patient_Aneu.Split<- merge(y= TCGA_Patient, x= TCGA_Patient_Aneu.Split, 
                                by.y= "PATIENT_ID", by.x= "PATIENT_ID")
TCGA_Patient_Aneu.Split <- TCGA_Patient_Aneu.Split %>%
  separate(col = OS_STATUS, into = c("OS_CENSOR", "OS_STATUS"), sep = ":") 


#TCGA_Patient_Aneu.Split #split chromosome data, p53, genome doubling, cancer type. See above code.

TCGA_Patient_Aneu.Split<- merge(TCGA_Patient_Aneu.Split, TCGA.indel, by.x="Sample", by.y="Var1", all.x=TRUE)

# TCGA Per Tumor type analysis: 
TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)


TCGA_Patient_Aneu.Split$TP53<- TCGA_Patient_Aneu.Split$Sample %in% TCGA_TP53Mut
TCGA_Patient_Aneu.Split$OS_CENSOR<- as.numeric(TCGA_Patient_Aneu.Split$OS_CENSOR)

TCGA_Patient_Aneu.Split$Age2<- TCGA_Patient_Aneu.Split$AGE #factors are set from 0 to 1 or TRUE FALSE
TCGA_Patient_Aneu.Split$GD<- TCGA_Patient_Aneu.Split$Genome_doublings>0  #factors are set from 0 to 1 or TRUE FALSE
TCGA_Patient_Aneu.Split$NumSplit<- TCGA_Patient_Aneu.Split$PercentSplit*17 
TCGA_Patient_Aneu.Split$NumWhole<- TCGA_Patient_Aneu.Split$PercentWhole*17 
TCGA_Patient_Aneu.Split$indelHigh<- TCGA_Patient_Aneu.Split$Freq>0
TCGA_Patient_Aneu.Split$Stage<- TCGA_Patient_Aneu.Split$AJCC_PATHOLOGIC_TUMOR_STAGE

TCGA_Patient_Aneu.Split<- TCGA_Patient_Aneu.Split %>% 
  mutate(MSI = case_when(
    MSI_SENSOR_SCORE == 0 ~ "Stable",
    MSI_SENSOR_SCORE > 0 & MSI_SENSOR_SCORE <10 ~ "Intermediate",
    MSI_SENSOR_SCORE >= 10 ~ "Instable",
    TRUE        ~ "NA"  # Catch-all/Else condition
  ))

TCGA_Patient_Aneu.Split$MSI <- factor(TCGA_Patient_Aneu.Split$MSI, levels = c("NA", "Stable", "Intermediate", "Instable"))


TCGA_Patient_Aneu.Split$SplitCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$SplitCategory)){
  if(TCGA_Patient_Aneu.Split$Aneu.SplitChrm[i] == 0){
    TCGA_Patient_Aneu.Split$SplitCategory[i]<- "No pq split"
  } else if (TCGA_Patient_Aneu.Split$Aneu.SplitChrm[i] < 3){
    TCGA_Patient_Aneu.Split$SplitCategory[i]<- "low pq split (1-2)"
  } else if (TCGA_Patient_Aneu.Split$Aneu.SplitChrm[i] < 7){
    TCGA_Patient_Aneu.Split$SplitCategory[i]<- "med pq split (3-6)"
  } else{
    TCGA_Patient_Aneu.Split$SplitCategory[i]<- "high pq split (7+)"
  }
}
TCGA_Patient_Aneu.Split$SplitCategory<- factor(TCGA_Patient_Aneu.Split$SplitCategory, levels = c("No pq split", "low pq split (1-2)", 
                                                         "med pq split (3-6)", "high pq split (7+)"))

TCGA_Patient_Aneu.Split$WholeCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$WholeCategory)){
  if(TCGA_Patient_Aneu.Split$Aneu.WholeChrm[i] == 0){
    TCGA_Patient_Aneu.Split$WholeCategory[i]<- "No MAWC"
  } else if (TCGA_Patient_Aneu.Split$Aneu.WholeChrm[i] < 3){
    TCGA_Patient_Aneu.Split$WholeCategory[i]<- "low MAWC (1-2)"
  } else if (TCGA_Patient_Aneu.Split$Aneu.WholeChrm[i] < 7){
    TCGA_Patient_Aneu.Split$WholeCategory[i]<- "med MAWC (3-6)"
  } else{
    TCGA_Patient_Aneu.Split$WholeCategory[i]<- "high MAWC (7+)"
  }
}
TCGA_Patient_Aneu.Split$WholeCategory<- factor(TCGA_Patient_Aneu.Split$WholeCategory, 
                                               levels = c("No MAWC", "low MAWC (1-2)",
                                                          "med MAWC (3-6)", "high MAWC (7+)"))

TCGA_Patient_Aneu.Split$CountAcro<- rowSums(abs(TCGA_Patient_Aneu.Split[,c(39,40,41,52,53)])) # number of aneuploid acrocentric chromosomes
TCGA_Patient_Aneu.Split$AcroCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$AcroCategory)){
  if(TCGA_Patient_Aneu.Split$CountAcro[i] == 0){
    TCGA_Patient_Aneu.Split$AcroCategory[i]<- "No Acro"
  } else if (TCGA_Patient_Aneu.Split$CountAcro[i] < 3){
    TCGA_Patient_Aneu.Split$AcroCategory[i]<- "Low Acro (1-2)"
  } else{
    TCGA_Patient_Aneu.Split$AcroCategory[i]<- "Medium Acro (3-5)"
  }
}
TCGA_Patient_Aneu.Split$AcroCategory<- factor(TCGA_Patient_Aneu.Split$AcroCategory, 
                                               levels = c("No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"))
write.csv(TCGA_Patient_Aneu.Split, "TCGA_Chrmpq_split.csv")

TCGA_Patient_Aneu.Split$`AneuploidyScore(AS).y`

Cox_TCGA <- coxph(
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + 
    GD + TP53 + AGE + indelHigh + Stage + MSI + CANCER_TYPE,
  data = TCGA_Patient_Aneu.Split)

summary(Cox_TCGA)
coef(summary(Cox_TCGA))[,5] #this is pvalue for coxph model. Pr(>|z|)


coefs <- as.data.frame(summary(Cox_TCGA)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_TCGA)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_TCGA <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_TCGA$Factor<- rownames(coxmodel_df_TCGA)
coxmodel_df_TCGA$Type<- c("Number pq Split", "Number pq Split","Number pq Split", 
                          "Number WMCA",  "Number WMCA", "Number WMCA", 
                          "Number Acro", "Number Acro", "Aneuploidy Score", 
                          "Genome Doubling", "TP53 mutant", "Age",  "Indel", 
                          "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", 
                          "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage",
                           "Stage", "Stage", "Stage",
                          "MSI", "MSI", "MSI", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", 
                          "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type", "Tumor Type" )


ggplot(coxmodel_df_TCGA, aes(x=exp(coef), y= -log2(`Pr(>|z|)`), color = Type) )+
  geom_hline(yintercept = 0 )+ 
  geom_vline(xintercept = 1 )+ 
  geom_point()+
  scale_x_log10()+
  #geom_hline(yintercept = -log2(0.05), color= "grey50" )+ 
  xlab("Hazard ratio\ngreater hazard -->")+ 
  ylab("-log2(pvalue)")+ # bonferroni corrected
  #geom_text(aes(label=as.character(Factor)), hjust=0,vjust=0)+
  theme_classic()
# plot.hazard.pvalue.TCGA_category_Stage.pdf


pdf("FigS1J.pdf", width = 5, height = 4)
plot(
ggforest(Cox_TCGA, data = TCGA_Patient_Aneu.Split) 
)
dev.off() 
#hazard ratio plot
# plot.hazardratio.TCGA_Category_indel.pdf
# Sup. Figure 1J

write.csv(coxmodel_df_TCGA, "Hazard.CoxModel.TCGA_Total.csv")






# Hazard score: aneuploidy score only 
Cox_TCGA_AneuScore <- coxph(
  Surv(OS_MONTHS, OS_CENSOR) ~ `AneuploidyScore(AS).y` + 
    GD + TP53 + AGE + indelHigh + Stage + MSI + CANCER_TYPE,
  data = TCGA_Patient_Aneu.Split)

coefs <- as.data.frame(summary(Cox_TCGA_AneuScore)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_TCGA_AneuScore)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_TCGA_Aneu <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_TCGA_Aneu$Factor<- rownames(coxmodel_df_TCGA_Aneu)
coxmodel_df_TCGA_Aneu$Type<- c( "Aneuploidy Score", 
                          "Genome Doubling", "TP53 mutant", "Age", "Indel", 
                          "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", 
                          "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", 
                          "Stage", "Stage", "Stage", "Stage", 
                          "MSI", "MSI", "MSI",
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type", "Tumor Type" )
coxmodel_df_TCGA_Aneu


write.csv(coxmodel_df_TCGA_Aneu, "Hazard.CoxModel.TCGA_AneuScoreOnly.csv")



   ##### Likelihood Ratio Test,  c-index#### 
## to see if pq split improves survival model, calculate the LTR and c-index

Covariate_Hazard_TCGA <- coxph( # covariates only
  Surv(OS_MONTHS, OS_CENSOR) ~ GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(Covariate_Hazard_TCGA)$concordance# c-index:0.6492068


Cox_TCGA2<- coxph( # Aneuploidy score + MAWC + AAWC + pq split
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` +
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(Cox_TCGA2)$concordance# c-index:0.6507363


Cox_TCGA_AneuScore2 <- coxph(# aneuploidy score only
  Surv(OS_MONTHS, OS_CENSOR) ~ `AneuploidyScore(AS).y` + 
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split) 
concordance(Cox_TCGA_AneuScore2)$concordance# c-index:0.6498817


pqSplitonly_Hazard_TCGA <- coxph( # pq split only
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + 
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(pqSplitonly_Hazard_TCGA)$concordance# c-index:0.6492474


wholeonly_Hazard_TCGA <- coxph( # MAWC AAWC only
  Surv(OS_MONTHS, OS_CENSOR) ~  WholeCategory + AcroCategory  + 
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(wholeonly_Hazard_TCGA)$concordance# c-index:0.6505442


pqSplit.AS_Hazard_TCGA <- coxph( # pq split AS
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + `AneuploidyScore(AS).y` + 
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(pqSplit.AS_Hazard_TCGA)$concordance# c-index:0.6496686


Whole.AS_Hazard_TCGA <- coxph( #  MAWC AAWC  AS
  Surv(OS_MONTHS, OS_CENSOR) ~  WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + 
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(Whole.AS_Hazard_TCGA)$concordance# c-index:0.6510245


Whole.pqsplit_Hazard_TCGA <- coxph( #  MAWC AAWC  pq split
  Surv(OS_MONTHS, OS_CENSOR) ~  SplitCategory + WholeCategory + AcroCategory + 
    GD  + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53), 
  data = TCGA_Patient_Aneu.Split)
concordance(Whole.pqsplit_Hazard_TCGA)$concordance# c-index:0.6502696



# Likelihood Ratio Test between aneuploidy score alone and pq split/MAWC/AAWC scores: 
# compare test that has A + B + C to test with A + B + C + D to see if D is significant

# covariate only vs MAWC + AAWC + pq split
anova(Whole.pqsplit_Hazard_TCGA, Covariate_Hazard_TCGA,  test = "LRT") 
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
#Model 1: ~ SplitCategory + WholeCategory + AcroCategory + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)   
#1 -12032                        
#2 -12044 23.015  8   0.003345 **



## compare pq split + MAWC + AAWC + AS  vs covariate only analysis: 
anova( Covariate_Hazard_TCGA, Cox_TCGA2,  test = "LRT") # aneuploidy score only vs aneuploidy score + MAWC + AAWC + pq split
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
#Model 1: ~ GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)   
#1 -12044                        
#2 -12031 25.751  9   0.002243 **


# whole chrm vs covariate
anova( Covariate_Hazard_TCGA, wholeonly_Hazard_TCGA, test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
# Model 1: ~ GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ WholeCategory + AcroCategory + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)
#1 -12044                     
#2 -12040 8.8546  5      0.115



# pq split vs covariate
anova(Covariate_Hazard_TCGA, pqSplitonly_Hazard_TCGA,   test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
#Model 1: ~ GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ SplitCategory + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -12044                         
#2 -12035 18.474  3  0.0003512 ***



# aneuploidy score vs covaraiate
anova(Covariate_Hazard_TCGA, Cox_TCGA_AneuScore2,   test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
#Model 1: ~ GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)
#1 -12044                     
#2 -12044 1.0083  1     0.3153



# All vs all except MAWC AAWC
anova( pqSplit.AS_Hazard_TCGA, Cox_TCGA2, test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
#Model 1: ~ SplitCategory + `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)
#1 -12035                     
#2 -12031 7.9405  5     0.1595


# All vs all except pq split
anova( Cox_TCGA2, Whole.AS_Hazard_TCGA,  test = "LRT")
#Analysis of Deviance Table
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
#Model 1: ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)
#1 -12031                     
#2 -12034 5.9449  3     0.1143


# All vs all except MAWC + AAWC + pq split
anova(Cox_TCGA_AneuScore2, Cox_TCGA2,  test = "LRT")
# Cox model: response is  Surv(OS_MONTHS, OS_CENSOR)
# Model 1: ~ `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#Model 2: ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + GD + AGE + indelHigh + MSI + Stage + strata(CANCER_TYPE, TP53)
#loglik  Chisq Df Pr(>|Chi|)    
#1 -12044                         
#2 -12031 26.759  8  0.0007778 ***



cox.zph(Covariate_Hazard_TCGA)
#           chisq df      p
#GD         5.177  1 0.0229
#AGE        0.354  1 0.5521
#indelHigh  0.135  1 0.7131
#MSI        0.695  3 0.8744
#Stage     35.256 17 0.0058
#GLOBAL    40.282 23 0.0143

cox.zph(Cox_TCGA2)
#                       chisq df      p
#SplitCategory            6.366  3 0.095
#WholeCategory            4.941  3 0.176
#AcroCategory             4.660  2 0.097
#`AneuploidyScore(AS).y`  4.300  1 0.038
#GD                       4.473  1 0.034
#AGE                      0.304  1 0.581
#indelHigh                0.275  1 0.600
#MSI                      0.640  3 0.887
#Stage                   33.246 17 0.010
#GLOBAL                  48.517 32 0.031


#number of patients: 10430
length(unique(TCGA_Patient_Aneu.Split$PATIENT_ID))

# number of samples: 10440
length(TCGA_Patient_Aneu.Split$Sample)



   ##### TCGA: Hazard ratio TP53 WT/Mut: ####

# TP53-WT: 
Cox_TCGA_TP53 <- coxph(
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + 
    GD + AGE + indelHigh + MSI + Stage + CANCER_TYPE,
  data = subset(TCGA_Patient_Aneu.Split, TP53==FALSE))

summary(Cox_TCGA_TP53)
coef(summary(Cox_TCGA_TP53))[,5] #this is pvalue for coxph model. Pr(>|z|)


coefs <- as.data.frame(summary(Cox_TCGA_TP53)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_TCGA_TP53)$conf.int) # confidence intervals. lower 95, upper 95
TCGA_hazard_TP53WT <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
TCGA_hazard_TP53WT$Factor<- rownames(TCGA_hazard_TP53WT)
TCGA_hazard_TP53WT$Type<- c("Number pq Split", "Number pq Split","Number pq Split", "Number WMCA",  "Number WMCA", "Number WMCA", 
                          "Number Acro", "Number Acro", "Aneuploidy Score", 
                          "Genome Doubling", "Age",  "Indel", 
                          "MSI", "MSI", "MSI", 
                          "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", 
                          "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", "Stage", 
                          "Stage", "Stage", "Stage", "Stage",
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type", "Tumor Type" )



ggforest(Cox_TCGA_TP53, data = TCGA_Patient_Aneu.Split) #hazard ratio plot
# plot.hazard.TCGA_TP53WT.pdf


write.csv(TCGA_hazard_TP53WT, "Hazard.CoxModel.TCGA_TP53WT.csv")




### TP53 Mutant
Cox_TCGA_TP53Mut <- coxph(
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS).y` + 
    GD + AGE + indelHigh + MSI + Stage + CANCER_TYPE,
  data = subset(TCGA_Patient_Aneu.Split, TP53==TRUE))

summary(Cox_TCGA_TP53Mut)
coef(summary(Cox_TCGA_TP53Mut))[,5] #this is pvalue for coxph model. Pr(>|z|)


coefs <- as.data.frame(summary(Cox_TCGA_TP53Mut)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_TCGA_TP53Mut)$conf.int) # confidence intervals. lower 95, upper 95
TCGA_hazard_TP53Mut <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
TCGA_hazard_TP53Mut$Factor<- rownames(TCGA_hazard_TP53Mut)
TCGA_hazard_TP53Mut$Type<- c("Number pq Split", "Number pq Split","Number pq Split", 
                             "Number WMCA",  "Number WMCA", "Number WMCA", 
                            "Number Acro", "Number Acro", "Aneuploidy Score", 
                            "Genome Doubling", "Age",  "Indel", 
                            "MSI", "MSI", "MSI", 
                            "Stage", "Stage", "Stage", "Stage", 
                            "Stage", "Stage", "Stage","Stage", 
                            "Stage", "Stage", "Stage", "Stage", 
                            "Stage", "Stage", "Stage", "Stage", # "Stage", "Stage",
                            "Tumor Type", "Tumor Type","Tumor Type",# "Tumor Type","Tumor Type", 
                            "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                            "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                            "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                            "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type", "Tumor Type" )



#ggforest(Cox_TCGA_TP53Mut, data = subset(TCGA_Patient_Aneu.Split, TP53==TRUE)) #hazard ratio plot
# plot.hazard.TCGA_TP53Mut.pdf


write.csv(TCGA_hazard_TP53Mut, "Hazard.CoxModel.TCGA_TP53WT.csv")



   ##### TCGA: Hazard ratio per tissue type:                        (Sup. Figure 3D, 3F) #####


# Hazard of >2 pq split Per tissuetype: 
TCGA_Patient_Aneu.Split$highpqsplit<- TCGA_Patient_Aneu.Split$Aneu.SplitChrm>2
TissueTypes<- c("Glioblastoma" , "Ovarian Epithelial Tumor" ,"Non-Small Cell Lung Cancer" ,"Prostate Cancer"  , 
                "Endometrial Cancer", "Bladder Cancer" ,     "Seminoma" ,      
                "Esophagogastric Cancer",             
                "Pancreatic Cancer", "Renal Non-Clear Cell Carcinoma", "Hepatobiliary Cancer"  ,             
                "Cervical Cancer" ,                    "Sarcoma" ,                            "Breast Cancer"  ,                    
                 "Thymic Epithelial Tumor" ,            "Pleural Mesothelioma"   ,             "Colorectal Cancer"     ,             
                "Melanoma",                            "Cholangiocarcinoma"   ,               "Renal Clear Cell Carcinoma"  ,       
                "Thyroid Cancer" ,                     "Head and Neck Cancer"   ,            
                "Glioma",                              "Mature B-Cell Neoplasms"   ,          "Adrenocortical Carcinoma"   ,        
                "Pheochromocytoma" )
# No  "Leukemia" ,  "Ocular Melanoma"  ,   "Miscellaneous Neuroepithelial Tumor" , "Non-Seminomatous Germ Cell Tumor", "Seminoma" ,
# not enough samples 

Hazard.Pertissue.highpq.TCGA<- data.frame(Hazard.Split= numeric(), 
                                        p.Split= numeric(), 
                                        CANCER_TYPE= character())
for (i in TissueTypes){
  Cox_MSK <- tryCatch({
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highpqsplit + TP53 + GD + AGE + Indel + MSI + Stage,
           data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% i ) )
  }, error = function(e) {
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highpqsplit + TP53 + GD + AGE + indelHigh,
           data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% i ) ) # If error, run again without stage as variable. not all tissue types have multipel stages
  })
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  pSplit<- coefs$`Pr(>|z|)`[1]
  
  Hazard.Pertissue.highpq.TCGA<- rbind(Hazard.Pertissue.highpq.TCGA, data.frame(
    Hazard.Split = ExpCoefSplit, 
    p.Split = pSplit, 
    CANCER_TYPE = i)) 
}
i = "Seminoma"

Hazard.Pertissue.highpq.TCGA$p.Split.adj<- p.adjust(Hazard.Pertissue.highpq.TCGA$p.Split, method = "BH")

pdf("FigS3B.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.Pertissue.highpq.TCGA, aes(x=Hazard.Split, y=-log2(p.Split))) +
  geom_point()+
  geom_point(data= subset(Hazard.Pertissue.highpq.TCGA, p.Split< (0.05) ), color = "red")+
  scale_x_log10(limits = c(0.4,60))+
  ylim(0,25)+
  ylab("-log2(p-value)")+
  xlab("Hazard ratio of pq split")+
  geom_text(aes(label=as.character(CANCER_TYPE)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.TissueType.pqsplit_TCGA_indel.pdf
# Sup. Figure 3B


### MAWC per tissue type
TCGA_Patient_Aneu.Split$highMAWC<- TCGA_Patient_Aneu.Split$Aneu.WholeChrm>2

TissueTypes<- c("Glioblastoma" , "Ovarian Epithelial Tumor" ,"Non-Small Cell Lung Cancer" ,"Prostate Cancer"  , 
                "Endometrial Cancer", "Bladder Cancer" ,           
                "Seminoma" , "Esophagogastric Cancer",             
                "Pancreatic Cancer", "Renal Non-Clear Cell Carcinoma", "Hepatobiliary Cancer"  ,             
                "Cervical Cancer" ,                    "Sarcoma" ,                            "Breast Cancer"  ,                    
                "Thymic Epithelial Tumor" ,            "Pleural Mesothelioma"   ,             "Colorectal Cancer"     ,             
                "Melanoma",                            "Cholangiocarcinoma"   ,               "Renal Clear Cell Carcinoma"  ,       
                "Thyroid Cancer" ,                     "Head and Neck Cancer"   ,            
                "Glioma",                              "Mature B-Cell Neoplasms"   ,          "Adrenocortical Carcinoma"   ,        
                "Pheochromocytoma", "Miscellaneous Neuroepithelial Tumor"  )
# No  "Leukemia" ,  "Ocular Melanoma"  ,   "Non-Seminomatous Germ Cell Tumor", not enough samples 

Hazard.Pertissue.MAWC.TCGA<- data.frame(Hazard.MAWC= numeric(), 
                                          p.MAWC= numeric(), 
                                          CANCER_TYPE= character())
for (i in TissueTypes){
  Cox_MSK <- tryCatch({
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highMAWC + TP53 + GD + AGE + indelHigh + MSI + Stage,
           data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% i ) )
  }, error = function(e) {
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highMAWC + TP53 + GD + AGE + indelHigh,
           data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% i ) ) # If error, run again without stage as variable. not all tissue types have multipel stages
  })
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  pSplit<- coefs$`Pr(>|z|)`[1]
  
  Hazard.Pertissue.MAWC.TCGA<- rbind(Hazard.Pertissue.MAWC.TCGA, data.frame(
    Hazard.MAWC = ExpCoefSplit, 
    p.MAWC = pSplit, 
    CANCER_TYPE = i)) 
}
i 

Hazard.Pertissue.MAWC.TCGA$p.MAWC.adj<- p.adjust(Hazard.Pertissue.MAWC.TCGA$p.MAWC, method = "BH")
pdf("FigS3F.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.Pertissue.MAWC.TCGA, aes(x=Hazard.MAWC, y=-log2(p.MAWC))) +
  geom_point()+
  geom_point(data= subset(Hazard.Pertissue.MAWC.TCGA, p.MAWC< (0.05) ), color = "Red")+
  scale_x_log10(limits = c(0.4,60))+
  ylim(0,25)+
  ylab("-log2(p-value)")+
  xlab("Hazard ratio of MAWC")+
  geom_text(aes(label=as.character(CANCER_TYPE)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.TissueType.MAWC_TCGA_indel.pdf
# Sup. Figure 3F

Hazard.Pertissue.TCGA<- merge(Hazard.Pertissue.highpq.TCGA, Hazard.Pertissue.MAWC.TCGA, by.x="CANCER_TYPE", by.y="CANCER_TYPE")

write.csv(Hazard.Pertissue.TCGA, "Hazard.Pertissue.TCGA.csv")


ggplot(Hazard.Pertissue.TCGA, aes(y=Hazard.MAWC, x=Hazard.Split)) +
  geom_point()+
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "grey50")+
  geom_point(data= subset(Hazard.Pertissue.TCGA, p.MAWC< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.Pertissue.TCGA, p.Split< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.Pertissue.TCGA, p.Split< (0.05) & p.MAWC< (0.05)  ), color = "gold2")+
  scale_x_log10(limits = c(0.3,30))+
  scale_y_log10(limits = c(0.3,30))+
  ylab("Hazard ratio of MAWC")+
  xlab("Hazard ratio of pq split")+
  geom_text(aes(label=as.character(CANCER_TYPE)), hjust=0,vjust=0)
# plot.Hazard.TissueType.SplitMAWC_TCGA.pdf





Endo<- coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highpqsplit + TP53 + GD + AGE + indelHigh + MSI,
              data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Endometrial Cancer" ) ) )
coefs <- as.data.frame(summary(Endo)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Endo)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_TCGA <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_TCGA$Factor<- rownames(coxmodel_df_TCGA)
coxmodel_df_TCGA$Type<- c("High pq splitting", "TP53 mutant", "Genome Doubling", "Age", "Indel", "MSI", "MSI","MSI")

write.csv(coxmodel_df_TCGA, "Hazard.TCGA.Endometrial.csv")


Sarcoma<- coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highpqsplit + TP53 + GD + AGE + indelHigh + MSI,
                 data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Sarcoma" ) ) )
coefs <- as.data.frame(summary(Sarcoma)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Sarcoma)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_TCGA <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_TCGA$Factor<- rownames(coxmodel_df_TCGA)
coxmodel_df_TCGA$Type<- c("High pq splitting", "TP53 mutant", "Genome Doubling", "Age", "indel High", "MSI","MSI","MSI")

write.csv(coxmodel_df_TCGA, "Hazard.TCGA.Sarcoma.csv")


RNCCC<- coxph( Surv(OS_MONTHS, OS_CENSOR) ~  highpqsplit + TP53 + GD + AGE + Stage + indelHigh + MSI,
               data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Renal Non-Clear Cell Carcinoma" ) ) )
coefs <- as.data.frame(summary(RNCCC)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(RNCCC)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_TCGA <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_TCGA$Factor<- rownames(coxmodel_df_TCGA)
coxmodel_df_TCGA$Type<- c("High pq splitting", "TP53 mutant", "Genome Doubling", "Age", "Stage","Stage","Stage","Stage", "indel High","MSI","MSI","MSI")

write.csv(coxmodel_df_TCGA, "Hazard.TCGA.RNCCC.csv")





   ##### TCGA: Hazard ratio per chromosome:                         (Sup Fig 4D) ####

# Add TP53 mutation data, cancer type, genome doubling, percent pqSplit and percent WholeChrm into a file for MSK

TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)

TCGA.indelSamples<- subset(TCGA.indel, Freq >0)$Var1
TCGA_Patient_Aneu.Split$indelHigh<- TCGA_Patient_Aneu.Split$Sample %in% TCGA.indelSamples

TCGA_Patient_Aneu.Split$TP53<- TCGA_Patient_Aneu.Split$Sample %in% TCGA_TP53Mut
TCGA_Patient_Aneu.Split$OS_CENSOR<- as.numeric(TCGA_Patient_Aneu.Split$OS_CENSOR)
TCGA_Patient_Aneu.Split$Age2<- TCGA_Patient_Aneu.Split$AGE 
TCGA_Patient_Aneu.Split$GD<- TCGA_Patient_Aneu.Split$Genome_doublings>0  #factors are set from 0 to 1 or TRUE FALSE


# Plot high vs low splitting cells survival curve: chrm 1
chrms <- c(1:12, 16:20)   # same chromosomes as your original (13-15 skipped)
chrm_cols <- paste0("Chrm", chrms)

code_map <- c("00"   = "Neutral",
              "11"   = "Whole Chrm Aneuploid",
              "-1-1" = "Whole Chrm Aneuploid",
              "10"   = "pq split",
              "-10"  = "pq split",
              "01"   = "pq split",
              "0-1"  = "pq split",
              "1-1"  = "pq split",
              "-11"  = "pq split")

recode_chrm <- function(x) unname(code_map[as.character(x)])

split_cols <- lapply(TCGA_Patient_Aneu.Split[, chrm_cols], recode_chrm)
names(split_cols) <- paste0("chrm", chrms, "Split")

TCGA_Patient_Aneu.Split[names(split_cols)] <- split_cols


TCGA_Patient_Aneu.Split$CountAcro<- rowSums(abs(TCGA_Patient_Aneu.Split[,c("13q" ,"14q", "15q" ,"21q" ,"22q" )])) # number of aneuploid acrocentric chromosomes
TCGA_Patient_Aneu.Split$AcroCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$AcroCategory)){
  if(TCGA_Patient_Aneu.Split$CountAcro[i] == 0){
    TCGA_Patient_Aneu.Split$AcroCategory[i]<- "No Acro"
  } else if (TCGA_Patient_Aneu.Split$CountAcro[i] < 3){
    TCGA_Patient_Aneu.Split$AcroCategory[i]<- "Low Acro (1-2)"
  } else{
    TCGA_Patient_Aneu.Split$AcroCategory[i]<- "Medium Acro (3-5)"
  }
}
TCGA_Patient_Aneu.Split$AcroCategory<- factor(TCGA_Patient_Aneu.Split$AcroCategory, 
                                              levels = c("No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"))


#  + TP53 + Age2 + GD +
# Hazard ratio per chromosome: 
listofChromosomes<- c("chrm1Split" ,"chrm2Split", "chrm3Split", "chrm4Split","chrm5Split" ,"chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split" , "chrm11Split" ,"chrm12Split","chrm16Split" ,"chrm17Split", "chrm18Split" , "chrm19Split" ,"chrm20Split" )
Hazard.PerChrm.TCGA<- data.frame(Hazard.Split= numeric(), 
                                 Hazard.Whole= numeric(), 
                                 p.Split= numeric(), 
                                 p.Whole= numeric())
for (i in listofChromosomes){
  Cox_MSK <- coxph( Surv(OS_MONTHS, OS_CENSOR) ~ TCGA_Patient_Aneu.Split[,i] + TP53 + Age2 + indelHigh + MSI + Stage + CANCER_TYPE,
                    data = TCGA_Patient_Aneu.Split )
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.TCGA<- rbind(Hazard.PerChrm.TCGA, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.TCGA$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)


Hazard.PerChrm.TCGA$p.Split.adj<- p.adjust(Hazard.PerChrm.TCGA$p.Split, method = "BH")
Hazard.PerChrm.TCGA$p.MAWC.adj<- p.adjust(Hazard.PerChrm.TCGA$p.Whole, method = "BH")

pdf("FigS4D.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.PerChrm.TCGA, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.TCGA, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.TCGA, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.TCGA, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.85,1.2)+
  #ylim(0.85,1.2)+
  scale_x_log10(limits = c(0.85,1.2))+ 
  scale_y_log10(limits = c(0.85,1.2))+ 
  xlab("Hazard ratio of pq split")+
  ylab("Hazard ratio of MAWC")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.PerChrm.Split.Whole.TCGA_TissueType.TP53.Age.Stage.indel.pdf

write.csv(Hazard.PerChrm.TCGA, "Hazard.PerChrm.TCGA_Stage.csv")
# Sup. Figure 4D




### Hazard ratio 10 without brain cancer
TCGA_Hazard_noBRCA<- subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma"))
Cox_TCGA <- coxph( Surv(OS_MONTHS, OS_CENSOR) ~ chrm10Split + CANCER_TYPE, data = TCGA_Hazard_noBRCA)

ggforest(Cox_TCGA, data =TCGA_Hazard_noBRCA )
# plot.Hazard.TCGA.Chrm10.BRAINONLY.pdf
# No brain: chrm10: MAWC:1.05522 NS, pq split: 1.12532 0.019


   ##### TCGA: Hazard ratio per chromosome: BRAIN vs NO BRAIN       (Sup Fig 5F-5G) ####
# We reclassified brain cancers into three subtypes: 
# Glioblastoma, defined by IDH1 mutations
# Oligodendroglioma, defined by IDH1-WT and co 1p/19q loss
# Astrocytoma, defined by IDH1-WT without 1p or 19q loss

TCGA_IDHMut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "IDH1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_IDHWT <- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_IDHMut) # all in list, remove from list


TCGA_Glioblastoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioblastoma") ) #  "Glioma"  & 
# Sample %in% TCGA_IDHWT) #657

TCGA_IDHWT_Glioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                                  Sample %in% TCGA_IDHWT) # 154 

TCGA_Oligodendroglioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                                  Sample %in% TCGA_IDHMut & 
                                  `1p` == -1 & 
                                  `19q` == -1) # 154 
# Note: ALL Oligodendroglioma have chromosome 1 and 19 PQ SPLIT! No Whole chromosome losses!!!!
TCGA_Astrocytoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                            Sample %in% TCGA_IDHMut & 
                            #`1p` != -1 & 
                            `19q` != -1) # 248



TCGA_Patient_Aneu.Split_Brain<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split_Brain$Subtype<- "IDH-WT Glioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Glioblastoma$PATIENT_ID] <- "Glioblastoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Oligodendroglioma$PATIENT_ID] <- "Oligodendroglioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Astrocytoma$PATIENT_ID] <- "Astrocytoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_IDHWT_Glioma$PATIENT_ID] <- "IDH-WT Glioma"
table(TCGA_Patient_Aneu.Split_Brain$Subtype)
#       Astrocytoma      Glioblastoma     IDH-WT Glioma Oligodendroglioma 
#.              225               566               128               154

TCGA_Patient_Aneu.Split_Brain$IDH<- "WT"
TCGA_Patient_Aneu.Split_Brain$IDH[TCGA_Patient_Aneu.Split_Brain$Sample %in% TCGA_IDHMut] <- "Mutant"



# Hazard ratio per chromosome: BRAIN ONLY
listofChromosomes<- c("chrm1Split" , "chrm2Split", "chrm3Split", "chrm4Split","chrm5Split" ,
                      "chrm6Split", "chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split" , 
                      "chrm11Split" ,"chrm12Split","chrm16Split" ,"chrm17Split", "chrm18Split" , 
                      "chrm19Split" ,"chrm20Split" )

Hazard.PerChrm.TCGA.Brain<- data.frame(Hazard.Split= numeric(), 
                                       Hazard.Whole= numeric(), 
                                       p.Split= numeric(), 
                                       p.Whole= numeric())
for (i in listofChromosomes){
  Cox_MSK <-  tryCatch({
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~ TCGA_Patient_Aneu.Split_Brain[,i] + 
             TP53 + Age2 + indelHigh + MSI + Subtype, # No stage data for these tumors
           data = TCGA_Patient_Aneu.Split_Brain)
  }, error = function(e) {
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~ TCGA_Patient_Aneu.Split_Brain[,i] + TP53 + Age2 + Subtype,
           data = TCGA_Patient_Aneu.Split_Brain ) # If error, run again without stage as variable. not all tissue types have multipel stages
  })
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.TCGA.Brain<- rbind(Hazard.PerChrm.TCGA.Brain, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.TCGA.Brain$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)



Hazard.PerChrm.TCGA.Brain$p.Split.adj<- p.adjust(Hazard.PerChrm.TCGA.Brain$p.Split, method = "BH")
Hazard.PerChrm.TCGA.Brain$p.MAWC.adj<- p.adjust(Hazard.PerChrm.TCGA.Brain$p.Whole, method = "BH")

pdf("Fig5F.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.PerChrm.TCGA.Brain, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.TCGA.Brain, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.TCGA.Brain, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.TCGA.Brain, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.4,2)+
  #ylim(0.4,2)+
  scale_x_log10(limits = c(0.4, 2.2))+ 
  scale_y_log10(limits = c(0.4, 2.2))+ 
  xlab("Hazard ratio of pq split")+
  ylab("Hazard ratio of MAWC")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.PerChrm.Split.Whole.TCGA_stage_Brain_Subtype.pdf
# Sup. Figure 5F

write.csv(Hazard.PerChrm.TCGA.Brain, "Hazard.PerChrm.TCGA.Brain_Stage.csv")
#Hazard.PerChrm.TCGA.Brain


coxph( Surv(OS_MONTHS, OS_CENSOR) ~ TCGA_Patient_Aneu.Split_Brain$chrm10Split + 
         TP53 + Age2 + indelHigh + MSI + Subtype, # No stage data for these tumors
       data = TCGA_Patient_Aneu.Split_Brain)
#                                                                    coef exp(coef)  se(coef)      z        p
# TCGA_Patient_Aneu.Split_Brain$chrm10Splitpq split             0.439934  1.552605  0.238487  1.845   0.0651
# TCGA_Patient_Aneu.Split_Brain$chrm10SplitWhole Chrm Aneuploid  0.458353  1.581467  0.224426  2.042   0.0411



# Hazard ratio per chromosome: NO BRAIN 
Hazard.PerChrm.TCGA.NoBrain<- data.frame(Hazard.Split= numeric(), 
                                         Hazard.Whole= numeric(), 
                                         p.Split= numeric(), 
                                         p.Whole= numeric())
for (i in listofChromosomes){
  Cox_MSK <- tryCatch({
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~ subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma"))[,i] + TP53 + Age2 + Stage + indelHigh + MSI + CANCER_TYPE,
           data = subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma")) )
  }, error = function(e) {
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~ subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma"))[,i] + TP53 + Age2 + CANCER_TYPE,
           data = subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma")) ) # If error, run again without stage as variable. not all tissue types have multipel stages
  })
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.TCGA.NoBrain<- rbind(Hazard.PerChrm.TCGA.NoBrain, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.TCGA.NoBrain$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)


Hazard.PerChrm.TCGA.NoBrain$p.Split.adj<- p.adjust(Hazard.PerChrm.TCGA.NoBrain$p.Split, method = "BH")
Hazard.PerChrm.TCGA.NoBrain$p.MAWC.adj<- p.adjust(Hazard.PerChrm.TCGA.NoBrain$p.Whole, method = "BH")

pdf("FigS5G.pdf", width = 5, height = 4)
plot(
ggplot(Hazard.PerChrm.TCGA.NoBrain, aes(x=Hazard.Split, y=Hazard.Whole)) +
  geom_hline(yintercept = 1, color ="black")+
  geom_vline(xintercept = 1, color ="black")+  
  geom_point()+
  geom_point(data= subset(Hazard.PerChrm.TCGA.NoBrain, p.Split.adj< (0.05) ), color = "#00BFC4")+
  geom_point(data= subset(Hazard.PerChrm.TCGA.NoBrain, p.MAWC.adj< (0.05) ), color = "#F8766D")+
  geom_point(data= subset(Hazard.PerChrm.TCGA.NoBrain, p.Split.adj< (0.05) & p.MAWC.adj< (0.05) ), color = "gold2")+
  #xlim(0.83,1.2)+
  #ylim(0.83,1.2)+
  scale_x_log10(limits = c(0.83,1.2))+ 
  scale_y_log10(limits = c(0.83,1.2))+ 
  #coord_cartesian(xlim = c(0.83,1.2), ylim=c(0.83,1.2))+
  xlab("Hazard ratio of pq split")+
  ylab("Hazard ratio of MAWC")+
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)
)
dev.off()
# plot.Hazard.PerChrm.Split.Whole.TCGA_NoBrain_indel.pdf
# Sup. Figure 5G

write.csv(Hazard.PerChrm.TCGA.NoBrain, "Hazard.PerChrm.TCGA.NoBrain_Stage.csv")




Hazard.PerChrm.TCGA.Brain_Control7.10<- data.frame(Hazard.Split= numeric(), 
                                                   Hazard.Whole= numeric(), 
                                                   p.Split= numeric(), 
                                                   p.Whole= numeric())
for (i in listofChromosomes){
  Cox_MSK <- tryCatch({
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~ subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))[,i] + 
             TP53 + Age2 + Stage +Chrm7 + Chrm10 + MSI + CANCER_TYPE,
           data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma")) )
  }, error = function(e) {
    coxph( Surv(OS_MONTHS, OS_CENSOR) ~ subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))[,i] + TP53 + Age2 +Chrm7 +Chrm10 + CANCER_TYPE,
           data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma")) ) # If error, run again without stage as variable. not all tissue types have multipel stages
  })
  coefs <- as.data.frame(summary(Cox_MSK)$coefficients) #coefficient, pvlaue, z score, etc. 
  ExpCoefSplit<- coefs$`exp(coef)`[1]
  ExpCoefWhole<- coefs$`exp(coef)`[2]
  pSplit<- coefs$`Pr(>|z|)`[1]
  pWhole<- coefs$`Pr(>|z|)`[2]
  
  Hazard.PerChrm.TCGA.Brain_Control7.10<- rbind(Hazard.PerChrm.TCGA.Brain_Control7.10, data.frame(
    Hazard.Split= ExpCoefSplit, 
    Hazard.Whole= ExpCoefWhole, 
    p.Split= pSplit,
    p.Whole= pWhole )) 
}
Hazard.PerChrm.TCGA.Brain_Control7.10$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
#Hazard.PerChrm.TCGA.Brain_Control7.10

write.csv(Hazard.PerChrm.TCGA.Brain_Control7.10, "Hazard.PerChrm.TCGA.Brain_Control7.10_Stage.csv")





#### MSK:  Identifying tissue types with longer pq split survival   (Fig 5A) ####


Survival.split.perTissue.MSK<- data.frame(Chromosome = numeric(), 
                                          Tissue_Type= character(), 
                                          Median.split.whole= numeric(), #survival months:  pq Split - whole
                                          rMean.split.whole = numeric(), #mean survival split - whole 
                                          pvalue.split.whole =numeric(), 
                                          
                                          Median.split.neutral= numeric(), #survival months: pq Split - Neutral
                                          rMean.split.neutral = numeric(), #survival months: pq Split - Neutral
                                          pvalue.split.neutral =numeric()
)

tissues<- unique(MSK_Pateint_Aneu.Split$`Cancer Type`)
Chrm<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)

z=0 # number for keeping track of chromosome numbers 
chrmsplitcollumns <- c("chrm1Split" ,"chrm2Split","chrm3Split","chrm4Split" ,"chrm5Split" ,
                       "chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split","chrm11Split" ,
                       "chrm12Split","chrm16Split","chrm17Split","chrm18Split" , "chrm19Split","chrm20Split" )

for (w in chrmsplitcollumns){ #column numbers for chrmXXSplit for chrm 1-20 in MSK dataset
  z=z+1
  
  for (i in 1:length(tissues)) {
    TissueType<- tissues[i]
    x<- table(subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType)[w])
    if(length(x)>2){
      if(x[2]>5 & x[3]>5 & x[1]>5){ # need a minimum of 5 patients per group to include tissue
        
        splitwholedata<- subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType & MSK_Pateint_Aneu.Split[,w] %in%  c("pq split", "Whole Chrm Aneuploid")) 
        
        pq.D<-survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitwholedata[,w], 
                       data = splitwholedata )
        pq.p<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ splitwholedata[,w], 
                         data = splitwholedata )
        
        splitNeutraldata<- subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType & 
                                    MSK_Pateint_Aneu.Split[,w] %in%  c("pq split", "Neutral")) 
        
        Whole.D<-survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitNeutraldata[,w],
                          data = splitNeutraldata)
        Whole.p<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitNeutraldata[,w], 
                            data = splitNeutraldata)
        
        Survival.split.perTissue.MSK<- rbind(Survival.split.perTissue.MSK, 
                                             data.frame(Chromosome = Chrm[z],
                                                        Tissue_Type= TissueType, 
                                                        
                                                        
                                                        Median.split.whole= as.numeric(summary(pq.D)$table[,"median"][1]-summary(pq.D)$table[,"median"][2]),  #split - whole
                                                        rmean.split.whole= as.numeric(summary(pq.D)$table[,"rmean"][1]-summary(pq.D)$table[,"rmean"][2]),  #split - whole
                                                        pvalue.split.whole =pq.p$pvalue, 
                                                        
                                                        Median.split.neutral = as.numeric(summary(Whole.D)$table[,"median"][2]-summary(Whole.D)$table[,"median"][1]), #split - neutral
                                                        rMean.split.neutral = as.numeric(summary(Whole.D)$table[,"rmean"][2]-summary(Whole.D)$table[,"rmean"][1]), #split - neutral
                                                        pvalue.split.neutral =Whole.p$pvalue
                                             ))
      }
    }
    
  }
}
# minimum of 5 patients with Neutral, pq Split and MAWC 

# add "NA" values back in as "-80" and "80", label those as NA in plot
for (i in 1:length(Survival.split.perTissue.MSK$Chromosome)){
  if(is.na(Survival.split.perTissue.MSK$Median.split.whole[i]) & Survival.split.perTissue.MSK$rmean.split.whole[i]<0 ) {
    Survival.split.perTissue.MSK$Median.split.whole[i]<- -70
  } else if(is.na(Survival.split.perTissue.MSK$Median.split.whole[i]) & Survival.split.perTissue.MSK$rmean.split.whole[i]>0 ) {
    Survival.split.perTissue.MSK$Median.split.whole[i]<- 70
  }  
}

# bonferroni correction for number of chromosomes
Survival.split.perTissue.MSK$p.adj<- Survival.split.perTissue.MSK$pvalue.split.whole*17

pdf("Fig5A.pdf", width = 6, height = 4)
plot(
ggplot((Survival.split.perTissue.MSK), 
       aes(x=Median.split.whole, y= -log2(pvalue.split.whole), color = as.factor(Chromosome)) )+
  geom_vline(xintercept = 0)+
  geom_point()+
  geom_vline(xintercept = -70, color= "grey50")+
  geom_vline(xintercept = 70, color= "grey50")+
  theme_classic()+
  geom_text(data= subset(Survival.split.perTissue.MSK, pvalue.split.whole< (0.05/17) & rmean.split.whole >0 ), 
            aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  geom_hline(yintercept = -log2(0.05/17), color= "black")+
  xlab("Mean difference in survival (months)\n  Split - Whole \n pq Split longer survival than whole ->")+
  ylab("-log2(pvalue)")
)
dev.off()
# plot.SurvivalDiff.pvalue.SplitWhole.AllChrm_Median_addedNA.pdf
# 6x4
# Figure 5A


ggplot((Survival.split.perTissue.MSK), 
       aes(x=Median.split.neutral, y= -log2(pvalue.split.neutral), color = as.factor(Chromosome)) )+
  geom_vline(xintercept = 0)+
  geom_point()+
  theme_classic()+
  geom_text(data= subset(Survival.split.perTissue.MSK, pvalue.split.neutral< (0.05/17) & Median.split.neutral >0 ), 
            aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  geom_hline(yintercept = -log2(0.05/17), color= "grey50")+
  xlab("Mean difference in survival (months)\n  Split - Neutral \n pq Split longer survival than whole ->")+
  ylab("-log2(pvalue)")
# plot.SurvivalDiff.pvalue.SplitNeutral.AllChrm_Median.pdf
# 6x4


write.csv(Survival.split.perTissue.MSK, file= "SurvivalDiff.splitWholeNeutral.perTissue.MSK.csv")



#### TCGA: Identifying tissue types with longer pq split survival   (Sup Fig 5A)####

Survival.split.perTissue.TCGA<- data.frame(Chromosome = numeric(), 
                                           Tissue_Type= character(), 
                                           Median.split.whole= numeric(), #survival months:  pq Split - whole
                                           rMean.split.whole = numeric(), #mean survival split - whole 
                                           pvalue.split.whole =numeric(), 
                                           
                                           Median.split.neutral= numeric(), #survival months: pq Split - Neutral
                                           rMean.split.neutral = numeric(), #survival months: pq Split - Neutral
                                           pvalue.split.neutral =numeric()
)

tissues<- unique(TCGA_Patient_Aneu.Split$CANCER_TYPE)
Chrm<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
z=0 #value for keeping track of chromosome number in for loop
chrmsplitcollumns <- c("chrm1Split" ,"chrm2Split","chrm3Split","chrm4Split" ,"chrm5Split" ,
                       "chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split","chrm11Split" ,
                       "chrm12Split","chrm16Split","chrm17Split","chrm18Split" , "chrm19Split","chrm20Split" )

for (w in chrmsplitcollumns ){ #last 16 collumns have chrmXXSplit for chrm 1-20 in TCGA dataset
  z=z+1
  
  for (i in 1:length(tissues)) {
    TissueType<- tissues[i]
    x<- table(subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType)[w])
    if(length(x)>2){
      if(x[2]>5 & x[3]>5 & x[1]>5){ # need a minimum of 5 patients per group to include tissue
        
        splitwholedata<- subset(TCGA_Patient_Aneu.Split, `CANCER_TYPE` == TissueType & TCGA_Patient_Aneu.Split[,w] %in%  c("pq split", "Whole Chrm Aneuploid")) 
        pq.D<-survfit( Surv(OS_MONTHS, OS_CENSOR=="1")~ splitwholedata[,w], 
                       data = splitwholedata )
        pq.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ splitwholedata[,w], 
                         data = splitwholedata )
        
        
        splitNeutraldata<- subset(TCGA_Patient_Aneu.Split, `CANCER_TYPE` == TissueType & TCGA_Patient_Aneu.Split[,w] %in%  c("pq split", "Neutral")) 
        Whole.D<- survfit( Surv(OS_MONTHS, OS_CENSOR=="1") ~ splitNeutraldata[,w],
                           data = splitNeutraldata)
        Whole.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1") ~ splitNeutraldata[,w], 
                            data = splitNeutraldata)
        
        
        Survival.split.perTissue.TCGA<- rbind(Survival.split.perTissue.TCGA, 
                                              data.frame(Chromosome = Chrm[z],
                                                         Tissue_Type= TissueType, 
                                                         Median.split.whole= as.numeric(summary(pq.D)$table[,"median"][1]-summary(pq.D)$table[,"median"][2]),  #split - whole
                                                         rmean.split.whole= as.numeric(summary(pq.D)$table[,"rmean"][1]-summary(pq.D)$table[,"rmean"][2]),  #split - whole
                                                         pvalue.split.whole =pq.p$pvalue, 
                                                         
                                                         Median.split.neutral = as.numeric(summary(Whole.D)$table[,"median"][2]-summary(Whole.D)$table[,"median"][1]), #split - neutral
                                                         rMean.split.neutral = as.numeric(summary(Whole.D)$table[,"rmean"][2]-summary(Whole.D)$table[,"rmean"][1]), #split - neutral
                                                         pvalue.split.neutral =Whole.p$pvalue
                                                         
                                                         
                                              ))
      }
    }
    
  }
}
# minimum of 5 patients with Neutral, pq Split and MAWC 



# add "NA" values back in as "-80" and "80", label those as NA in plot
for (i in 1:length(Survival.split.perTissue.TCGA$Chromosome)){
  if(is.na(Survival.split.perTissue.TCGA$Median.split.whole[i]) & Survival.split.perTissue.TCGA$rmean.split.whole[i]<0 ) {
    Survival.split.perTissue.TCGA$Median.split.whole[i]<- -150
  } else if(is.na(Survival.split.perTissue.TCGA$Median.split.whole[i]) & Survival.split.perTissue.TCGA$rmean.split.whole[i]>0 ) {
    Survival.split.perTissue.TCGA$Median.split.whole[i]<- 150
  }  
}

# bonferroni correction for number of chromosomes
Survival.split.perTissue.TCGA$p.adj<- Survival.split.perTissue.TCGA$pvalue.split.whole*17

pdf("FigS5A.pdf", width = 6, height = 4)
plot(
ggplot((Survival.split.perTissue.TCGA), 
       aes(x=Median.split.whole, y= -log2(pvalue.split.whole), color = as.factor(Chromosome)) )+
  geom_vline(xintercept = 0)+
  geom_point()+
  geom_vline(xintercept = -150, color= "grey50")+
  geom_vline(xintercept = 150, color= "grey50")+
  theme_classic()+
  geom_text(data= subset(Survival.split.perTissue.TCGA, pvalue.split.whole< (0.05/17) & Median.split.whole >0 ), 
            aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  geom_hline(yintercept = -log2(0.05/17), color= "black")+
  xlab("Median difference in survival (months)\n  Split - Whole \n pq Split longer survival than whole ->")+
  ylab("-log2(pvalue)")
)
dev.off()
# plot.SurvivalDiff.pvalue.SplitWhole.AllChrm_TCGA_Median_addedNA.pdf
# 6x4
# Sup. Figure 5A


write.csv(Survival.split.perTissue.TCGA, file= "SurvivalDiff.splitWholeNeutral.perTissue.TCGA.csv")



#### Plot MSK Survival per Low/High pq split & WCA: per tissue      (Figure 1E, 1F, 1G, Sup Fig 1A) #### 
## MSK 

MSK_Pateint_Aneu.Split<- merge(MSK_Aneu.Split, MSK_Info[, c(3,9,44,45)], 
                                by.x= "SAMPLE_ID", by.y= "Sample ID")

MSK_Pateint_Aneu.Split <- MSK_Pateint_Aneu.Split %>%
  separate(col = "Overall Survival Status", 
           into = c("OS_CENSOR", "Overall_Survival_Status"), sep = ":") 

# Plot high vs low splitting cells survival curve
MeanANSplit<- 0.5
MeanSplit<-  0.25
MeanWhole<-  0.25

# mean aneuploidy chromosome, of aneuploid only
MeanSplit<-  mean(subset( MSK_Pateint_Aneu.Split,Aneu.SplitChrm !=0 )$Aneu.SplitChrm) #2.982041
MeanWhole<-  mean(subset( MSK_Pateint_Aneu.Split, Aneu.WholeChrm != 0)$Aneu.WholeChrm) #2.549812


table(MSK_Pateint_Aneu.Split$WholeCategory)
#high MAWC (7+) low MAWC (1-2) med MAWC (3-6)        No MAWC 
#.     627           9835           5789           9524 

table(MSK_Pateint_Aneu.Split$SplitCategory) #25,775
# high pq split (7+) low pq split (1-2) mid pq split (3-6)        No pq split 
#. 1057               9325               8717               6676


# MSK  Survival High vs low pq splitting:
pdf("Fig1D.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = MSK_Pateint_Aneu.Split) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c(  "firebrick2",   "#2297E6", "gold2", "black" ))+
  scale_fill_manual(values=c( "firebrick2",   "#2297E6", "gold2", "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Split4way.pdf
# Figure 1E

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
         data = MSK_Pateint_Aneu.Split)
#                                    n events median 0.95LCL 0.95UCL
#SplitCategory=high pq split (7+) 1053    595   21.3    19.4    24.4
#SplitCategory=low pq split (1-2) 9283   3468   47.7    45.4    50.6
#SplitCategory=med pq split (3-6) 8670   4125   30.0    28.7    31.3
#SplitCategory=No pq split        6653   1980   64.1    57.7      NA

x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = MSK_Pateint_Aneu.Split)
x$pvalue
# 3 way: p= 1.420709e-119, 26.9, 42.5, 64.1



# MSK  Survival High vs whole chrm splitting:
pdf("Fig1E.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = MSK_Pateint_Aneu.Split) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Whole25.pdf
# Plot.MSK.Survival.All.Whole4way_low12.pdf
# Figure 1F

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
         data = MSK_Pateint_Aneu.Split)
#                                n events median 0.95LCL 0.95UCL
#WholeCategory=high MAWC (7+)  627    219   50.0    42.5      NA
#WholeCategory=low MAWC (1-2) 9784   4177   34.5    33.1    36.3
#WholeCategory=med MAWC (3-6) 5764   2433   36.1    34.2    38.9
#WholeCategory=No MAWC        9484   3339   51.2    49.4    54.4

x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = MSK_Pateint_Aneu.Split)
x$pvalue
# 3 way: 9.124353e-30, 39.6, 34.6, 51.2

# 0.25 cutoff: p-value = 0.2650639, difference = -1.6
# median WCA cutoff: p=4.45952e-10, difference= 8.9


# test pairs: bonferroni corrected MAWC
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, WholeCategory %in% c("No MAWC", "low MAWC (1-2)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, WholeCategory %in% c("low MAWC (1-2)", "med MAWC (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, WholeCategory %in% c("high MAWC (7+)", "med MAWC (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, WholeCategory %in% c("high MAWC (7+)", "No MAWC") ) )$pvalue*4
# high MAWC (7+) low MAWC (1-2) med MAWC (3-6)        No MAWC 
# No Low:  1.6777e-26
# Low Med: 1.760433
# Med High:  0.00210081
# High No: 3.16095


# test pairs pq split (bonferroni corrected for number of tests *4) 
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SplitCategory %in% c("low pq split (1-2)", "No pq split") ) )$pvalue *4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SplitCategory %in% c("low pq split (1-2)", "med pq split (3-6)") ) )$pvalue *4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SplitCategory %in% c("med pq split (3-6)", "high pq split (7+)") ) )$pvalue *4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SplitCategory %in% c("high pq split (7+)", "No pq split") ) )$pvalue *4
# No pq split  low pq split (1-2)  med pq split (3-6)  high pq split (7+) 
# No Low:   1.160655e-12
# Low Med:  1.466164e-44
# Med High: 5.390991e-07
# High No:  1.949656e-61




# Supplementary Figure 1A
whole.pq.MSK.melt<- melt(MSK_Pateint_Aneu.Split[,c("SAMPLE_ID", "Aneu.WholeChrm", "Aneu.SplitChrm")])
whole.pq.MSK.melt$value[whole.pq.MSK.melt$value > 10] <- 10
pdf("FigS1A.pdf", width = 5, height = 4)
plot(
ggplot(whole.pq.MSK.melt, aes(x=value, fill= variable))+
  geom_bar(position = "dodge")+
  xlab("Number of aneuploid chromosomes per tumor (MSK)")+
  theme_classic()
)
dev.off()
# plot.frequency.whole.split.MSK.pdf
# note! 10 means 10 or more!!
# Supplementary Figure 1A



# ratio of pqsplit to MAWC: 
table(subset(whole.pq.MSK.melt, variable== "Aneu.SplitChrm")$value)/table(subset(whole.pq.MSK.melt, variable== "Aneu.WholeChrm")$value)
#  0    1     2   3     4   5     6   7     8   9    10 
# 0.70 0.86 1.07 1.34 1.59 1.60 1.83 1.69 1.64 1.55 2.26 


## Plot survival by AAWC category: 
# MSK  Survival High vs whole chrm splitting:
pdf("Fig1F.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = MSK_Pateint_Aneu.Split) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "black",  "#2297E6", "gold2"))+
  scale_fill_manual(values=c("black", "#2297E6","gold2"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival:\n High vs low AAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.AAWC3way_low12.pdf
# Figure 1G
survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
         data = MSK_Pateint_Aneu.Split)
#                                   n events median 0.95LCL 0.95UCL
#AcroCategory=No Acro           11377   4146   48.4    45.7    50.8
#AcroCategory=Low Acro (1-2)    11542   4857   36.2    34.9    38.2
#AcroCategory=Medium Acro (3-5)  2740   1165   35.2    32.7    38.3


survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
              data = subset(MSK_Pateint_Aneu.Split, AcroCategory %in% c("No Acro", "Low Acro (1-2)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, AcroCategory %in% c("Low Acro (1-2)", "Medium Acro (3-5)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, AcroCategory %in% c("Medium Acro (3-5)", "No Acro") ) )$pvalue*3
#  "No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"
# no  to low: 2.291601e-18 * 3  = 6.874803e-18
# low to medium: NS
# no to medium: 9.094085e-09 * 3 = 2.728225e-08




### Survival per number of pq split: 
MSK.numpq<- survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Aneu.SplitChrm, 
                      data = MSK_Pateint_Aneu.Split )
#                     n events median 0.95LCL 0.95UCL

survival.MSK.pq<- data.frame(numpqsplit<- c(0,1,2,3,4,5,6,7,8,9,10,11,12,13), 
                              median<- as.numeric(summary(MSK.numpq)$table[,"median"]), 
                              bottom.95<- as.numeric(summary(MSK.numpq)$table[,"0.95LCL"]), 
                              top.95<- as.numeric(summary(MSK.numpq)$table[,"0.95UCL"])
)
colnames(survival.MSK.pq)<- c("numpqsplit", "median", "bottom.95", "top.95")
ggplot(survival.MSK.pq, aes(numpqsplit, median))+
  geom_col(position = position_dodge(0.8), width = 0.6) +
  geom_errorbar(aes(ymin = bottom.95, ymax = top.95, group = numpqsplit), 
                position = position_dodge(0.8), width = 0.2) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank()) +
  labs(x = "number of pq split chromosome", y = "Survival (months)")
# plot.survival.MSK.pernumpqSplit.pdf



### Survival per number of MAWC: 
MSK.MAWC<- survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Aneu.WholeChrm, 
                     data = MSK_Pateint_Aneu.Split )
#                     n events median 0.95LCL 0.95UCL

survival.MSK.MAWC<- data.frame(numpqsplit<- c(0,1,2,3,4,5,6,7,8,9,10,12,13), 
                             median<- as.numeric(summary(MSK.MAWC)$table[,"median"]), 
                             bottom.95<- as.numeric(summary(MSK.MAWC)$table[,"0.95LCL"]), 
                             top.95<- as.numeric(summary(MSK.MAWC)$table[,"0.95UCL"])
)
colnames(survival.MSK.MAWC)<- c("numpqsplit", "median", "bottom.95", "top.95")
ggplot(survival.MSK.MAWC, aes(numpqsplit, median))+
  geom_col(position = position_dodge(0.8), width = 0.6) +
  geom_errorbar(aes(ymin = bottom.95, ymax = top.95, group = numpqsplit), 
                position = position_dodge(0.8), width = 0.2) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank()) +
  labs(x = "number of pq split chromosome", y = "Survival (months)")
# plot.survival.MSK.pernumMAWC.pdf




   ##### MSK Survival per Low/High pq split: TP53WT / mut           (Sup Figure 2A) ####
## TP53-WT
MSK_TP53Mut
MSK_TP53WT
# MSK  Survival High vs low pq splitting:
pdf("FigS2A.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c(  "firebrick2",   "#2297E6", "gold2", "black" ))+
  scale_fill_manual(values=c( "firebrick2",   "#2297E6", "gold2", "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival TP53WT :\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Split4way_TP53WT.pdf
# Sup. Figure 2A

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT))

x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT))
x$pvalue



# MSK  Survival High vs whole chrm splitting:
pdf("FigS2A_2.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival TP53 WT:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Whole4way_TP53WT.pdf
# Sup. Figure 2A 

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT))

x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT))
x$pvalue


# test pairs
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & WholeCategory %in% c("No MAWC", "low MAWC (1-2)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & WholeCategory %in% c("low MAWC (1-2)", "med MAWC (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & WholeCategory %in% c("high MAWC (7+)", "med MAWC (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & WholeCategory %in% c("high MAWC (7+)", "No MAWC") ) )$pvalue*4
# high MAWC (7+) low MAWC (1) med MAWC (2-6)        No MAWC 
x$pvalue

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & SplitCategory %in% c("No pq split", "low pq split (1-2)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & SplitCategory %in% c("low pq split (1-2)", "med pq split (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & SplitCategory %in% c("high pq split (7+)", "med pq split (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & SplitCategory %in% c("high pq split (7+)", "No pq split") ) )$pvalue*4
# No pq split  low pq split (1-2)  mid pq split (3-6)  high pq split (7+) 
x$pvalue
# none to low: 7.618072e-09
# low to med: 1.214668e-24
# med to high: 0.140403



## Plot survival by AAWC category: 
# MSK  Survival High vs whole chrm splitting:
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "black",  "#2297E6", "gold2"))+
  scale_fill_manual(values=c("black", "#2297E6","gold2"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival TP53 WT:\n High vs low AAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.All.AAWC3way_TP53WT.pdf

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT))

x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & AcroCategory %in% c("Low Acro (1-2)", "No Acro") ) )
x$pvalue
#no to low: p= 2.57524e-12
# low to medium: p = NS






## TP53-mutant ONLY
MSK_TP53Mut

# MSK  Survival High vs low pq splitting:
pdf("FigS2A_3.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c(  "firebrick2",   "#2297E6", "gold2", "black" ))+
  scale_fill_manual(values=c( "firebrick2",   "#2297E6", "gold2", "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival TP53-Mut :\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Split4way_TP53mut.pdf
# Sup Figure 2A

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut))

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut & SplitCategory %in% c("low pq split (1-2)", "No pq split") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut & SplitCategory %in% c("low pq split (1-2)", "med pq split (3-6)") ) )$pvalue*4
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut & SplitCategory %in% c("med pq split (3-6)", "high pq split (7+)") ) )$pvalue*4
# No pq split  low pq split (1-2)  mid pq split (3-6)  high pq split (7+) 
x$pvalue



# MSK  Survival High vs whole chrm splitting:
pdf("FigS2A_TP53Mut.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival TP53-Mut:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Whole4way_TP53mut.pdf
# Sup Figure 2A

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut))

# test pairs
x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut & WholeCategory %in% c("high MAWC (7+)", "med MAWC (3-6)") ) )
# high MAWC (7+) low MAWC (1) med MAWC (2-6)        No MAWC 
x$pvalue


## Plot survival by AAWC category: 
# MSK  Survival High vs whole chrm splitting:
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "black",  "#2297E6", "gold2"))+
  scale_fill_manual(values=c("black", "#2297E6","gold2"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival TP53-mut:\n High vs low AAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.All.AAWC3way_TP53mut.pdf

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut))

x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut & AcroCategory %in% c("Low Acro (1-2)", "Medium Acro (3-5)") ) )
x$pvalue
#no to low: p= NS
# low to medium: p = 0.0485309





   ##### MSK Survival per Low/High pq split: Metastatic / Primary   (Figure 2I) ####

Metastatic<- subset(MSK_Info,`Sample Type` == "Metastasis")$`Sample ID`

# MSK  Survival High vs low pq splitting:
pdf("FigS2B_met.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c(  "firebrick2",   "#2297E6", "gold2", "black" ))+
  scale_fill_manual(values=c( "firebrick2",   "#2297E6", "gold2", "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK Metastatasis :\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Split4way_Metastatic.pdf
# Sup. Figure 2B
survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic))

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic &  SplitCategory %in% c("No pq split", "low pq split (1-2)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic &  SplitCategory %in% c("low pq split (1-2)", "med pq split (3-6)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic &  SplitCategory %in% c("high pq split (7+)", "med pq split (3-6)") ) )$pvalue*3
# No pq split  low pq split (1-2)  mid pq split (3-6)  high pq split (7+) 
x$pvalue
# none to low: 0.001258515
# low to mid: 7.978482e-12
# mid to high: 0.001009909




# MSK  Survival High vs whole chrm splitting:
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival Metastatic:\n High vs low MAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.All.Whole4way_Metastatic.pdf

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic))
# test pairs
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic & WholeCategory %in% c("No MAWC", "low MAWC (1-2)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic & WholeCategory %in% c("low MAWC (1-2)", "med MAWC (3-6)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic & WholeCategory %in% c("high MAWC (7+)", "med MAWC (3-6)") ) )$pvalue*3
# high MAWC (7+) low MAWC (1) med MAWC (2-6)        No MAWC 
# none to low: 0.009229436
# low to mid: 0.5764088
# mid to high: 0.07484367


## Plot survival by AAWC category: 
# MSK  Survival High vs whole chrm splitting:
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "black",  "#2297E6", "gold2"))+
  scale_fill_manual(values=c("black", "#2297E6","gold2"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival Metastatic:\n High vs low AAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.All.AAWC3way_Metastatic.pdf

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic))

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic & AcroCategory %in% c("Low Acro (1-2)", "No Acro") ) )$pvalue*2
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Metastatic & AcroCategory %in% c("Low Acro (1-2)", "Medium Acro (3-5)") ) )$pvalue*2

#no to low: p= 0.0009957615
# low to medium: p = 1.386124






### Primary Patients only: 

Primary<- subset(MSK_Info, `Sample Type` == "Primary")$`Sample ID`

# MSK  Survival High vs low pq splitting:
pdf("FigS2B_Primary.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c(  "firebrick2",   "#2297E6", "gold2", "black" ))+
  scale_fill_manual(values=c( "firebrick2",   "#2297E6", "gold2", "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK Primary tumor:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.All.Split4way_Primary.pdf
# Sup.Figure 2B
survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary))

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary &  SplitCategory %in% c("No pq split", "low pq split (1-2)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary &  SplitCategory %in% c("low pq split (1-2)", "med pq split (3-6)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary &  SplitCategory %in% c("high pq split (7+)", "med pq split (3-6)") ) )$pvalue*3
# No pq split  low pq split (1-2)  mid pq split (3-6)  high pq split (7+) 

# none to low: 1.068149e-05
# low to med: 4.255277e-22
# med to high: 0.05011971


# MSK  Survival High vs whole chrm splitting:
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival Primary:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.All.Whole4way_Primary.pdf

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary))

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary &  WholeCategory %in% c("No MAWC", "low MAWC (1-2)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary &  WholeCategory %in% c("low MAWC (1-2)", "med MAWC (3-6)") ) )$pvalue*3
survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary &  WholeCategory %in% c("high MAWC (7+)", "med MAWC (3-6)") ) )$pvalue*3
# p= 2.271969e-06
# p= NS
# p= NS





## Plot survival by AAWC category: 
# MSK  Survival High vs whole chrm splitting:
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary)) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "black",  "#2297E6", "gold2"))+
  scale_fill_manual(values=c("black", "#2297E6","gold2"))+
  add_confidence_interval() +
  labs(
    title = "MSK survival Primary:\n High vs low AAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.All.AAWC3way_Primary.pdf

survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
         data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary))

survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ AcroCategory, 
              data = subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Primary & AcroCategory %in% c("Low Acro (1-2)", "No Acro") ) )

#no to low: p= 
# low to medium: p = 





   ##### MSK Survival per tissue type                               (Figure 3B, 3C, 3E) ####
# MSK_Hazard  (See aboveHazard ratio (Cox model): MSK)


# Plot change in survival of high whole or split chromosome per tissue type: 
Survival.Tissue.MSK<- data.frame(Tissue_Type= character(), 
                                  Survival.HighpqSplit= numeric(), #survival months: Low pq Split - High
                                  pvalue.HighpqSplit =numeric(), 
                                  
                                  Survival.HighWholeChrm= numeric(), #survival months: Low Whole chrm - High
                                  pvalue.HighWholeChrm =numeric()
                                  
                                  #Survival.Highpssplit.Whole= numeric(), # survival months: 
                                  #pvalue.Highpssplit.Whole =numeric()
)

tissues<- unique(MSK_Pateint_Aneu.Split$`Cancer Type`)

for (i in 1:length(tissues)) {
  TissueType<- tissues[i]
  pq.D<-survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ 
                   #PercentSplit> MeanSplit, # more than 25% of ALL chromosome arms are pq splits
                   Aneu.SplitChrm> 2, 
                   data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType))
  pq.p<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ 
                  #PercentSplit> MeanSplit, 
                    Aneu.SplitChrm> 2, 
                  data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType))
  
  Whole.D<-survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ 
                      #PercentWhole> MeanWhole, # more than 25% of ALL chromosome arms are whole chrm gains
                      Aneu.WholeChrm > 2, 
                      data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType))
  Whole.p<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ 
                      #PercentWhole> MeanWhole, 
                      Aneu.WholeChrm > 2, 
                      data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType))
  
  #pqwhole.D<-survfit( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ 
  #                      PercentOnANSplit> MeanANSplit, # more than 50% of aneuploid chromosome arms are pq split
  #                      data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType))
  #pqwhole.p<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ 
  #                      PercentOnANSplit> MeanANSplit, 
  #                      data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == TissueType))
  
  Survival.Tissue.MSK<- rbind(Survival.Tissue.MSK, data.frame(Tissue_Type= TissueType, 
                                                                Survival.HighpqSplit= as.numeric(summary(pq.D)$table[,"median"][2]-summary(pq.D)$table[,"median"][1]),  
                                                                pvalue.HighpqSplit =pq.p$pvalue, 
                                                                
                                                                Survival.HighWholeChrm= as.numeric(summary(Whole.D)$table[,"median"][2]-summary(Whole.D)$table[,"median"][1]), 
                                                                pvalue.HighWholeChrm =Whole.p$pvalue 
                                                                
                                                                #Survival.Highpssplit.Whole= as.numeric(summary(pqwhole.D)$table[,"median"][2]-summary(pqwhole.D)$table[,"median"][1]), 
                                                                #pvalue.Highpssplit.Whole =pqwhole.p$pvalue
                                                                
  ))
  
}


# ARTIFICIALLY LABEL NA AS -80 OR 80 DIFFERNCE. WHEN ONE OR BOTH SUBSETS DONT REACH 50% DEAD and it is SIGNIFICANT
#Survival.Tissue.MSK$Survival.HighpqSplit
## >3split lower survival: 4 bladder, 10 germ, 13 gastro, 16 thyroid
## >2 split lower survival: Endometrial Cancer, Bladder Cancer, Germ Cell Tumor, Gastrointestinal Stromal Tumor, Thyroid Cancer
Survival.Tissue.MSK$Survival.HighpqSplit[c(2,4,13)] <- -40 # Set NA difference but significant changes

# bonferroni corrected
pdf("Fig3C.pdf", width = 5, height = 4)
plot(
ggplot(Survival.Tissue.MSK, aes(x=Survival.HighpqSplit, y= -log2(pvalue.HighpqSplit)) )+
  geom_point()+
  theme_classic()+
  geom_point(data= subset(Survival.Tissue.MSK, pvalue.HighpqSplit< (0.05/27)), color = "Red")+
  geom_vline(xintercept = 0)+
  ylim(0,120)+
  xlim(-45,20)+
  geom_text(aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  xlab("Difference in survival (months)\n High - Low pqSplit ")+
  ylab("-log2(pvalue)")
)
dev.off()
# plot.SurvivalDiff.pvalue.Highpqsplit.PerTissue_MSK_GT2.pdf
# red= bonferroni corrected
# Figure 3C


Survival.Tissue.MSK$Survival.HighWholeChrm[c(4)] <- -40 # Set NA difference but significant changes

pdf("Fig3E.pdf", width = 5, height = 4)
plot(
ggplot(Survival.Tissue.MSK, aes(x=Survival.HighWholeChrm, y= -log2(pvalue.HighWholeChrm)) )+
  geom_point()+
  theme_classic()+
  geom_point(data= subset(Survival.Tissue.MSK, pvalue.HighWholeChrm< (0.05/27)), color = "Red")+ # divide by 27 for bonferroni correction
  geom_vline(xintercept = 0)+
  ylim(0,120)+
  xlim(-45,20)+
  geom_text(aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  xlab("Difference in survival (months)\n High - Low MAWC")+
  ylab("-log2(pvalue)")
)
dev.off()
# plot.SurvivalDiff.pvalue.HighMAWC.PerTissue_MSK_GT2.pdf
# Red= bonferroni corrected
# Figure 3E




# >3split lower survival: 4 bladder, 10 germ, 13 gastro, 16 thyroid
### >2 split lower survival: Endometrial Cancer, Bladder Cancer, Germ Cell Tumor, Gastrointestinal Stromal Tumor, Thyroid Cancer
pdf("Fig3B_Endometrial.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.SplitChrm> 2,
         data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Endometrial Cancer" ) ) %>%
  ggsurvfit() +
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  add_confidence_interval() +
  ylim(0,1)+
  labs(
    title = "MSK survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# plot.Survival.HighPQSplit.Endometrial_MSK_GT2.pdf
x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.SplitChrm> 2,
              data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Endometrial Cancer"))

x$pvalue

MSK_Hazard$HighSplit<- MSK_Hazard$Aneu.SplitChrm>2


# Breast cancer MSK high low
pdf("Fig3B_BRCA.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.SplitChrm> 2,
          data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Breast Cancer" ) ) %>%
  ggsurvfit() +
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  add_confidence_interval() +
  ylim(0,1)+
  labs(
    title = "MSK survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# plot.Survival.HighPQSplit.Breast_MSK_GT2.pdf
x<- survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.SplitChrm> 2,
              data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Breast Cancer"))
x$pvalue



# Kidney 
pdf("Fig3B_Renal.pdf", width = 5, height = 4)
plot(
survfit2( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.SplitChrm> 2,
          data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Renal Cell Carcinoma" ) ) %>%
  ggsurvfit() +
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  add_confidence_interval() +
  ylim(0,1)+
  labs(
    title = "MSK survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# plot.Survival.HighPQSplit.Kidney_MSK_GT2.pdf
x<-survdiff( Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.SplitChrm> 2,
              data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Renal Cell Carcinoma"))
x$pvalue





# does high whole chrm aneuploidy predict survival? 
# Germ Cell Tumor low WCA has lower survival
Survival.Tissue.MSK$Survival.HighWholeChrm[c(4)] <- -40
ggplot(Survival.Tissue.MSK, aes(x=Survival.HighWholeChrm, y= -log2(pvalue.HighWholeChrm)) )+
  geom_point()+
  theme_classic()+
  geom_point(data= subset(Survival.Tissue.MSK, pvalue.HighWholeChrm< (0.05/27) ), color = "Red")+
  geom_vline(xintercept = 0)+
  ylim(0,120)+
  xlim(-45,20)+
  geom_text(aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  xlab("Difference in survival (months) \n High - Low Whole Chrm aneuploidy")+
  ylab("-log2(pvalue)")
# plot.SurvivalDiff.pvalue.HighWCA.PerTissue_MSK_GT2.pdf
# bonferroni corrected! 


# high aneu lower survival: 4 bladder, prostate 17
# germ cell higher survival 
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1")  ~ Aneu.WholeChrm> 2,
         data = subset(MSK_Pateint_Aneu.Split, `Cancer Type` == "Bladder Cancer")) %>% 
  ggsurvfit() +
  add_confidence_interval() +  
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  ylim(0,1)+
  labs(
    title = "MSK survival:\n High vs low WCA", 
    x = "Months",
    y = "Survival probability"
  ) 
# plot.Survival.HighWCA.Bladder.pdf
x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.WholeChrm> 3,
              data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Bladder Cancer"))
x$pvalue




## total aneuploidy vs pqsplit/mawc ratio 
MSK.Split.PerType$splitMAWCratio<- MSK.Split.PerType$split.total/MSK.Split.PerType$whole.total
MSK.Split.PerType$Aneu.total<- MSK.Split.PerType$split.total + MSK.Split.PerType$whole.total
cor.test(MSK.Split.PerType$Aneu.total, MSK.Split.PerType$splitMAWCratio)
# p  = 0.07629
# cor= 0.346869
cor.test(MSK.Split.PerType$split.total, MSK.Split.PerType$splitMAWCratio)
# p  = 7.603e-06
# cor= 0.7470004
cor.test(MSK.Split.PerType$whole.total, MSK.Split.PerType$splitMAWCratio)
# p  = 0.02454
# cor= -0.4316976



## pq split survival effect vs pqsplit/mawc ratio 
MSK.Split.PerType$splitMAWCratio<- MSK.Split.PerType$split.total/MSK.Split.PerType$whole.total

Survival.Tissue.MSK<- merge(Survival.Tissue.MSK, MSK.Split.PerType[c("OncotreeLineage.Subtype", "splitMAWCratio")], by.x="Tissue_Type", by.y="OncotreeLineage.Subtype" )
ggplot(Survival.Tissue.MSK, aes(x=Survival.HighpqSplit, y= splitMAWCratio) )+
  geom_point()+
  theme_classic()+
  geom_smooth(method="lm")+
  xlab("Difference in survival (months) \n High - Low Whole Chrm aneuploidy")+
  ylab("Ratio: pq split:MAWC")
# plot.SurvivalDiff.ratio.PerTissue_MSK.pdf

cor.test(Survival.Tissue.MSK$Survival.HighpqSplit, Survival.Tissue.MSK$splitMAWCratio)
# p  = 0.152 NS
# cor= 0.308

cor.test(Survival.Tissue.MSK$Survival.HighWholeChrm, Survival.Tissue.MSK$splitMAWCratio)
# p  = 0.745 NS
# cor= -0.0799206


   ##### MSK Survival for split vs neutral vs whole aneuploid: per chromosomes (Figure 4A-C)  #####

# Plot high vs low splitting cells survival curve: chrm 1

chrms <- c(1:12, 16:20)   # same chromosomes as your original (13-15 skipped)
chrm_cols <- paste0("Chrm", chrms)

code_map <- c("00"   = "Neutral",
              "11"   = "Whole Chrm Aneuploid",
              "-1-1" = "Whole Chrm Aneuploid",
              "10"   = "pq split",
              "-10"  = "pq split",
              "01"   = "pq split",
              "0-1"  = "pq split",
              "1-1"  = "pq split",
              "-11"  = "pq split")

recode_chrm <- function(x) unname(code_map[as.character(x)])

split_cols <- lapply(MSK_Pateint_Aneu.Split[, chrm_cols], recode_chrm)
names(split_cols) <- paste0("chrm", chrms, "Split")

MSK_Pateint_Aneu.Split[names(split_cols)] <- split_cols


# pqSplit= "#00BFC4", MAWC="#F8766D" 
# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Pateint_Aneu.Split) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.SplitChrm16.pdf

survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, data = MSK_Pateint_Aneu.Split)

splitvWhole<- subset(MSK_Pateint_Aneu.Split, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(MSK_Pateint_Aneu.Split, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, data = splitvWhole)$pvalue
# p = NS 

pdf("Fig4C_chrm4.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm4Split, 
         data = MSK_Pateint_Aneu.Split) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 4 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm4.pdf
splitvWhole<- subset(MSK_Pateint_Aneu.Split, chrm4Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm4Split, data = splitvWhole)$pvalue
# p = 0.002607316 
splitvWhole<- subset(MSK_Pateint_Aneu.Split, chrm4Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm4Split, data = splitvWhole)$pvalue
# p = 4.604975e-26 


pdf("Fig4C_chrm18.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm18Split, 
         data = MSK_Pateint_Aneu.Split) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 18 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm18.pdf
splitvWhole<- subset(MSK_Pateint_Aneu.Split, chrm18Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm18Split, data = splitvWhole)$pvalue
# p = 7.031248e-25 
splitvWhole<- subset(MSK_Pateint_Aneu.Split, chrm18Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm18Split, data = splitvWhole)$pvalue
# p = 1.656063e-41 



Survival.WholeSplit.Chrm.MSK<- data.frame(Difference.pqSplit.Whole= as.numeric(), 
                                      p.value.pqSplit.Whole = as.numeric(), 
                                      Difference.pqSplit.Neutral= as.numeric(), 
                                      p.value.pqSplit.Neutral = as.numeric()
)
# Summarize survival difference and p value for pq split, whole and neutral chromosomes, per chromosome
for (i in 76:92){ 
  splitvWhole<- subset(MSK_Pateint_Aneu.Split, 
                       MSK_Pateint_Aneu.Split[,i] %in% c("pq split", "Whole Chrm Aneuploid")) 
  splitvNeutral<- subset(MSK_Pateint_Aneu.Split, 
                         MSK_Pateint_Aneu.Split[,i] %in% c("pq split", "Neutral")) 
  SW.pvalue<- survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitvWhole[,i], 
                       data = splitvWhole)$pvalue
  SN.pvalue<- survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitvNeutral[,i], 
                       data = splitvNeutral)$pvalue
  
  SW.Dif <- survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitvWhole[,i],
                    data = splitvWhole)
  SN.Dif <- survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ splitvNeutral[,i],
                    data = splitvNeutral)
  
  Survival.WholeSplit.Chrm.MSK<- rbind(Survival.WholeSplit.Chrm.MSK, data.frame(
    Difference.pqSplit.Whole= summary(SW.Dif)$table[, "median"][1]-summary(SW.Dif)$table[, "median"][2], #  pq split - Whole chrm median survival
    p.value.pqSplit.Whole = SW.pvalue, 
    Difference.pqSplit.Neutral= summary(SN.Dif)$table[, "median"][2]-summary(SN.Dif)$table[, "median"][1], #pqSplit - Neutral median survival
    p.value.pqSplit.Neutral = SN.pvalue ))
}

Survival.WholeSplit.Chrm.MSK$Chromosome<- c(1,2,3, 4,5,6, 7,8,9, 10,11,12, 16,17,18, 19,20)

pdf("Fig4B.pdf", width = 5, height = 4)
plot(
ggplot(Survival.WholeSplit.Chrm.MSK, aes(x= Difference.pqSplit.Whole, y= -log2(p.value.pqSplit.Whole))) +
  geom_point()+
  geom_point(data= subset(Survival.WholeSplit.Chrm.MSK, p.value.pqSplit.Whole*17 < 0.05), color = "red")+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Whole aneuploid", 
        y = "log2(p-value)",
        title = "Difference in survival of pq split vs Whole, per chromosome")
)
dev.off()
# 4x4
# plot.MSK.Survival.split.Whole.pvalue_PerChrm.pdf
# Figure 4B

pdf("Fig4A.pdf", width = 5, height = 4)
plot(
ggplot(Survival.WholeSplit.Chrm.MSK, aes(x= Difference.pqSplit.Neutral, y= -log2(p.value.pqSplit.Neutral))) +
  geom_point()+
  geom_point(data= subset(Survival.WholeSplit.Chrm.MSK, Difference.pqSplit.Neutral*17 < 0.05), color = "red")+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival of pq split vs Neutral, per chromosome")
)
dev.off()
# 4x4
# plot.MSK.Survival.split.Neutral.pvalue_PerChrm.pdf
# Figure 4A


write.csv(Survival.WholeSplit.Chrm.MSK, "MSK.Survival.WholeSplit.SplitNeutral.PerChrm.csv")




   ##### MSK Survival per chromosome (TP53 WT vs Mut)               (Sup Figure 4E) #####

WTData.MSK<- subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53WT & ! `Cancer Type` %in% c("Breast Cancer"))

MutData.MSK<- subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% MSK_TP53Mut  & ! `Cancer Type` %in% c("Breast Cancer"))

chrmsplitcollumns <- c("chrm1Split","chrm2Split","chrm3Split","chrm4Split" ,"chrm5Split" ,
                       "chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split","chrm11Split" ,
                       "chrm12Split","chrm16Split","chrm17Split","chrm18Split", "chrm19Split","chrm20Split" )

MSK.SurvDiff.split.MAWC.TP53<- data.frame(TP53WT.pqMAWC.Diff<- numeric(), 
                                           TP53WT.pqNeutral.Diff<- numeric(), 
                                           TP53WT.P <- numeric(), 
                                           TP53Mut.pqMAWC.Diff<- numeric(), 
                                           TP53Mut.pqNeutral.Diff<- numeric(), 
                                           TP53Mut.P <- numeric() )

for ( i in chrmsplitcollumns){
  WTsurv<- survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ WTData.MSK[,i], data = WTData.MSK )
  WT.p <- survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ WTData.MSK[,i], data = WTData.MSK)$pvalue
  Mutsurv<- survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ MutData.MSK[,i], data = MutData.MSK)
  Mut.p <- survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ MutData.MSK[,i], data = MutData.MSK)$pvalue
  
  MSK.SurvDiff.split.MAWC.TP53<- rbind(MSK.SurvDiff.split.MAWC.TP53, 
                                        data.frame(TP53WT.pqMAWC.Diff<- tryCatch({
                                          as.numeric(summary(WTsurv)$table[,"median"][2]-summary(WTsurv)$table[,"median"][3]) #pq split - MAWC 
                                        }, error = function(e) {
                                          return(NA) # Returns NA if an error occurs
                                        }),
                                        TP53WT.pqNeutral.Diff<- tryCatch({
                                          as.numeric(summary(WTsurv)$table[,"median"][2]-summary(WTsurv)$table[,"median"][1]) #pq split - MAWC 
                                        }, error = function(e) {
                                          return(NA) # Returns NA if an error occurs
                                        }),
                                        TP53WT.P<- WT.p,
                                        TP53Mut.pqMAWC.Diff<- as.numeric(summary(Mutsurv)$table[,"median"][2]-summary(Mutsurv)$table[,"median"][3]),
                                        TP53Mut.pqNeutral.Diff<- as.numeric(summary(Mutsurv)$table[,"median"][2]-summary(Mutsurv)$table[,"median"][1]),
                                        TP53Mut.P<- Mut.p
                                        )) #pq split - MAWC
}


MSK.SurvDiff.split.MAWC.TP53$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(MSK.SurvDiff.split.MAWC.TP53)<- c("TP53WT.pqMAWC.Diff", "TP53WT.pqNeutral.Diff", "TP53WT.P", "TP53Mut.pqMAWC.Diff", "TP53Mut.pqNeutral.Diff", "TP53Mut.P", "Chromosome")

MSK.SurvDiff.split.MAWC.TP53.2<- melt(MSK.SurvDiff.split.MAWC.TP53[,c(1,4)])
MSK.SurvDiff.split.MAWC.TP53.2$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20, 1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)

pdf("FigS4E_MSK.pdf", width = 5, height = 4)
plot(
ggplot(MSK.SurvDiff.split.MAWC.TP53.2, aes(x=factor(Chromosome), y=value, color= variable))+
  geom_hline(yintercept=0)+ 
  geom_point(size=2)+
  scale_color_manual(values=c( "red2", "black"))+
  labs( x = "Chromosome", 
        y = "Difference in median survival\n pq split - MAWC")+
  theme_classic()
)
dev.off()
# 4x8
# plot.TCGA.SurvDiff.TP53.pqSplitMAWC_MSK.pdf


write.csv(MSK.SurvDiff.split.MAWC.TP53.2, "MSK.SurvivalDiff.SplitvsMAWC.TP53.csv")




   ##### MSK: Chromosome 16 in Breast cancer:                       (Figure 5B, 5E) ####
BRCADuctal<- subset(MSK_Info,`Cancer Type Detailed` %in% c("Breast Invasive Ductal Carcinoma"))$`Sample ID`

MSK_Pateint_Aneu.Split.BRCA<- subset(MSK_Pateint_Aneu.Split,  `Cancer Type` %in% c("Breast Cancer"))
MSK_Pateint_Aneu.Split.OV<- subset(MSK_Pateint_Aneu.Split,  `Cancer Type` %in% c("Ovarian Cancer"))
MSK_Pateint_Aneu.Split.HB<- subset(MSK_Pateint_Aneu.Split,  `Cancer Type` %in% c("Hepatobiliary Cancer"))
# MSK_Pateint_Aneu.Split.NSCLC<- subset(MSK_Pateint_Aneu.Split,  `Cancer Type` %in% c("Non-Small Cell Lung Cancer"))
MSK_Pateint_Aneu.Split.Other<- subset(MSK_Pateint_Aneu.Split, ! `Cancer Type` %in% c("Breast Cancer"))


# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("Fig5C_BRCA.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Pateint_Aneu.Split.BRCA) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "BRCA:\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
# Plot.MSK.Survival.SplitChrm16_BRCA.pdf
# Figure 5B
survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
        data = MSK_Pateint_Aneu.Split.BRCA)

splitvWhole<- subset(MSK_Pateint_Aneu.Split.BRCA, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 8.248331e-07 
splitvWhole<- subset(MSK_Pateint_Aneu.Split.BRCA, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 0.001160163 



# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("Fig5C_16NoBRCA.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Pateint_Aneu.Split.Other) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "NO BRCA:\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm16_noBRCA.pdf
# Figure 5B
survfit(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
        data = MSK_Pateint_Aneu.Split.Other)

splitvWhole<- subset(MSK_Pateint_Aneu.Split.Other, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(MSK_Pateint_Aneu.Split.Other, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 1.955548e-07 



table(subset(MSK_Pateint_Aneu.Split,  `Cancer Type` == "Breast Cancer")$chrm16Split)


# without Breast, hepatobiliary and ovarian, pq split is significantly more toxic! 
MSK_Pateint_Aneu.Split.Other3<- subset(MSK_Pateint_Aneu.Split, ! `Cancer Type` %in% c("Breast Cancer", "Ovarian Cancer", "Hepatobiliary Cancer"))
splitvWhole<- subset(MSK_Pateint_Aneu.Split.Other3, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 3.811692e-11 



### Breast Cancer Subtype: (Figure 5D) ##
table(subset(MSK_Info, `Cancer Type` %in% c("Breast Cancer"))$Subtype)

Breast.HRnHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR-HER2+"))$`Sample ID`
Breast.HRpHERn <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2-"))$`Sample ID`
Breast.HRpHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2+"))$`Sample ID`
Breast.TNBC <- subset(MSK_Info, Subtype  %in% c("Breast Ductal Triple Negative"))$`Sample ID`
Breast.Lobular <- subset(MSK_Info, Subtype  %in% c("Breast Lobular HR+"))$`Sample ID`

table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Breast.HRnHERp)$chrm16Split) # Neutral 76, split 22,  MAWC 17: 15% WC, 19.1% split
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Breast.HRpHERn)$chrm16Split) # Neutral 831, split 602,  MAWC 91: 6% WC, 39% split
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Breast.HRpHERp)$chrm16Split) # Neutral 165, split 71,  MAWC 20: 8% WC, 28% split
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Breast.TNBC)$chrm16Split)    # Neutral 248, split 66,  MAWC 27: 8% WC, 19.35% split
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% Breast.Lobular)$chrm16Split) # Neutral 132, split 225,  MAWC 16: 4% WC, 60% split

MSK_Breast.HRnHERp<- subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% Breast.HRnHERp) # pq split low survival, NS
MSK_Breast.HRpHERn<- subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% Breast.HRpHERn) # WC LOW SURVIVAL
MSK_Breast.HRpHERp<- subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% Breast.HRpHERp) #NS
MSK_Breast.TNBC<- subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% Breast.TNBC) #NS
MSK_Breast.Lobular<- subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% Breast.Lobular) #NS 


# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("Fig5E_HRpHERn.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Breast.HRpHERn ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "MSK BRCA HRpHERn :\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm16_BRCA.HRpHERn.pdf
# Figure 5E
splitvWhole<- subset(MSK_Breast.HRpHERn, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 4.929774e-08 
splitvWhole<- subset(MSK_Breast.HRpHERn, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 0.0009765158 




# Plot MSK Survival High vs low pq splitting: Subtype
pdf("Fig5E_HRnHERp.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Breast.HRnHERp ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "MSK BRCA HRnHERp :\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm16_BRCA.HRnHERp.pdf
# Figure 5E
splitvWhole<- subset(MSK_Breast.HRnHERp, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(MSK_Breast.HRnHERp, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 



# Plot MSK Survival High vs low pq splitting: Subtype
pdf("Fig5E_HRpHERp.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Breast.HRpHERp ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "MSK BRCA HRpHERp :\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm16_BRCA.HRpHERp.pdf
splitvWhole<- subset(MSK_Breast.HRpHERp, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(MSK_Breast.HRpHERp, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 



# Plot MSK Survival High vs low pq splitting: Subtype
pdf("Fig5E_TNBC.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Breast.TNBC ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "MSK BRCA TNBC :\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm16_BRCA.TN.pdf
splitvWhole<- subset(MSK_Breast.TNBC, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(MSK_Breast.TNBC, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 



# Plot MSK Survival High vs low pq splitting: Subtype
pdf("Fig5E_lobular.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = MSK_Breast.Lobular ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "MSK BRCA Lobular :\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.SplitChrm16_BRCA.Lobular.pdf
splitvWhole<- subset(MSK_Breast.Lobular, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(MSK_Breast.Lobular, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 


   ##### MSK: Chromosome 16 BRCA pq subtype subset                  (Figure 5H, info Figure 5D) #####
Breast.HRnHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR-HER2+"))$`Sample ID`
Breast.HRpHERn <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2-"))$`Sample ID`
Breast.HRpHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2+"))$`Sample ID`
Breast.TNBC    <- subset(MSK_Info, Subtype  %in% c("Breast Ductal Triple Negative"))$`Sample ID`
Breast.Lobular <- subset(MSK_Info, Subtype  %in% c("Breast Lobular HR+"))$`Sample ID`
Breast.allDuctal <- subset(MSK_Info,  Subtype  %in% c("Breast Ductal Triple Negative", "Breast Ductal HR+HER2+", "Breast Ductal HR+HER2-", "Breast Ductal HR-HER2+"))$`Sample ID`



MSK_Pateint_Aneu.Split2<-merge(MSK_Pateint_Aneu.Split, MSK_Info[,c(3, 35, 52)], by.x="SAMPLE_ID", by.y= "Sample ID")

#  MSK Survival: CHROMSOME SPECIFIC
#  Per pq SUBTYPE HR+ HER2-
pdf("Fig5H.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm16, 
         data = subset(MSK_Pateint_Aneu.Split, Chrm16 %in% c("00", "0-1", "10",  "1-1", "-1-1", "11") 
                       & SAMPLE_ID %in% c(Breast.HRpHERn) ) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("#F8766D", "skyblue3", "black","turquoise4","cyan2", "orange2" ))+
  scale_fill_manual(values=c("#F8766D", "skyblue3", "black","turquoise4","cyan2", "orange2"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 16: HR+ HER2- pq subtypes",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.MSK.Survival.Gain.SplitChrm16BRCA_HRpHERn_Lobularpq.pdf
# Figure 5H



# plot Lobular
#  Per pq SUBTYPE Lobular
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm16, 
         data = subset(MSK_Pateint_Aneu.Split, Chrm16 %in% c("00", "0-1", "10",  "1-1", "-1-1", "11") &
                       SAMPLE_ID %in% c(Breast.Lobular) ) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("#F8766D", "skyblue3", "black","turquoise4","cyan2", "orange2" ))+
  scale_fill_manual(values=c("#F8766D", "skyblue3", "black","turquoise4","cyan2", "orange2"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 16: lobular pq subtypes",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.Gain.SplitChrm16BRCA_Lobularpq.pdf
splitvWhole<- subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.Lobular) & 
                       Chrm16 %in% c("00", "-10")  )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm16, 
         data = splitvWhole)$pvalue





## Plot all Ductal 
#  MSK Survival: CHROMSOME SPECIFIC
#  Per pq SUBTYPE Ductal all
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm16, 
         data = subset(MSK_Pateint_Aneu.Split,  Chrm16 %in% c("00", "10", "-10",  "0-1",  "01", "1-1", "-1-1", "11") &
                        SAMPLE_ID %in% c(Breast.allDuctal) ) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  #scale_color_manual(values=c("#F8766D", "skyblue3", "black","seagreen4","cyan2", "red4" ))+
  #scale_fill_manual(values=c("#F8766D", "skyblue3", "black","seagreen4","cyan2", "red4"))+
  scale_color_manual(values=c("#F8766D", "skyblue3","seagreen2", "black","cyan2", "turquoise4","skyblue1", "orange2" ))+
  scale_fill_manual(values=c("#F8766D", "skyblue3","seagreen2", "black","cyan2", "turquoise4","skyblue1", "orange2"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 16: lobular pq subtypes",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.Gain.SplitChrm16BRCA_Ductal.pdf
splitvWhole<- subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.allDuctal) & 
                       Chrm16 %in% c("00", "1-1")  )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm16, 
         data = splitvWhole)$pvalue



survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm16, 
         data = subset(MSK_Pateint_Aneu.Split,  Chrm16 %in% c("00",  "0-1",  "1-1", "-1-1") &
                         SAMPLE_ID %in% c(Breast.allDuctal) ) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  #scale_color_manual(values=c("#F8766D", "skyblue3", "black","seagreen4","cyan2", "red4" ))+
  #scale_fill_manual(values=c("#F8766D", "skyblue3", "black","seagreen4","cyan2", "red4"))+
  scale_color_manual(values=c("#F8766D", "skyblue3", "black", "turquoise4" ))+
  scale_fill_manual(values=c("#F8766D", "skyblue3", "black", "turquoise4"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 16: lobular pq subtypes",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.Gain.SplitChrm16BRCA_Ductal_lossq.pdf





# Frequency of pq split per subtype: 
# # Figure 4D
Breast.HRnHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR-HER2+"))$`Sample ID`
Breast.HRpHERn <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2-"))$`Sample ID`
Breast.HRpHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2+"))$`Sample ID`
Breast.TNBC    <- subset(MSK_Info, Subtype  %in% c("Breast Ductal Triple Negative"))$`Sample ID`
Breast.Lobular <- subset(MSK_Info, Subtype  %in% c("Breast Lobular HR+"))$`Sample ID`

length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRnHERp) & 
                Chrm16 %in% c("-10", "10", "0-1", "01", "1-1", "-11"))$Chrm16) /
  length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRnHERp))$Chrm16) # 19.1% pq split

length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERn) & 
                Chrm16 %in% c("-10", "10", "0-1", "01", "1-1", "-11"))$Chrm16) /
  length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERn))$Chrm16) # 39.5% pq split

length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERp) & 
                Chrm16 %in% c("-10", "10", "0-1", "01", "1-1", "-11"))$Chrm16) /
  length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERp))$Chrm16) # 27.8% pq split

length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.TNBC) & 
                Chrm16 %in% c("-10", "10", "0-1", "01", "1-1", "-11"))$Chrm16) /
  length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.TNBC))$Chrm16) # 19.3% pq split

length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.Lobular) & 
                Chrm16 %in% c("-10", "10", "0-1", "01", "1-1", "-11"))$Chrm16) /
  length(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.Lobular))$Chrm16) # 60.3% pq split





   ##### MSK: Chromosome 16 BRCA pq subtype significance            (Figure 5G) #####


MSK_Pateint_Aneu.Split$Chrm16<- factor(MSK_Pateint_Aneu.Split$Chrm16, levels = c("00", "-1-1", "-10", "-11", "0-1", "01", "1-1", "10", "11"))


Survival.16.BRCA<- data.frame(Diff.N11= as.numeric(), 
                                   p.N11 = as.numeric(), 
                                   Count.N11 =  as.numeric(), 
                                   Diff.Nn1n1= as.numeric(), 
                                   p.Nn1n1 = as.numeric(), 
                                   Count.Nn1n1 =  as.numeric(), 
                                   
                                   Diff.N10= as.numeric(), 
                                   p.N10 = as.numeric(), 
                                   Count.N10 =  as.numeric(), 
                                   Diff.N01= as.numeric(), 
                                   p.N01 = as.numeric(), 
                                   Count.N01 =  as.numeric(), 
                                   Diff.Nn10= as.numeric(), 
                                   p.Nn10 = as.numeric(), 
                                   Count.Nn10 =  as.numeric(), 
                                   Diff.N0n1= as.numeric(), 
                                   p.N0n1 = as.numeric(), 
                                   Count.N0n1 =  as.numeric(), 
                                   
                                   Diff.Nn11= as.numeric(), 
                                   p.Nn11 = as.numeric(), 
                                   Count.Nn11 =  as.numeric(), 
                                   Diff.N1n1= as.numeric(), 
                                   p.N1n1 = as.numeric(),
                                   Count.N1n1 =  as.numeric()
)

# Summarize survival difference and p value for pq split, whole and neutral chromosomes, chrm 16 per BRCA subtype
# get mean difference in survival (relative to neutral) forall the chromosome 16 subtypes per BRCA subtype: 
subtypes <- c("Breast Ductal HR-HER2+", "Breast Ductal HR+HER2+",
              "Breast Ductal Triple Negative", "Breast Lobular HR+", "Breast Ductal HR+HER2-")

codes <- c("11", "-1-1", "01", "10", "0-1", "-10", "-11", "1-1")
code_names <- paste0("N", gsub("-", "n", codes))   # N11, Nn1n1, N01, N10, N0n1, Nn10, Nn11, N1n1

surv_vs_neutral <- function(df, code, chrm = "Chrm16") {
  d <- df[df[[chrm]] %in% c("00", code), ]
  d$grp <- factor(d[[chrm]], levels = c("00", code))   # fixed order: neutral first
  
  count <- sum(df[[chrm]] == code, na.rm = TRUE)
  
  p <- tryCatch(
    survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR == "1") ~ grp, data = d)$pvalue,
    error = function(e) NA_real_)
  
  diff <- tryCatch({
    tab <- summary(survfit(Surv(`Overall Survival (Months)`, OS_CENSOR == "1") ~ grp,
                           data = d))$table
    if (is.matrix(tab) && nrow(tab) == 2) tab[1, "rmean"] - tab[2, "rmean"] else NA_real_
  }, error = function(e) NA_real_)
  
  list(Diff = unname(diff), p = p, Count = count)
}

results <- lapply(subtypes, function(s) {
  SubtypeSamples <- subset(MSK_Info, Subtype %in% s)$`Sample ID`
  sub <- MSK_Pateint_Aneu.Split[MSK_Pateint_Aneu.Split$SAMPLE_ID %in% SubtypeSamples, ]
  
  row <- unlist(lapply(codes, function(cd) {
    r <- surv_vs_neutral(sub, cd, "Chrm16")
    setNames(c(r$Diff, r$p, r$Count), paste0(c("Diff.", "p.", "Count."), code_names[codes == cd]))
  }))
  as.data.frame(as.list(row))
})

Survival.16.BRCA <- do.call(rbind, results)
rownames(Survival.16.BRCA) <- subtypes   # one row per subtype, labeled



Survival.16.BRCA$BRCASubtype<- factor(c("Breast Ductal HR-HER2+", "Breast Ductal HR+HER2+","Breast Ductal Triple Negative", "Breast Lobular HR+", "Breast Ductal HR+HER2-"), 
                                      levels=c("Breast Lobular HR+","Breast Ductal Triple Negative", "Breast Ductal HR-HER2+", "Breast Ductal HR+HER2+",  "Breast Ductal HR+HER2-"))

# melt difference in survival data into usable dataset
colnames(Survival.16.BRCA)<-  c( "11", "p.N11","C.N11", "-1-1", "p.Nn1n1", "C.Nn1n1", 
                                      "01","p.N01","C.N01",  "10","p.N10","C.N10",  "0-1","p.N0n1","C.N0n1",  "-10","p.Nn10","C.Nn10",
                                      "-11","p.Nn11","C.Nn11",   "1-1","p.N1n1","C.N1n1",    "BRCASubtype")
Survival.16.BRCA.melt<- melt(Survival.16.BRCA[,c(1,4,7,10,13,16,19,22,25)])


# melt p-value data into usable dataset
x<- Survival.16.BRCA[,c(2,5,8,11,14,17,20,23,25)]
colnames(x)<-  c( "11",  "-1-1","01", "10", "0-1", "-10","-11", "1-1",   "BRCASubtype")
pvalue.melt<- melt(x)

# melt count data into usable dataset
y<- Survival.16.BRCA[,c(3,6,9,12,15,18,21,24,25)]
colnames(y)<-  c( "11",  "-1-1","01", "10", "0-1", "-10","-11", "1-1",   "BRCASubtype")
count.melt<- melt(y)


# plot p-value and survival difference
pdf("Fig5G_hazard.pdf", width = 8, height = 8)
plot(
ggplot(Survival.16.BRCA.melt, aes(x= variable, y= BRCASubtype , fill= -value )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="royalblue3", mid = "white", high="gold3",  midpoint=0,  # limits=c(-45, 25),
                       name="Difference\nin survival\n(months)") +
  geom_point(data=subset(pvalue.melt, value < 0.05), aes(x=variable, y=BRCASubtype, shape = ".") )+
  #geom_point(data=subset(count.melt, value < 10 ), aes(x=variable, y=BRCASubtype, shape = "X") )+
  labs( x = "Difference in mean survival\n  Neutral - Aneuploid", 
        y = "BRCA subtype")
)
dev.off()
# 8x8
# plot.Heatmap.MSK.Survival.16.BRCAsubtype_Mean.pdf
# Figure 5G




## plot frequencies of pq subtypes per BRCA types
table(subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% c(Breast.TNBC))$Chrm16)
table(subset(MSK_Pateint_Aneu.Split,  SAMPLE_ID %in% c(Breast.Lobular))$Chrm16)
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERp))$Chrm16)
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRnHERp))$Chrm16)
table(subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERn))$Chrm16)
frequency.16.BRCA<- data.frame( Subtype = c("nn", "no", "np", "on", "oo", "op", "pn",  "po", "pp"), 
                                TNBC=     c(17,   13 ,   1,    21,   248,    8 ,   3,   20,   10), 
                                Lobular = c(16 ,   4 ,   0,   139,   132,    0,    35,  47,    0), 
                                HRpHERp = c( 11,   3,    1,   28,    165,    1,    13,  25,    9),
                                HRnHERp = c( 9 ,   7,    1,    6,     76,    1,    1,    6,    8),
                                HRpHERn = c(44 ,   9,    0,  252,    831,    10,   149, 182,   47)
)

frequency.16.BRCA$TNBC2<-frequency.16.BRCA$TNBC/sum(frequency.16.BRCA$TNBC)
frequency.16.BRCA$Lobular2<-frequency.16.BRCA$Lobular/sum(frequency.16.BRCA$Lobular)
frequency.16.BRCA$HRpHERp2<-frequency.16.BRCA$HRpHERp/sum(frequency.16.BRCA$HRpHERp)
frequency.16.BRCA$HRnHERp2<-frequency.16.BRCA$HRnHERp/sum(frequency.16.BRCA$HRnHERp)
frequency.16.BRCA$HRpHERn2<-frequency.16.BRCA$HRpHERn/sum(frequency.16.BRCA$HRpHERn)

frequency.16.BRCA.melt<- melt(frequency.16.BRCA[-5 , c(1,7,8,9,10,11)])
frequency.16.BRCA.melt$Subtype<- factor(frequency.16.BRCA.melt$Subtype, levels = c("pp", "nn", "op", "po", "on", "no", "np", "pn"))
frequency.16.BRCA.melt$variable<- factor(frequency.16.BRCA.melt$variable, levels = c( "HRpHERn2", "HRpHERp2", "HRnHERp2", "TNBC2",  "Lobular2"))

pdf("Fig5G_freq.pdf", width = 5, height = 4)
plot(
ggplot(frequency.16.BRCA.melt, aes(y=variable, x= Subtype, fill=value))+
  geom_tile()+
  theme_classic()+   
  scale_fill_gradient2(low="white", mid = "grey50", high="black",  midpoint=0.2, limits=c(0, 0.4),
                       name="frequency") +
  labs( x = "pq subtype", 
        y = "Subtype")
)
dev.off()
#plot.heatmap.frequency.pqsubtype.BRCAType.pdf
# Figure 5G

frequency.16.BRCA.melt




   ##### MSK: Chromosome 16 BRCA HRpHERn ductal vs lobular subtype survival (Figure 5I)#####
Breast.HRnHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR-HER2+"))$`Sample ID`
Breast.HRpHERn <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2-"))$`Sample ID`
Breast.HRpHERp <- subset(MSK_Info, Subtype  %in% c("Breast Ductal HR+HER2+"))$`Sample ID`
Breast.TNBC <- subset(MSK_Info, Subtype  %in% c("Breast Ductal Triple Negative"))$`Sample ID`
Breast.Lobular <- subset(MSK_Info, Subtype  %in% c("Breast Lobular HR+"))$`Sample ID`
Breast.allDuctal <- subset(MSK_Info,  Subtype  %in% c("Breast Ductal Triple Negative", "Breast Ductal HR+HER2+", "Breast Ductal HR+HER2-", "Breast Ductal HR-HER2+"))$`Sample ID`

# compare pq split 16 in ductal HR+ HER2- samples to lobular tumor survival 
ductal.lobular.test<- subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.HRpHERn) )
ductal.lobular.test$Ductal16Info<- ductal.lobular.test$Chrm16
ductal.lobular.test$Ductal16Info<- paste0("Ductal_", ductal.lobular.test$Ductal16Info)
ductal.lobular.test$Subtype<- "Ductal"

x<- subset(MSK_Pateint_Aneu.Split, SAMPLE_ID %in% c(Breast.Lobular) )
x$Ductal16Info<- x$Chrm16
x$Ductal16Info<- paste0("Lobular_", x$Ductal16Info)
x$Subtype<- "Lobular"

ductal.lobular.test<- rbind(ductal.lobular.test, x)

# 1-1
pdf("Fig5I_BRCA.16.pdf", width = 5, height = 4)
plot(
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = subset(ductal.lobular.test, Chrm16 %in% c("1-1", "0-1", "00")) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c( "skyblue3","black", "turquoise4", "gold2", "orange4", "orange2"))+
  scale_fill_manual(values=c( "skyblue3","black", "turquoise4", "gold2", "orange4", "orange2"))+
  #scale_fill_manual(values=c( "skyblue3","black", "green4", "blue", "grey60", "gold2"))+
  add_confidence_interval() +
  labs(
    title = "Lobular vs Ductal HR+ HER2-: Chrm 16 1-1",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# plot.BRCA.ductal.Lobular.00.1-1.pdf
# Figure 5I
A<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("00") & Subtype == "Lobular"), 
          subset(ductal.lobular.test, Chrm16 %in% c("1-1") & Subtype == "Ductal") )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = A )
# p = 6e-05

B<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("00") & Subtype == "Lobular"), 
          subset(ductal.lobular.test, Chrm16 %in% c("0-1") & Subtype == "Ductal") )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = B )
# p= 0.01

C<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("00") & Subtype == "Lobular"), 
          subset(ductal.lobular.test, Chrm16 %in% c("0-1") & Subtype == "Lobular") )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = C )
# p= 0.1

D<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("00") & Subtype == "Lobular"), 
          subset(ductal.lobular.test, Chrm16 %in% c("1-1") & Subtype == "Lobular") )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = D )
# p= 0.8

E<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("1-1") & Subtype == "Ductal"), 
          subset(ductal.lobular.test, Chrm16 %in% c("1-1") & Subtype == "Lobular") )
w<- survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = E )
# p= 0.001393341

f<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("0-1") & Subtype == "Ductal"), 
          subset(ductal.lobular.test, Chrm16 %in% c("0-1") & Subtype == "Lobular") )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = f )
# p= NS

G<- rbind(subset(ductal.lobular.test, Chrm16 %in% c("00") & Subtype == "Ductal"), 
          subset(ductal.lobular.test, Chrm16 %in% c("00") & Subtype == "Lobular") )
survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Subtype + Chrm16, 
         data = G )
# p= NS


   ##### MSK Survival for pq subtype: per chromosomes               (Figure 4H)  #####

# Plot high vs low splitting cells survival curve: chrm 1


MSK_Pateint_Aneu.Split$Chrm1

for (i in 42:58){
  MSK_Pateint_Aneu.Split[,i]<- factor(MSK_Pateint_Aneu.Split[,i], 
                                        levels = c("00",  
                                                   "11", "-1-1",
                                                   "01", "10",  "0-1", "-10", 
                                                   "1-1", "-11"
                                                   ))
}


#  MSK Survival: CHROMSOME SPECIFIC
# GAIN
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm1, 
         data = subset(MSK_Pateint_Aneu.Split, Chrm1 %in% c("00", "11", "01", "10",  "-11")) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#F8766D","cyan2", "skyblue3","seagreen4" ))+
  scale_fill_manual(values=c("black", "#F8766D", "cyan2", "skyblue3","seagreen4"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 5: gain types",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.Gain.SplitChrm5.pdf

# LOSS
survfit2(Surv(`Overall Survival (Months)`, OS_CENSOR=="1") ~ Chrm1, 
         data = subset(MSK_Pateint_Aneu.Split, Chrm1 %in% c("00", "-1-1", "0-1", "-10", "1-1")) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#F8766D", "cyan2", "skyblue3","seagreen4"))+
  scale_fill_manual(values=c("black", "#F8766D", "cyan2", "skyblue3","seagreen4"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 5: loss types",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.MSK.Survival.Loss.SplitChrm5.pdf


## Now make heatmap for frequency of each pq gain/loss subtype for each chromosome in MSK data: 
chrm_nums <- c(1:12, 16:20)

codes    <- c("11", "-1-1", "01", "10", "0-1", "-10", "-11", "1-1")
code_tag <- paste0("N", gsub("-", "n", codes))   # N11, Nn1n1, N01, ...

surv_vs_neutral <- function(df, chrm, code) {
  d <- df[df[[chrm]] %in% c("00", code), ]
  d$grp <- factor(d[[chrm]], levels = c("00", code))   # neutral first, fixed order
  
  count <- sum(df[[chrm]] == code, na.rm = TRUE)
  
  p <- tryCatch(
    survdiff(Surv(`Overall Survival (Months)`, OS_CENSOR == "1") ~ grp, data = d)$pvalue,
    error = function(e) NA_real_)
  
  diff <- tryCatch({
    tab <- summary(survfit(Surv(`Overall Survival (Months)`, OS_CENSOR == "1") ~ grp,
                           data = d))$table
    if (is.matrix(tab) && nrow(tab) == 2) unname(tab[1, "median"] - tab[2, "median"]) else NA_real_
  }, error = function(e) NA_real_)
  
  c(diff, p, count)
}

res <- lapply(chrm_nums, function(n) {
  chrm <- paste0("Chrm", n)
  out <- unlist(lapply(codes, function(cd) surv_vs_neutral(MSK_Pateint_Aneu.Split, chrm, cd)))
  names(out) <- as.vector(rbind(codes,
                                paste0("p.", code_tag),
                                paste0("C.", code_tag)))
  out
})

Survival.AneuType.MSK <- data.frame(do.call(rbind, res), check.names = FALSE)
Survival.AneuType.MSK$Chromosome <- factor(chrm_nums)


Survival.AneuType.MSK.melt<- melt(Survival.AneuType.MSK[,c(1,4,7,10,13,16,19,22,25)])

x<- Survival.AneuType.MSK[,c(2,5,8,11,14,17,20,23,25)]
colnames(x)<-  c( "11",  "-1-1","01", "10", "0-1", "-10","-11", "1-1",   "Chromosome")
pvalue.AneuType.MSK.melt<- melt(x)


pdf("Fig4E_Heatmap.pdf", width = 8, height = 8)
plot(
ggplot(Survival.AneuType.MSK.melt, aes(y= variable, x= Chromosome , fill= -value )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="royalblue3", mid = "white", high="gold3",  midpoint=0,  limits=c(-41, 25),
                                           name="Difference\nin survival\n(months)") +
  geom_point(data=subset(pvalue.AneuType.MSK.melt, value < 0.05/136 ), aes(y=variable, x=Chromosome, shape = ".") )+
  labs( y = "Difference in median survival\n  Neutral - Aneuploid", 
        c = "Chromosome")
)
dev.off()
# 8x8
# bonferroni corrected
# plot.Heatmap.MSK.Survival.PerAneu.PerChrm.pdf
# Figure 4E


# 25,775 total samples. divide by total, then multiply by 100 to get % of samples
Survival.AneuType.MSK.melt2<- melt(Survival.AneuType.MSK[,c(3,6,9,12,15,18,21,24,25)])

pdf("Fig4E_frequency.pdf", width = 8, height = 8)
plot(
ggplot(Survival.AneuType.MSK.melt2, aes(y= variable, x= Chromosome , fill= value/257.75 )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="white", mid = "grey50", high="black",  midpoint=10, limits=c(0, 18),
                       name="Number of Samples") +
  labs( x = "Count per Aneuploidy type", 
        y = "Chromosome")
)
dev.off()
# 8x8
# plot.Heatmap.MSK.Count.PerAneu.PerChrm.pdf
# Figure 4E




#### Plot TCGA Survival per Low/High pq split & WCA: per tissue     (Sup Fig 1B-D) #### 
# Calculate percent pq splitting per samples

# For all samples, find average percent pq split chromosomes, survival curve low vs high (all)
# Per tissue type, find average percent pq split chromosomes, survival curve low vs high 
# for each mesocentric chromosome, survival curve split vs unsplit vs not aneuploid

# Count aneuploidy 
# count split & whole chromosomes 

TCGA_Aneu.Split<- TCGA_AneuploidyNA0
TCGA_Aneu.Split<- merge(TCGA_Aneu.Split, MergeChrmTCGA, by.x="Sample", by.y="Sample")
TCGA_Aneu.Split$SumAneu <- rowSums(abs(TCGA_Aneu.Split[,14:52]), na.rm=TRUE)




TCGA_Patient_Aneu.Split<- merge(TCGA_Aneu.Split, TCGA_Sample[, c(2,4, 13)], 
                                by.x= "Sample", by.y= "SAMPLE_ID")
TCGA_Patient_Aneu.Split<- merge(y= TCGA_Patient, x= TCGA_Patient_Aneu.Split, 
                                by.y= "PATIENT_ID", by.x= "PATIENT_ID")
TCGA_Patient_Aneu.Split <- TCGA_Patient_Aneu.Split %>%
  separate(col = OS_STATUS, into = c("OS_CENSOR", "OS_STATUS"), sep = ":") 

# Plot high vs low splitting cells survival curve
MeanANSplit<- mean(TCGA_Aneu.Split$PercentOnANSplit, na.rm=TRUE) # 0.6164413
MeanSplit<-   mean(TCGA_Aneu.Split$PercentSplit, na.rm=TRUE) # 0.2034393
MeanWhole<-   mean(TCGA_Aneu.Split$PercentWhole, na.rm=TRUE) # 0.1355871



table(TCGA_Patient_Aneu.Split$WholeCategory)
#high MAWC (7+) low MAWC (1-2) med MAWC (3-6)        No MAWC 
#           857           3162           2912           3509 
table(TCGA_Patient_Aneu.Split$SplitCategory)
#high pq split (7+) low pq split (1-2) med pq split (3-6)        No pq split 
#              1938               2697               3494               2311 




# TCGA  Survival High vs low pq splitting:
pdf("FigS1G.pdf", width = 5, height = 4)
plot(
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("firebrick2", "#2297E6", "gold2", "black"))+
  scale_fill_manual( values=c("firebrick2", "#2297E6", "gold2", "black"))+
  labs(
    title = "TCGA survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.All.Split25.pdf
# Plot.TCGA.Survival.All.Split4way_low12.pdf
# Sup. Figure 1G
survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
         data = TCGA_Patient_Aneu.Split)
# PercentSplit > MeanSplit=FALSE 6980   2017   96.7    90.7   112.1
# PercentSplit > MeanSplit=TRUE  3383   1343   53.9    50.2    57.8

#                                     n events median 0.95LCL 0.95UCL
#SplitCategory=high pq split (7+) 1927    784   50.2    46.8    56.7
#SplitCategory=low pq split (1-2) 2677    859   80.8    72.0    90.9
#SplitCategory=med pq split (3-6) 3462   1202   69.2    63.5    79.5
#SplitCategory=No pq split        2297    515     NA   126.2      NA

# 0.25 cutoff:p-value = 1.124018e-26, difference = 42.8
# median cutoff: p= 1.835819e-23, difference= 45.9 (3 chrm)
# mean cutoff:   p= 1.835819e-23, difference= 45.9 (3 chrm) 




# TCGA  Survival High vs low WCA:
pdf("FigS1E.pdf", width = 5, height = 4)
plot(
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  labs(
    title = "TCGA survival:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.All.Whole25.pdf
# Sup. Figure 1H
survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
         data = TCGA_Patient_Aneu.Split)
# PercentWhole > MeanWhole=FALSE 8470   2731   78.4    72.9    83.9
# PercentWhole > MeanWhole=TRUE  1893    629   86.3    71.2   107.1

#                                 n events median 0.95LCL 0.95UCL
#WholeCategory=high MAWC (7+)  838    268   97.1    72.4   151.3
#WholeCategory=low MAWC (1-2) 3138   1200   58.9    53.3    65.5
#WholeCategory=med MAWC (3-6) 2893   1122   54.9    50.3    61.2
#WholeCategory=No MAWC        3494    770  114.1    97.7   130.8




## Plot high low AAWC
TCGA_Patient_Aneu.Split$AcroCategory<- factor(TCGA_Patient_Aneu.Split$AcroCategory, 
                                              levels = c("No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"))

# TCGA  Survival High vs low AAWC:
pdf("FigS1I.pdf", width = 5, height = 4)
plot(
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ AcroCategory, 
          data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c( "black",  "#2297E6", "gold2"))+
  scale_fill_manual(values=c("black", "#2297E6","gold2"))+
  labs(
    title = "TCGA survival:\n High vs low AAWC", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.All.AAWC4way_low12.pdf
# Sup. Figure 1I
survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ AcroCategory, 
         data = TCGA_Patient_Aneu.Split)
#                                   n events median 0.95LCL 0.95UCL
#AcroCategory=No Acro           4313   1124  111.1    95.6   127.2
#AcroCategory=Low Acro (1-2)    3857   1418   66.8    62.8    72.9
#AcroCategory=Medium Acro (3-5) 2193    818   56.5    51.5    63.1



# Calculate p-values: 
#  "No Acro", "Low Acro (1-2)", "Medium Acro (3-5)"
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(TCGA_Patient_Aneu.Split, AcroCategory %in% c("No Acro", "Low Acro (1-2)") ) )$pvalue*3
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(TCGA_Patient_Aneu.Split, AcroCategory %in% c("Low Acro (1-2)", "Medium Acro (3-5)") ) )$pvalue*3
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ AcroCategory, 
          data = subset(TCGA_Patient_Aneu.Split, AcroCategory %in% c("Medium Acro (3-5)", "No Acro") ) )$pvalue*3
# no  to low:    3.969427e-18 * 3= 1.190828e-17
# low to medium: NS
# medium to no:  5.201424e-17 * 3 = 1.560427e-16


# MAWC p-values. bonferroni corrected
#   No MAWC  low MAWC (1-2) med MAWC (3-6)    high MAWC (7+)  
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(TCGA_Patient_Aneu.Split, WholeCategory %in% c("No MAWC", "low MAWC (1-2)") ) )$pvalue*4
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(TCGA_Patient_Aneu.Split, WholeCategory %in% c("low MAWC (1-2)", "med MAWC (3-6)") ) )$pvalue*4
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(TCGA_Patient_Aneu.Split, WholeCategory %in% c("med MAWC (3-6)", "high MAWC (7+)") ) )$pvalue*4
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(TCGA_Patient_Aneu.Split, WholeCategory %in% c("high MAWC (7+)", "No MAWC") ) )$pvalue*4
# No to low: 4.079905e-46
# low to medium: NS
# medium to high: 9.751441e-06
# high to no: 5.444171e-05

#  No pq split  low pq split (1-2) med pq split (3-6)    high pq split (7+)   
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(TCGA_Patient_Aneu.Split, SplitCategory %in% c("No pq split", "low pq split (1-2)") ) )$pvalue*4
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(TCGA_Patient_Aneu.Split, SplitCategory %in% c("low pq split (1-2)", "med pq split (3-6)") ) )$pvalue*4
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(TCGA_Patient_Aneu.Split, SplitCategory %in% c("med pq split (3-6)", "high pq split (7+)") ) )$pvalue*4
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(TCGA_Patient_Aneu.Split, SplitCategory %in% c("high pq split (7+)", "No pq split") ) )$pvalue*4
# no to low:   7.718437e-09
# low to med:  0.1228496
# med to high: 9.433317e-06
# high to no:  4.595918e-31




### plot frequncy of aneuploidy: Sup Fig 1B
whole.pq.TCGA.melt<- melt(TCGA_Patient_Aneu.Split[,c(2,89,90)])
whole.pq.TCGA.melt$value[whole.pq.TCGA.melt$value > 10] <- 10
pdf("FigS1B.pdf", width = 5, height = 4)
plot(
ggplot(whole.pq.TCGA.melt, aes(x=value, fill= variable))+
  geom_bar(position = "dodge")+
  xlab("Number of aneuploid chromosomes per tumor (TCGA)")+
  theme_classic()
)
dev.off()
# plot.frequency.whole.split.TCGA.pdf
# Sup. Figure 1B
#note: 10 means 10+ !!

table(subset(whole.pq.TCGA.melt, variable== "Aneu.SplitChrm")$value)/table(subset(whole.pq.TCGA.melt, variable== "Aneu.WholeChrm")$value)
#  0    1    2    3    4    5     6    7   8    9    10 
# 0.66 0.73 1.01 1.02 1.19 1.38 1.39 1.76 2.14 3.06 2.65 





# per number of pq split: 
# TCGA  Survival High vs low pq splitting:
TCGA.numpq<- survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm, 
                      data = subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma")) )
#                     n events median 0.95LCL 0.95UCL
#Aneu.SplitChrm=0  2297    515     NA   126.2      NA. (Median ~ 150 months) 
#Aneu.SplitChrm=1  1314    438   78.4    67.2   112.6
#Aneu.SplitChrm=2  1363    421   80.8    69.9   102.8
#Aneu.SplitChrm=3  1073    337   86.8    74.7   122.8
#Aneu.SplitChrm=4   933    306   83.6    68.8    92.7
#Aneu.SplitChrm=5   791    287   61.8    54.3    71.7
#Aneu.SplitChrm=6   665    272   53.9    46.7    65.5
#Aneu.SplitChrm=7   539    212   51.2    45.4    59.7
#Aneu.SplitChrm=8   459    182   56.7    47.0    71.2
#Aneu.SplitChrm=9   379    151   49.4    42.1    71.0
#Aneu.SplitChrm=10  245    103   46.2    36.7    77.1
#Aneu.SplitChrm=11  174     85   41.1    33.1    63.5
#Aneu.SplitChrm=12   77     29   79.2    38.2      NA
#Aneu.SplitChrm=13   39     16   51.0    22.8      NA
#Aneu.SplitChrm=14   12      5   25.2    21.9      NA
#Aneu.SplitChrm=15    3      1   19.7      NA      NA
survival.nobrain<- data.frame(numpqsplit<- c(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15), 
                              median<- as.numeric(summary(TCGA.numpq)$table[,"median"]), 
                              bottom.95<- as.numeric(summary(TCGA.numpq)$table[,"0.95LCL"]), 
                              top.95<- as.numeric(summary(TCGA.numpq)$table[,"0.95UCL"])
)
colnames(survival.nobrain)<- c("numpqsplit", "median", "bottom.95", "top.95")
ggplot(survival.nobrain, aes(numpqsplit, median))+
  geom_col(position = position_dodge(0.8), width = 0.6) +
  geom_errorbar(aes(ymin = bottom.95, ymax = top.95, group = numpqsplit), 
                position = position_dodge(0.8), width = 0.2) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank()) +
  labs(x = "number of pq split chromosome", y = "Survival (months)")
# plot.survival.TCGA.pernumpqSplit.NoBrain.pdf



TCGA.numpq.brain<- survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm, 
                            data = subset(TCGA_Patient_Aneu.Split,  CANCER_TYPE %in% c("Glioma", "Glioblastoma")) )
survival.brain<- data.frame(numpqsplit<- c(0,1,2,3,4,5,6,7,8,9,10), 
                            median<- as.numeric(summary(TCGA.numpq.brain)$table[,"median"]), 
                            bottom.95<- as.numeric(summary(TCGA.numpq.brain)$table[,"0.95LCL"]), 
                            top.95<- as.numeric(summary(TCGA.numpq.brain)$table[,"0.95UCL"])
)
colnames(survival.brain)<- c("numpqsplit", "median", "bottom.95", "top.95")
ggplot(survival.brain, aes(numpqsplit, median))+
  geom_col(position = position_dodge(0.8), width = 0.6) +
  geom_errorbar(aes(ymin = bottom.95, ymax = top.95, group = numpqsplit), 
                position = position_dodge(0.8), width = 0.2) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank()) +
  labs(x = "number of pq split chromosome", y = "Survival (months)")
# plot.survival.TCGA.pernumpqSplit.Brain.pdf




# Plot survival per number of MAWC
TCGA.MAWC<- survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.WholeChrm, 
                     data = subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma")) )
survival.MAWC<- data.frame(numpqsplit<- c(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17), 
                           median<- as.numeric(summary(TCGA.MAWC)$table[,"median"]), 
                           bottom.95<- as.numeric(summary(TCGA.MAWC)$table[,"0.95LCL"]), 
                           top.95<- as.numeric(summary(TCGA.MAWC)$table[,"0.95UCL"])
)
colnames(survival.MAWC)<- c("numpqsplit", "median", "bottom.95", "top.95")
ggplot(survival.MAWC, aes(numpqsplit, median))+
  geom_col(position = position_dodge(0.8), width = 0.6) +
  geom_errorbar(aes(ymin = bottom.95, ymax = top.95, group = numpqsplit), 
                position = position_dodge(0.8), width = 0.2) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank()) +
  labs(x = "number of pq split chromosome", y = "Survival (months)")
# plot.survival.TCGA.perMAWC.NoBrain.pdf



# Plot survival per number of MAWC, BRAIN
TCGA.MAWC.brain<- survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.WholeChrm, 
                           data = subset(TCGA_Patient_Aneu.Split,  CANCER_TYPE %in% c("Glioma", "Glioblastoma")) )
survival.MAWC.brain<- data.frame(numpqsplit<- c(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17), 
                                 median<- as.numeric(summary(TCGA.MAWC.brain)$table[,"median"]), 
                                 bottom.95<- as.numeric(summary(TCGA.MAWC.brain)$table[,"0.95LCL"]), 
                                 top.95<- as.numeric(summary(TCGA.MAWC.brain)$table[,"0.95UCL"])
)
colnames(survival.MAWC.brain)<- c("numpqsplit", "median", "bottom.95", "top.95")
ggplot(survival.MAWC.brain, aes(numpqsplit, median))+
  geom_col(position = position_dodge(0.8), width = 0.6) +
  geom_errorbar(aes(ymin = bottom.95, ymax = top.95, group = numpqsplit), 
                position = position_dodge(0.8), width = 0.2) +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank()) +
  labs(x = "number of pq split chromosome", y = "Survival (months)")
# plot.survival.TCGA.perMAWC.Brain.pdf



## Median number of pq split and MAWC chromosomes per dataset: 
median(TCGA_Patient_Aneu.Split$Aneu.SplitChrm) #3
median(TCGA_Patient_Aneu.Split$Aneu.WholeChrm) #1
median(MSK_Pateint_Aneu.Split$Aneu.SplitChrm) #2
median(MSK_Pateint_Aneu.Split$Aneu.WholeChrm) #1

mean(TCGA_Patient_Aneu.Split$Aneu.SplitChrm) #3.45
mean(TCGA_Patient_Aneu.Split$Aneu.WholeChrm) #2.3
mean(MSK_Pateint_Aneu.Split$Aneu.SplitChrm) #2.2
mean(MSK_Pateint_Aneu.Split$Aneu.WholeChrm) #1.6

cor.test(MSK_Pateint_Aneu.Split$Aneu.SplitChrm, MSK_Pateint_Aneu.Split$Aneu.WholeChrm)$p.value
# cor= 0.139568
# p-value= 2.875588e-112

cor.test(TCGA_Patient_Aneu.Split$Aneu.SplitChrm, TCGA_Patient_Aneu.Split$Aneu.WholeChrm)$p.value
# cor= 0.1672811
# p-value= 2.176255e-66





   ##### TCGA: Survival by TP53 WT/Mut #####
TCGA_TP53WT 

## TP53 WT only 
# TCGA  Survival High vs low pq splitting:
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT) ) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  labs(
    title = "TCGA survival TP53 WT:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Split25_TP53WT.pdf
x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT & SplitCategory %in% c("No pq split", "low pq split (1-2)") ) )
#  No pq split  low pq split (1-2) med pq split (3-6)    high pq split (7+)    
x$pvalue
# no to low: 2.020881e-06
# low to med: NS
# med to high: 0.001021365




# TCGA  Survival High vs low WCA:
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT)) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  labs(
    title = "TCGA survival TP53 WT:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Whole_TP53WT.pdf
x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(TCGA_Patient_Aneu.Split,Sample %in% TCGA_TP53WT & WholeCategory %in% c("high MAWC (7+)", "No MAWC") ) )
#   No MAWC  low MAWC (1-2) med MAWC (3-6)    high MAWC (7+)  
x$pvalue
# no to low: 
# low to med: 
# med to high: 




## TP53 mutant ###
TCGA_TP53Mut
# TCGA  Survival High vs low pq splitting:
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
          data = subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53Mut) ) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  labs(
    title = "TCGA survival TP53 mut:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Split25_TP53mut.pdf
x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53Mut & SplitCategory %in% c("high pq split (7+)", "No pq split") ) )
#  No pq split  low pq split (1) med pq split (2-6)    high pq split (7+)    
x$pvalue
# no to low: 
# low to med: 
# med to high: 




# TCGA  Survival High vs low WCA:
survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
          data = subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53Mut)) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c( "firebrick2",  "#2297E6", "gold2",  "black"))+
  scale_fill_manual(values=c("firebrick2", "#2297E6","gold2",  "black"))+
  labs(
    title = "TCGA survival TP53 mut:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Whole_TP53mut.pdf
x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(TCGA_Patient_Aneu.Split,Sample %in% TCGA_TP53Mut & WholeCategory %in% c("high MAWC (7+)", "No MAWC") ) )
#   No MAWC  low MAWC (1-2) med MAWC (3-6)    high MAWC (7+)  
x$pvalue
# no to low: 
# low to med: 
# med to high: 


   ##### TCGA: Survival per tissue type                              (Sup Fig 3B-D) #####
# Plot change in survival of high whole or split chromosome per tissue type: 
Survival.Tissue.TCGA<- data.frame(Tissue_Type= character(), 
                                  Survival.HighpqSplit= numeric(), #survival months: Low pq Split - High
                                  pvalue.HighpqSplit =numeric(), 
                                  
                                  Survival.HighWholeChrm= numeric(), #survival months: Low Whole chrm - High
                                  pvalue.HighWholeChrm =numeric()
                                  
)

tissues<- unique(TCGA_Patient_Aneu.Split$CANCER_TYPE)
#tissues<- tissues[-c(22,24,29)]

#MeanSplit<- 0.25
#MeanWhole<- 0.25
for (i in 1:length(tissues)) {
  TissueType<- tissues[i]
  pq.D<-survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ 
                   #PercentSplit> MeanSplit, # more than 25% of ALL chromosome arms are pq splits
                   Aneu.SplitChrm >2, 
                 data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType))
  pq.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ 
                     #PercentSplit> MeanSplit, 
                     Aneu.SplitChrm >2, 
                   data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType))
  
  Whole.D<-survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ 
                      #PercentWhole> MeanWhole, # more than 25% of ALL chromosome arms are whole chrm gains
                      Aneu.WholeChrm >2, 
                    data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType))
  Whole.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ 
                        #PercentWhole> MeanWhole, 
                        Aneu.WholeChrm >2, 
                      data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType))
  
  #pqwhole.D<-survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ 
  #                      PercentOnANSplit> MeanANSplit, # more than 50% of aneuploid chromosome arms are pq split
  #               data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType))
  #pqwhole.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ 
  #                        PercentOnANSplit> MeanANSplit, 
  #                      data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType))
  
  Survival.Tissue.TCGA<- rbind(Survival.Tissue.TCGA, data.frame(Tissue_Type= TissueType, 
                                                                Survival.HighpqSplit= as.numeric(summary(pq.D)$table[,"median"][2]-summary(pq.D)$table[,"median"][1]),  
                                                                pvalue.HighpqSplit =pq.p$pvalue, 
                                                                
                                                                Survival.HighWholeChrm= as.numeric(summary(Whole.D)$table[,"median"][2]-summary(Whole.D)$table[,"median"][1]), 
                                                                pvalue.HighWholeChrm =Whole.p$pvalue
                                                                
                                                                #Survival.Highpssplit.Whole= as.numeric(summary(pqwhole.D)$table[,"median"][2]-summary(pqwhole.D)$table[,"median"][1]), 
                                                                #pvalue.Highpssplit.Whole =pqwhole.p$pvalue
                                                                
  ))
  
}


# ARTIFICIALLY LABEL NA AS -60 OR 60 DIFFERNCE. WHEN ONE OR BOTH SUBSETS DONT REACH 50% DEAD
# Survival.Tissue.TCGA$Survival.HighpqSplit
# 5,endometrial, 11 RNCCC, 27 Adrenocortical Carcinoma, 
Survival.Tissue.TCGA$Survival.HighpqSplit[c(5,11,27)] <- -80

pdf("FigS3C.pdf", width = 5, height = 4)
plot(
ggplot(Survival.Tissue.TCGA, aes(x=Survival.HighpqSplit, y= -log2(pvalue.HighpqSplit)) )+
  geom_point()+
  theme_classic()+
  geom_point(data= subset(Survival.Tissue.TCGA, pvalue.HighpqSplit< (0.05)/30 ), color = "Red")+
  geom_vline(xintercept = 0)+
  ylim(0,50)+
  xlim(-80,40)+
  geom_text(aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  xlab("Difference in survival (months)\n High - Low pqSplit ")+
  ylab("-log2(pvalue)")
)
dev.off()
# plot.SurvivalDiff.pvalue.Highpqsplit.PerTissue_GT2.pdf
# Sup. Figure 3C


# does high whole chrm aneuploidy predict survival? 
# very significant in glioma, no other tissue. 
# Endometrial, Endometrial Cancer
Survival.Tissue.TCGA$Survival.HighWholeChrm[c(5)] <- -80
pdf("FigS3E.pdf", width = 5, height = 4)
plot(
ggplot(Survival.Tissue.TCGA, aes(x=Survival.HighWholeChrm, y= -log2(pvalue.HighWholeChrm)) )+
  geom_point()+
  theme_classic()+
  geom_point(data= subset(Survival.Tissue.TCGA, pvalue.HighWholeChrm< (0.05)/30 ), color = "Red")+
  geom_vline(xintercept = 0)+
  ylim(0,50)+
  xlim(-80,40)+
  geom_text(aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  xlab("Difference in survival (months) \n High - Low Whole Chrm aneuploidy")+
  ylab("-log2(pvalue)")
)
dev.off()
#plot.SurvivalDiff.pvalue.HighWCA.PerTissue_GT2.pdf
# Sup. Figure 3E


pdf("FigS3B.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm >2, 
         data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Renal Non-Clear Cell Carcinoma" )) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  ylim(0,1)+
  labs(
    title = "TCGA survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# plot.Survival.HighPQSplit.RNCCC.pdf
# sup. figure 3B
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm >2, 
          data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Renal Non-Clear Cell Carcinoma"))$pvalue
x$pvalue
# p-value = 1.342729e-14



survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm >2, 
         data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Endometrial Cancer" )) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  ylim(0,1)+
  labs(
    title = "TCGA survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
# plot.Survival.HighPQSplit.Endometrial.pdf
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm >2, 
          data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Endometrial Cancer"))$pvalue
x$pvalue
# p-value = 1.608729e-12



survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm >2, 
         data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Sarcoma" )) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4"))+
  scale_fill_manual(values=c("black", "#00BFC4"))+
  ylim(0,1)+
  labs(
    title = "TCGA survival:\n High vs low pq split", 
    x = "Months",
    y = "Survival probability"
  ) 
# plot.Survival.HighPQSplit.Sarcoma.pdf
survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ Aneu.SplitChrm >2, 
          data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Sarcoma"))$pvalue
x$pvalue
# p-value = 0.02719088



   ##### TCGA: Survival for split vs neutral vs whole aneuploid: per chromosomes (Sup Fig 4A-C) #####

# Plot high vs low splitting cells survival curve: chrm 1
TCGA_Patient_Aneu.Split$chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "pq split"
  }
} #chrm1
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm2[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm2Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm2[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm2Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm2[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm2Split[i]<- "pq split"
  }
}#chrm2
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm3[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm3Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm3[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm3Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm3[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm3Split[i]<- "pq split"
  }
}#chrm3
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm4[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm4Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm4[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm4Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm4[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm4Split[i]<- "pq split"
  }
}#chrm4
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm5[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm5Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm5[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm5Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm5[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm5Split[i]<- "pq split"
  }
}#chrm5
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm6[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm6Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm6[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm6Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm6[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm6Split[i]<- "pq split"
  }
}#chrm6
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm7[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm7Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm7[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm7Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm7[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm7Split[i]<- "pq split"
  }
}#chrm7
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm8[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm8Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm8[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm8Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm8[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm8Split[i]<- "pq split"
  }
}#chrm8
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm9[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm9Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm9[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm9Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm9[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm9Split[i]<- "pq split"
  }
}#chrm9
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm10[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm10Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm10[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm10Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm10[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm10Split[i]<- "pq split"
  }
}#chrm10
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm11[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm11Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm11[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm11Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm11[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm11Split[i]<- "pq split"
  }
}#chrm11
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm12[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm12Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm12[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm12Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm12[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm12Split[i]<- "pq split"
  }
}#chrm12
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm16Split[i]<- "pq split"
  }
}#chrm16
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm17Split[i]<- "pq split"
  }
}#chrm17
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm18[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm18Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm18[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm18Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm18[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm18Split[i]<- "pq split"
  }
}#chrm18
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm19[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm19Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm19[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm19Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm19[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm19Split[i]<- "pq split"
  }
}#chrm19
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm20[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm20Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm20[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm20Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm20[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm20Split[i]<- "pq split"
  }
}#chrm20



# Plot TCGA Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS4A.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "Chrm 5 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm5.pdf
# Sup. Figure 4A
survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, data = TCGA_Patient_Aneu.Split)

splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm5Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, data = splitvWhole)$pvalue
# p = 4.790072e-11 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split, chrm5Split %in% c("pq split", "Neutral")) 
x<-survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, data = splitvNeutral)
x$pvalue
# p = 2.718356e-15 

pdf("FigS4C_chrm9.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm9Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "Chrm 9 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm9.pdf
# Sup. Figure 4C
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm9Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm9Split, data = splitvWhole)$pvalue
# p = 0.0007478996
splitvNeutral<- subset(TCGA_Patient_Aneu.Split, chrm9Split %in% c("pq split", "Neutral")) 
x<-survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm9Split, data = splitvNeutral)
x$pvalue
# p = 3.26168e-31



pdf("FigS4C_chrm5.pdf", width = 5, height = 4)
plot(
  survfit2(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, 
           data = TCGA_Patient_Aneu.Split) %>% 
    ggsurvfit() +
    add_confidence_interval() +
    scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
    scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
    labs(
      title = "Chrm 5 split",
      x = "Months",
      y = "Survival probability"
    ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm5.pdf
# Sup. Figure 4C
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm5Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, data = splitvWhole)$pvalue
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split, chrm5Split %in% c("pq split", "Neutral")) 
x<-survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm5Split, data = splitvNeutral)
x$pvalue
# p = 



# Plot TCGA Survival High vs low pq splitting: CHROMSOME SPECIFIC
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1") ~ chrm9Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  labs(
    title = "Chrm 9 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm9.pdf


TCGA_Patient_Aneu.Split

listofChromosomes<- c("chrm1Split" ,"chrm2Split", "chrm3Split", "chrm4Split","chrm5Split" ,"chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split" , "chrm11Split" ,"chrm12Split","chrm16Split" ,"chrm17Split", "chrm18Split" , "chrm19Split" ,"chrm20Split" )

Survival.WholeSplit.Chrm<- data.frame(Difference.pqSplit.Whole= as.numeric(), 
                                      p.value.pqSplit.Whole = as.numeric(), 
                                      Difference.pqSplit.Neutral= as.numeric(), 
                                      p.value.pqSplit.Neutral = as.numeric()
)
# Merge all data into dataset manually because I can't find medians in loop. :/
for (i in listofChromosomes){ 
  splitvWhole<- subset(TCGA_Patient_Aneu.Split, TCGA_Patient_Aneu.Split[,i] %in% c("pq split", "Whole Chrm Aneuploid")) 
  splitvNeutral<- subset(TCGA_Patient_Aneu.Split, TCGA_Patient_Aneu.Split[,i] %in% c("pq split", "Neutral")) 
  SW.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ splitvWhole[,i], data = splitvWhole)$pvalue
  SN.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ splitvNeutral[,i], data = splitvNeutral)$pvalue
  
  SW.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ splitvWhole[,i] , data = splitvWhole)
  SN.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ splitvNeutral[,i] , data = splitvNeutral)
  
  Survival.WholeSplit.Chrm<- rbind(Survival.WholeSplit.Chrm, data.frame(
    Difference.pqSplit.Whole= summary(SW.Dif)$table[, "median"][1]-summary(SW.Dif)$table[, "median"][2], #  pq split - Whole chrm median survival
    p.value.pqSplit.Whole = SW.pvalue, 
    Difference.pqSplit.Neutral= summary(SN.Dif)$table[, "median"][2]-summary(SN.Dif)$table[, "median"][1], #pqSplit - Neutral median survival
    p.value.pqSplit.Neutral = SN.pvalue ))
}

Survival.WholeSplit.Chrm$Chromosome<- c(1,2,3, 4,5,6, 7,8,9, 10,11,12, 16,17,18, 19,20)

pdf("FigS4B.pdf", width = 5, height = 4)
plot(
ggplot(Survival.WholeSplit.Chrm, aes(x= Difference.pqSplit.Whole, y= -log2(p.value.pqSplit.Whole))) +
  geom_point()+
  geom_point(data= subset(Survival.WholeSplit.Chrm, p.value.pqSplit.Whole*17 < 0.05), color = "red")+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Whole aneuploid", 
        y = "log2(p-value)",
        title = "Difference in survival of pq split vs Whole, per chromosome")
)
dev.off()
# 4x4
# plot.TCGA.Survival.split.Whole.pvalue_PerChrm.pdf
# Sup. Figure 4C

pdf("FigS4A.pdf", width = 5, height = 4)
plot(
ggplot(Survival.WholeSplit.Chrm, aes(x= Difference.pqSplit.Neutral, y= -log2(p.value.pqSplit.Neutral))) +
  geom_point()+
  geom_point(data= subset(Survival.WholeSplit.Chrm, p.value.pqSplit.Neutral < (0.05)/17), color = "red")+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival of pq split vs Neutral, per chromosome")
)
dev.off()
# 4x4
# plot.TCGA.Survival.split.Neutral.pvalue_PerChrm.pdf
# Sup. Figure 4B


## Chromosome 1 and 16 are not significant, the other chromosomes are. 
## Of significant chromosomes: 2, 3, 5, 8, 9, 11, 12, 18 show that pq split have lower survival than whole chromosome aneuploid. 

write.csv(Survival.WholeSplit.Chrm, "TCGA.Survival.WholeSplit.SplitNeutral.PerChrm.csv")




   ##### TCGA: Survival per chromosome (TP53 WT vs Mut) #####

WTData<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT & ! CANCER_TYPE %in% c("Glioblastoma", "Glioma") )

MutData<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53Mut & ! CANCER_TYPE %in% c("Glioblastoma", "Glioma"))

chrmsplitcollumns <- c("chrm1Split","chrm2Split","chrm3Split","chrm4Split" ,"chrm5Split" ,
                       "chrm6Split","chrm7Split" ,"chrm8Split","chrm9Split","chrm10Split","chrm11Split" ,
                       "chrm12Split","chrm16Split","chrm17Split","chrm18Split", "chrm19Split","chrm20Split" )

SurvDiff.split.MAWC.TP53<- data.frame(TP53WT.pqMAWC.Diff<- numeric(), 
                                      TP53WT.pqNeutral.Diff<- numeric(), 
                                      TP53WT.P <- numeric(), 
                                      TP53Mut.pqMAWC.Diff<- numeric(), 
                                      TP53Mut.pqNeutral.Diff<- numeric(), 
                                      TP53Mut.P <- numeric() )

for ( i in chrmsplitcollumns){
  WTsurv<- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ WTData[,i], data = WTData )
  WT.p <- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ WTData[,i], data = WTData)$pvalue
  Mutsurv<- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ MutData[,i], data = MutData)
  Mut.p <- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ MutData[,i], data = MutData)$pvalue
  
  SurvDiff.split.MAWC.TP53<- rbind(SurvDiff.split.MAWC.TP53, 
                                   data.frame(TP53WT.pqMAWC.Diff<- tryCatch({
                                     as.numeric(summary(WTsurv)$table[,"median"][2]-summary(WTsurv)$table[,"median"][3]) #pq split - MAWC 
                                   }, error = function(e) {
                                     return(NA) # Returns NA if an error occurs
                                   }),
                                   TP53WT.pqNeutral.Diff<- tryCatch({
                                     as.numeric(summary(WTsurv)$table[,"median"][2]-summary(WTsurv)$table[,"median"][1]) #pq split - MAWC 
                                   }, error = function(e) {
                                     return(NA) # Returns NA if an error occurs
                                   }),
                                   TP53WT.P<- WT.p,
                                   TP53Mut.pqMAWC.Diff<- as.numeric(summary(Mutsurv)$table[,"median"][2]-summary(Mutsurv)$table[,"median"][3]),
                                   TP53Mut.pqNeutral.Diff<- as.numeric(summary(Mutsurv)$table[,"median"][2]-summary(Mutsurv)$table[,"median"][1]),
                                   TP53Mut.P<- Mut.p
                                   )) #pq split - MAWC
}


SurvDiff.split.MAWC.TP53$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(SurvDiff.split.MAWC.TP53)<- c("TP53WT.pqMAWC.Diff", "TP53WT.pqNeutral.Diff", "TP53WT.P", "TP53Mut.pqMAWC.Diff", "TP53Mut.pqNeutral.Diff", "TP53Mut.P", "Chromosome")

SurvDiff.split.MAWC.TP532<- melt(SurvDiff.split.MAWC.TP53[,c(1,4)])
SurvDiff.split.MAWC.TP532$Chromosome<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20, 1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)

pdf("FigS4E_TCGA.pdf", width = 5, height = 4)
plot(
ggplot(SurvDiff.split.MAWC.TP532, aes(x=factor(Chromosome), y=value, color= variable))+
  geom_hline(yintercept=0)+ 
  geom_point(size=2)+
  scale_color_manual(values=c( "red2", "black"))+
  labs( x = "Chromosome", 
        y = "Difference in median survival\n pq split - MAWC")+
  theme_classic()
)
dev.off()
# 4x8
# plot.TCGA.SurvDiff.TP53.pqSplitMAWC.pdf
# Sup. Figure 4E


write.csv(SurvDiff.split.MAWC.TP532, "TCGA.SurvivalDiff.SplitvsMAWC.TP53.csv")




   ##### TCGA: Chrm 16 by tissue type  #####


Survival.Split16.Tissue.TCGA<- data.frame(Tissue_Type= character(), 
                                          Survival.Split.whole= numeric(), #survival months:  pq Split - whole chrm
                                          pvalue.Split.whole =numeric(), 
                                          
                                          Survival.Split.Neutral = numeric(), #survival months: split - neutral
                                          pvalue.Split.Neutral =numeric()
)

tissues<- unique(TCGA_Patient_Aneu.Split$CANCER_TYPE)
tissues<- tissues[-c(29,30)]

for (i in 1:length(tissues)) {
  TissueType<- tissues[i]
  pq.D<-survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split,
                 data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType &chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")))
  pq.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split,
                   data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType &chrm16Split %in% c("pq split", "Whole Chrm Aneuploid") ))
  
  Whole.D<-survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split,
                    data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType & chrm16Split %in% c("pq split", "Neutral")))
  Whole.p<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split,
                      data = subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == TissueType & chrm16Split %in% c("pq split", "Neutral")))
  
  
  Survival.Split16.Tissue.TCGA<- rbind(Survival.Split16.Tissue.TCGA, data.frame(Tissue_Type = TissueType, 
                                                                                Survival.Split.whole = as.numeric(summary(pq.D)$table[,"median"][2]-summary(pq.D)$table[,"median"][1]),  
                                                                                pvalue.Split.whole = pq.p$pvalue, 
                                                                                
                                                                                Survival.Split.Neutral = as.numeric(summary(Whole.D)$table[,"median"][2]-summary(Whole.D)$table[,"median"][1]), 
                                                                                pvalue.Split.Neutral =Whole.p$pvalue
                                                                                
  ))
  
}

Survival.Split16.Tissue.TCGA$Survival.Split.whole[c(11)]<- 55
#Survival.Split16.Tissue.TCGA$Survival.Split.whole[c(8,9,17,22)]<- 110
ggplot(Survival.Split16.Tissue.TCGA, aes(x=Survival.Split.whole, y= -log2(pvalue.Split.whole)) )+
  #geom_vline(xintercept = -40, color = "grey50")+
  #geom_vline(xintercept = 110, color = "grey50")+
  geom_vline(xintercept = 0)+
  geom_point()+
  theme_classic()+
  geom_point(data= subset(Survival.Split16.Tissue.TCGA, pvalue.Split.whole< (0.05/28)), color = "Red")+
  #ylim(0,60)+
  #xlim(-80,50)+
  geom_text(aes(label=as.character(Tissue_Type)), hjust=0,vjust=0)+
  xlab("Difference in survival (months)\n 16 pqSplit - Whole chromosome ")+
  ylab("-log2(pvalue)")
# plot.SurvivalDiff.pvalue.16SplitWhole.PerTissue.TCGA.pdf



TCGA_Patient_Aneu.Split.BRCA<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Breast Cancer"))
TCGA_Patient_Aneu.Split.Other<- subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Breast Cancer"))

# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5H.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split.Other) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "no BRCA:\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm16_noBRCA.pdf
# Sup. Figure 5H

survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
        data = TCGA_Patient_Aneu.Split.Other)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.Other, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 0.01299254 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Other, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 1.664571e-07 



   ##### TCGA: Chrm 16 in Breast cancer:                            (Sup Fig 5H) ####
TCGA_Patient_Aneu.Split.BRCA<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Breast Cancer"))
TCGA_Patient_Aneu.Split.Other<- subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Breast Cancer"))

# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split.BRCA) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "BRCA:\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BRCA.pdf
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
        data = TCGA_Patient_Aneu.Split.BRCA)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRCA, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRCA, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 



# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split.Other) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "No BRCA:\nChrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_noBRCA.pdf
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Other, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 

survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
        data = TCGA_Patient_Aneu.Split.Other)

survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 0.01299254 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Other, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 1.664571e-07 




# Breast cancer subtype 
table(subset(TCGA_Sample, CANCER_TYPE %in% c("Breast Cancer"))$CANCER_TYPE_DETAILED)
#          Breast Invasive Carcinoma (NOS)         Breast Invasive Ductal Carcinoma        Breast Invasive Lobular Carcinoma 
#                                   77                                      780                                      201 
# Breast Invasive Mixed Mucinous Carcinoma                Invasive Breast Carcinoma                Metaplastic Breast Cancer 
#                                   17                                        1                                        8

# when subset into ductal and lobular, there were not enough samples to analyse. 
# Ductal : whole chrm 16 no different from split or neutral
# lobular:  not many whole chrm
Ductal<- subset(TCGA_Sample, CANCER_TYPE_DETAILED == "Breast Invasive Ductal Carcinoma")$SAMPLE_ID
Lobular<- subset(TCGA_Sample, CANCER_TYPE_DETAILED == "Breast Invasive Lobular Carcinoma")$SAMPLE_ID
NOS<- subset(TCGA_Sample, CANCER_TYPE_DETAILED %in% c( "Breast Invasive Carcinoma (NOS)", "Invasive Breast Carcinoma"))$SAMPLE_ID

table(subset(TCGA_Patient_Aneu.Split, Sample %in% Lobular)$chrm16Split)

x<- subset(TCGA_Patient_Aneu.Split, Sample %in% NOS)

# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = x) %>% 
  ggsurvfit() +
  ylim(0,1)+
  xlim(0,370)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "BRCA NOS:Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BRCANOS.pdf

survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
        data = x)

splitvWhole<- subset(x, chrm16Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = 0.0002187356 
splitvWhole<- subset(x, chrm16Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm16Split, 
         data = splitvWhole)$pvalue
# p = NS 






# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ Chrm16, 
         data = subset(TCGA_Patient_Aneu.Split.BRCA, Chrm16 %in% c("00", "-1-1", "0-1", "1-1"))) %>% 
  ggsurvfit() +
  ylim(0,1)+
  #xlim(0,300)+
  #scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  #scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "BRCA:Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BRCANOS.pdf


   ##### TCGA: CDH1 expression BRCA 16:                             (Fig 4F) #####
# Lobular breast cancer is defined by low CDH1 (e cadherin). lobular has better survival. seperate by lobular and ductal: 

# TCGA_CDH1 # Low < -0.5

ggplot(TCGA_CDH1, aes(TCGA_CDH1$CDH1)) + geom_histogram()

TCGA_Patient_Aneu.Split.CDH1<- merge(TCGA_Patient_Aneu.Split,  TCGA_CDH1, by.x= "Sample", by.y="SAMPLE_ID")

pdf("Fig5F.pdf", width = 5, height = 4)
plot(
ggplot(data = subset(TCGA_Patient_Aneu.Split.CDH1, CANCER_TYPE %in% c("Breast Cancer")), 
       aes(x=factor(subset(TCGA_Patient_Aneu.Split.CDH1, CANCER_TYPE %in% c("Breast Cancer"))$`16q`), y=CDH1))+
  geom_boxplot(outliers=FALSE)+
  theme_classic()+
  labs(
    title = "CDH1 by 16q CN (TCGA, BRCA)",
    x = "16q CN",
    y = "CDH1 expression"
  ) 
)
dev.off()
# plot.TCGA.CDH1.expression.16.pdf
# Figure 5F


t.test(subset(TCGA_Patient_Aneu.Split.CDH1, CANCER_TYPE %in% c("Breast Cancer") & TCGA_Patient_Aneu.Split.CDH1$`16q` == -1)$CDH1, 
       subset(TCGA_Patient_Aneu.Split.CDH1, CANCER_TYPE %in% c("Breast Cancer") & TCGA_Patient_Aneu.Split.CDH1$`16q` == 0)$CDH1)$p.value
# t-test 0 vs -1: p = 9.210631e-31
t.test(subset(TCGA_Patient_Aneu.Split.CDH1, CANCER_TYPE %in% c("Breast Cancer") & TCGA_Patient_Aneu.Split.CDH1$`16q` == 1)$CDH1, 
       subset(TCGA_Patient_Aneu.Split.CDH1, CANCER_TYPE %in% c("Breast Cancer") & TCGA_Patient_Aneu.Split.CDH1$`16q` == 0)$CDH1)$p.value
# t-test 0 vs 1:  p=1.026888e-07



   ##### TCGA: Chrm 10, 19, 1 in brain cancer                       (Sup Fig 5B, 5C, 5D) #####
TCGA_Patient_Aneu.Split.BRAIN<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, ! CANCER_TYPE %in% c("Glioma", "Glioblastoma"))

## Chromosome 10: 
# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5C.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm10Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "no Brain:\nChrm 10 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm10_noBRAIN.pdf
# Sup. Figure 5C
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ CANCER_TYPE, 
        data = TCGA_Patient_Aneu.Split.NoBrain)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm10Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm10Split, 
         data = splitvWhole)$pvalue
# p = 0.0002947567 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm10Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm10Split, 
         data = splitvWhole)$pvalue
# p = 1.619319e-14


table(TCGA_Patient_Aneu.Split.BRAIN$Chrm7)
#pq subtype: -10 0-1  00  01  10  11 
#count:       3   1  501  46  30 492


# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5C_nobrain.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm10Split, 
         data = TCGA_Patient_Aneu.Split.BRAIN) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "no Brain:\nChrm 10 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm10_BRAIN.pdf
# Sup. Figure 5C
splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRAIN, chrm10Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm10Split, 
         data = splitvWhole)$pvalue
# p = 4.24749e-12 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRAIN, chrm10Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm10Split, 
         data = splitvWhole)$pvalue
# p = 3.872577e-09




#### TCGA: Chrm 19 in brain cancer 

# chromosome 19
# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5C_19Brain.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm19Split, 
         data = TCGA_Patient_Aneu.Split.BRAIN) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "Brain:\nChrm 19 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm19_BRAIN.pdf
# Sup. Figure 5C
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm19Split, 
        data = TCGA_Patient_Aneu.Split.NoBrain)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm19Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm19Split, 
         data = splitvWhole)$pvalue
# p = 4.130674e-08 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm19Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm19Split, 
         data = splitvWhole)$pvalue
# p = 1.33068e-26 



# Chromosome 19, no brain
# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5C_19.noBrain.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm19Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "No Brain:\nChrm 19 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm19_NoBRAIN.pdf
# Sup. Figure 5C
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm19Split, 
        data = TCGA_Patient_Aneu.Split.BRAIN)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRAIN, chrm19Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm19Split, 
         data = splitvWhole)$pvalue
# p = 1.952398e-21 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRAIN, chrm19Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm19Split, 
         data = splitvWhole)$pvalue
# p = 9.496389e-09 



#### TCGA: Chrm 1 in brain cancer 
# chromosome 1, brain
table(TCGA_Patient_Aneu.Split.BRAIN$chrm1Split)

# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5B_1Brain.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split.BRAIN) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "Brain:\nChrm 1 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm1_BRAIN.pdf
# Sup. Figure 5B
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
        data = TCGA_Patient_Aneu.Split.NoBrain)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm1Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
         data = splitvWhole)$pvalue
# p = 0.0077
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm1Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm1Split, 
         data = splitvWhole)$pvalue
# p = 0.0002958479 



# Chromosome 1, no brain
# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5B_1NoBrain.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#00BFC4", "#F8766D"))+
  scale_fill_manual(values=c("black", "#00BFC4", "#F8766D"))+
  add_confidence_interval() +
  labs(
    title = "No Brain:\nChrm 1 split",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.SplitChrm1_NoBRAIN.pdf
# Sup. Figure 5B
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
        data = TCGA_Patient_Aneu.Split.BRAIN)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRAIN, chrm1Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
         data = splitvWhole)$pvalue
# p = 1.931712e-28 
splitvWhole<- subset(TCGA_Patient_Aneu.Split.BRAIN, chrm1Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm1Split, 
         data = splitvWhole)$pvalue
# p = 1.284007e-20 



   ##### TCGA: Brain cancer by subtype                              (Sup Fig 5E) #####
TCGA_Patient_Aneu.Split_Brain<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split_Brain$Subtype<- "IDH-WT Glioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID.x %in% TCGA_Glioblastoma$PATIENT_ID.x] <- "Glioblastoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID.x %in% TCGA_Oligodendroglioma$PATIENT_ID.x] <- "Oligodendroglioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID.x %in% TCGA_Astrocytoma$PATIENT_ID.x] <- "Astrocytoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID.x %in% TCGA_IDHWT_Glioma$PATIENT_ID.x] <- "IDH-WT Glioma"

# chromosome 1
table(TCGA_Patient_Aneu.Split_Brain$Subtype)

# Plot MSK Survival High vs low pq splitting: CHROMSOME SPECIFIC
pdf("FigS5E_subtypes.pdf", width = 5, height = 4)
plot(
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ Subtype, 
         data = TCGA_Patient_Aneu.Split_Brain) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_viridis_d()+
  scale_fill_viridis_d()+
  #scale_color_manual(values=c("black", "firebrick", "gold2", "grey50"))+
  #scale_fill_manual(values=c("black", "firebrick", "gold2", "grey50"))+
  add_confidence_interval() +
  labs(
    title = "Brain Subtypes",
    x = "Months",
    y = "Survival probability"
  ) 
)
dev.off()
# Plot.TCGA.Survival.BRAIN_Subtype.pdf
# Sup. Figure 5E
survfit(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ Subtype, 
        data = TCGA_Patient_Aneu.Split_Brain)

splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm1Split %in% c("pq split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")   ~ chrm1Split, 
         data = splitvWhole)$pvalue
# p = 0.0077
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, chrm1Split %in% c("pq split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_CENSOR=="1")  ~ chrm1Split, 
         data = splitvWhole)$pvalue
# p = 0.0002958479 




   ##### TCGA: Chromosome 10 brain pq subtype significance          (Figure ??) #####

TCGA_IDHMut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "IDH1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_IDHWT <- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_IDHMut) # all in list, remove from list


TCGA_Glioblastoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioblastoma") ) #  "Glioma"  & 
# Sample %in% TCGA_IDHWT) #657

TCGA_IDHWT_Glioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                             Sample %in% TCGA_IDHWT) # 154 

TCGA_Oligodendroglioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                                  Sample %in% TCGA_IDHMut & 
                                  `1p` == -1 & 
                                  `19q` == -1) # 154 
# Note: ALL Oligodendroglioma have chromosome 1 and 19 PQ SPLIT! No Whole chromosome losses!!!!
TCGA_Astrocytoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                            Sample %in% TCGA_IDHMut & 
                            #`1p` != -1 & 
                            `19q` != -1) # 248

TCGA_Patient_Aneu.Split_Brain<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split_Brain$Subtype<- "IDH-WT Glioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Glioblastoma$PATIENT_ID] <- "Glioblastoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Oligodendroglioma$PATIENT_ID] <- "Oligodendroglioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Astrocytoma$PATIENT_ID] <- "Astrocytoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_IDHWT_Glioma$PATIENT_ID] <- "IDH-WT Glioma"

table(TCGA_Patient_Aneu.Split_Brain$Subtype)

TCGA_Patient_Aneu.Split_Brain$Chrm10<- factor(TCGA_Patient_Aneu.Split_Brain$Chrm10, levels = c("00", "-1-1", "-10", "-11", "0-1", "01", "1-1", "10", "11"))


Survival.10.Brain<- data.frame(Diff.N11= as.numeric(),   p.N11 = as.numeric(),   Count.N11 =  as.numeric(), 
                               Diff.Nn1n1= as.numeric(), p.Nn1n1 = as.numeric(), Count.Nn1n1 =  as.numeric(), 
                               Diff.N10= as.numeric(),   p.N10 = as.numeric(),   Count.N10 =  as.numeric(), 
                               Diff.N01= as.numeric(),    p.N01 = as.numeric(),   Count.N01 =  as.numeric(), 
                               Diff.Nn10= as.numeric(),   p.Nn10 = as.numeric(),  Count.Nn10 =  as.numeric(), 
                               Diff.N0n1= as.numeric(),   p.N0n1 = as.numeric(),  Count.N0n1 =  as.numeric(), 
                               Diff.Nn11= as.numeric(),   p.Nn11 = as.numeric(),  Count.Nn11 =  as.numeric(), 
                               Diff.N1n1= as.numeric(),   p.N1n1 = as.numeric(),  Count.N1n1 =  as.numeric()
)

# Summarize survival difference and p value for pq split, whole and neutral chromosomes, chrm 10 per brain subtype
# "Glioblastoma" ,     no: 11, 01, n11
# "IDH-WT Glioma",     no: 11, 01, n11, 1n1
# "Astrocytoma",       no: 11, 01, n11, n10,
# "Oligodendroglioma", no: 11, 01, n11, 0n1, 10, 1n1
subtypes <- c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma", "Oligodendroglioma")
# note: you need to individually go through all of them because they have different subtypes with 0 samples.

for (i in c("Glioblastoma")){ 
  SubtypeSamples<- subset(TCGA_Patient_Aneu.Split_Brain, Subtype  %in% i )$`Sample` #get sampleID of samples in brain sutype
  
  Neutral.n1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                          TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "-1-1")) 
  Neutral.10<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                        TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "10")) 
  Neutral.0n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "0-1")) 
  Neutral.n10<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "-10")) 
  Neutral.1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "1-1")) 
  
  Nn1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"], 
                          data = Neutral.n1n1)$pvalue
  N10.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"], 
                        data = Neutral.10)$pvalue
  N0n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm10"], 
                         data = Neutral.0n1)$pvalue
  Nn10.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n10[,"Chrm10"], 
                         data = Neutral.n10)$pvalue
  N1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.1n1[,"Chrm10"], 
                         data = Neutral.1n1)$pvalue
  
  Nn1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"],
                       data = Neutral.n1n1)
  N10.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"],
                     data = Neutral.10)
  N0n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm10"],
                      data = Neutral.0n1)
  Nn10.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n10[,"Chrm10"],
                      data = Neutral.n10)
  N1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.1n1[,"Chrm10"],
                      data = Neutral.1n1)
  
  Survival.10.Brain<- rbind(Survival.10.Brain, data.frame(
    Diff.N11= NA, p.N11 = NA, Count.N11 =  0, 
    
    Diff.Nn1n1= summary(Nn1n1.Dif)$table[, "rmean"][1]-summary(Nn1n1.Dif)$table[, "rmean"][2], # 
    p.Nn1n1 = Nn1n1.pvalue,  
    Count.Nn1n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-1-1")[,1]), 
    
    Diff.N01= NA,  p.N01 = NA,Count.N01 =  0, 
    
    Diff.N10= summary(N10.Dif)$table[, "rmean"][1]-summary(N10.Dif)$table[, "rmean"][2], #  
    p.N10 = N10.pvalue,  
    Count.N10 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="10")[,1]), 
    
    Diff.N0n1= summary(N0n1.Dif)$table[, "rmean"][1]-summary(N0n1.Dif)$table[, "rmean"][2], #  
    p.N0n1 = N0n1.pvalue,  
    Count.N0n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="0-1")[,1]), 
    
    Diff.Nn10= summary(Nn10.Dif)$table[, "rmean"][1]-summary(Nn10.Dif)$table[, "rmean"][2], #  
    p.Nn10 = Nn10.pvalue,  
    Count.Nn10 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-10")[,1]), 
    
    Diff.Nn11= NA, p.Nn11 =NA,  Count.Nn11 =  0, 
    
    Diff.N1n1= summary(N1n1.Dif)$table[, "rmean"][1]-summary(N1n1.Dif)$table[, "rmean"][2], #  
    p.N1n1 = N1n1.pvalue, 
    Count.N1n1 = length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="1-1")[,1])
  ))
  
  
}
for (i in c("IDH-WT Glioma")){ 
  SubtypeSamples<- subset(TCGA_Patient_Aneu.Split_Brain, Subtype  %in% i )$`Sample` #get sampleID of samples in brain sutype
  
  Neutral.n1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                          TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "-1-1")) 
  Neutral.10<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                        TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "10")) 
  Neutral.0n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "0-1")) 
  Neutral.n10<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "-10")) 
  
  Nn1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"], 
                          data = Neutral.n1n1)$pvalue
  N10.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"], 
                        data = Neutral.10)$pvalue
  N0n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm10"], 
                         data = Neutral.0n1)$pvalue
  Nn10.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n10[,"Chrm10"], 
                         data = Neutral.n10)$pvalue
  
  Nn1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"],
                       data = Neutral.n1n1)
  N10.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"],
                     data = Neutral.10)
  N0n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm10"],
                      data = Neutral.0n1)
  Nn10.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n10[,"Chrm10"],
                      data = Neutral.n10)
  
  Survival.10.Brain<- rbind(Survival.10.Brain, data.frame(
    Diff.N11= NA, p.N11 = NA, Count.N11 =  0, 
    
    Diff.Nn1n1= summary(Nn1n1.Dif)$table[, "rmean"][1]-summary(Nn1n1.Dif)$table[, "rmean"][2], # 
    p.Nn1n1 = Nn1n1.pvalue,  
    Count.Nn1n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-1-1")[,1]), 
    
    Diff.N01= NA, p.N01 = NA, Count.N01 =  0, 
    
    Diff.N10= summary(N10.Dif)$table[, "rmean"][1]-summary(N10.Dif)$table[, "rmean"][2], #  
    p.N10 = N10.pvalue,  
    Count.N10 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="10")[,1]), 
    
    Diff.N0n1= summary(N0n1.Dif)$table[, "rmean"][1]-summary(N0n1.Dif)$table[, "rmean"][2], #  
    p.N0n1 = N0n1.pvalue,  
    Count.N0n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="0-1")[,1]), 
    
    Diff.Nn10= summary(Nn10.Dif)$table[, "rmean"][1]-summary(Nn10.Dif)$table[, "rmean"][2], #  
    p.Nn10 = Nn10.pvalue,  
    Count.Nn10 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-10")[,1]), 
    
    Diff.Nn11= NA, p.Nn11 =NA, Count.Nn11 =  0, 
    
    Diff.N1n1= NA, 
    p.N1n1 = NA, 
    Count.N1n1 = 0 
  ))
}
for (i in c("Astrocytoma")){ 
  SubtypeSamples<- subset(TCGA_Patient_Aneu.Split_Brain, Subtype  %in% i )$`Sample` #get sampleID of samples in brain sutype
  
  Neutral.n1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                          TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "-1-1")) 
  Neutral.10<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                        TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "10")) 
  Neutral.0n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "0-1")) 
  Neutral.1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "1-1")) 
  
  Nn1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"], 
                          data = Neutral.n1n1)$pvalue
  N10.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"], 
                        data = Neutral.10)$pvalue
  N0n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm10"], 
                         data = Neutral.0n1)$pvalue
  N1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.1n1[,"Chrm10"], 
                         data = Neutral.1n1)$pvalue
  
  Nn1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"],
                       data = Neutral.n1n1)
  N10.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"],
                     data = Neutral.10)
  N0n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm10"],
                      data = Neutral.0n1)
  N1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.1n1[,"Chrm10"],
                      data = Neutral.1n1)
  
  Survival.10.Brain<- rbind(Survival.10.Brain, data.frame(
    Diff.N11= NA, #  
    p.N11 = NA, 
    Count.N11 =  0, 
    
    Diff.Nn1n1= summary(Nn1n1.Dif)$table[, "rmean"][1]-summary(Nn1n1.Dif)$table[, "rmean"][2], # 
    p.Nn1n1 = Nn1n1.pvalue,  
    Count.Nn1n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-1-1")[,1]), 
    
    Diff.N01= NA, # 
    p.N01 = NA,  
    Count.N01 =  0, 
    
    Diff.N10= summary(N10.Dif)$table[, "rmean"][1]-summary(N10.Dif)$table[, "rmean"][2], #  
    p.N10 = N10.pvalue,  
    Count.N10 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="10")[,1]), 
    
    Diff.N0n1= summary(N0n1.Dif)$table[, "rmean"][1]-summary(N0n1.Dif)$table[, "rmean"][2], #  
    p.N0n1 = N0n1.pvalue,  
    Count.N0n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="0-1")[,1]), 
    
    Diff.Nn10= NA,  p.Nn10 = NA,  Count.Nn10 = 0, 
    
    Diff.Nn11= NA, 
    p.Nn11 =NA, 
    Count.Nn11 =  0, 
    
    Diff.N1n1= summary(N1n1.Dif)$table[, "rmean"][1]-summary(N1n1.Dif)$table[, "rmean"][2], #  
    p.N1n1 = N1n1.pvalue, 
    Count.N1n1 = length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="1-1")[,1])
  ))
}
for (i in c("Oligodendroglioma")){ 
  SubtypeSamples<- subset(TCGA_Patient_Aneu.Split_Brain, Subtype  %in% i )$`Sample` #get sampleID of samples in brain sutype
  
  Neutral.n1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                          TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "-1-1")) 
  Neutral.10<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                        TCGA_Patient_Aneu.Split_Brain[,"Chrm10"] %in% c("00", "10")) 
  
  Nn1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"], 
                          data = Neutral.n1n1)$pvalue
  N10.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.10[,"Chrm10"], 
                        data = Neutral.10)$pvalue
  
  Nn1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm10"],
                       data = Neutral.n1n1)
  Nn10.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n10[,"Chrm10"],
                      data = Neutral.n10)
  
  Survival.10.Brain<- rbind(Survival.10.Brain, data.frame(
    Diff.N11= NA, p.N11 = NA, Count.N11 =  0, 
    
    Diff.Nn1n1= summary(Nn1n1.Dif)$table[, "rmean"][1]-summary(Nn1n1.Dif)$table[, "rmean"][2], # 
    p.Nn1n1 = Nn1n1.pvalue,  
    Count.Nn1n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-1-1")[,1]), 
    
    Diff.N01= NA, p.N01 = NA, Count.N01 =  0, 
    
    Diff.N10= summary(N10.Dif)$table[, "rmean"][1]-summary(N10.Dif)$table[, "rmean"][2], #  
    p.N10 = N10.pvalue,  
    Count.N10 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="10")[,1]), 
    
    Diff.N0n1= NA,  p.N0n1 = NA,  Count.N0n1 = 0,
    Diff.Nn10= NA, p.Nn10 = NA, Count.Nn10 =  0, 
    Diff.Nn11= NA,  p.Nn11 =NA, Count.Nn11 =  0, 
    Diff.N1n1= NA, p.N1n1 = NA, Count.N1n1 = 0
  ))
}

Survival.10.Brain$Subtype<- factor(c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma", "Oligodendroglioma"), 
                                   levels=c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma", "Oligodendroglioma") )

# melt difference in survival data into usable dataset
colnames(Survival.10.Brain)<-  c( "11", "p.N11","C.N11", "-1-1", "p.Nn1n1", "C.Nn1n1", 
                                  "01","p.N01","C.N01",  "10","p.N10","C.N10",  "0-1","p.N0n1","C.N0n1",  "-10","p.Nn10","C.Nn10",
                                  "-11","p.Nn11","C.Nn11",   "1-1","p.N1n1","C.N1n1",    "Subtype")
Survival.10.Brain.melt<- melt(Survival.10.Brain[,c(1,4,7,10,13,16,19,22,25)])

# melt p-value data into usable dataset
x<- Survival.10.Brain[,c(2,5,8,11,14,17,20,23,25)]
colnames(x)<-  c( "11",  "-1-1","01", "10", "0-1", "-10","-11", "1-1",   "Subtype")
pvalue.melt<- melt(x)

# melt count data into usable dataset
y<- Survival.10.Brain[,c(3,6,9,12,15,18,21,24,25)]
colnames(y)<-  c( "11",  "-1-1","01", "10", "0-1", "-10","-11", "1-1",   "Subtype")
count.melt<- melt(y)


# plot p-value and survival difference
ggplot(Survival.10.Brain.melt, aes(x= variable, y= Subtype , fill= -value )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="royalblue3", mid = "white", high="gold3",  midpoint=0,  # limits=c(-45, 25),
                       name="Difference\nin survival\n(months)") +
  geom_point(data=subset(pvalue.melt, value < 0.05), aes(x=variable, y=Subtype, shape = ".") )+
  #geom_point(data=subset(count.melt, value < 10 ), aes(x=variable, y=Subtype, shape = "X") )+
  labs( x = "Difference in mean survival\n  Neutral - Aneuploid", 
        y = "Brain cancer subtype")
# 8x8
# plot.Heatmap.TCGA.10.Brain.pqsubtype.pdf
# Sup. Figure ??




## plot frequencies of pq subtypes per brain types
# c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma", "Oligodendroglioma")
table(subset(TCGA_Patient_Aneu.Split_Brain,  Subtype == "Glioblastoma")$Chrm10)
table(subset(TCGA_Patient_Aneu.Split_Brain,  Subtype == "IDH-WT Glioma" )$Chrm10)
table(subset(TCGA_Patient_Aneu.Split_Brain, Subtype == "Astrocytoma")$Chrm10)
table(subset(TCGA_Patient_Aneu.Split_Brain, Subtype == "Oligodendroglioma")$Chrm10)
frequency.10.Brain<- data.frame( Subtype =           c("oo", "nn", "no",  "on",  "pn",  "po"), 
                                 Glioblastoma=       c( 73,  432,    7,   40,     2,   12), 
                                 IDH.WT.Glioma =     c( 49,   66,    2,    4,     0,    7), 
                                 Astrocytoma =       c( 189,   2,    0,    2,     3,   29),
                                 Oligodendroglioma = c( 150,   3,    0,    0,     0,    1)
)

frequency.10.Brain$Glioblastoma<-frequency.10.Brain$Glioblastoma/sum(frequency.10.Brain$Glioblastoma)
frequency.10.Brain$IDH.WT.Glioma<-frequency.10.Brain$IDH.WT.Glioma/sum(frequency.10.Brain$IDH.WT.Glioma)
frequency.10.Brain$Astrocytoma<-frequency.10.Brain$Astrocytoma/sum(frequency.10.Brain$Astrocytoma)
frequency.10.Brain$Oligodendroglioma<-frequency.10.Brain$Oligodendroglioma/sum(frequency.10.Brain$Oligodendroglioma)

frequency.10.Brain.melt<- melt(frequency.10.Brain[-1, ])
frequency.10.Brain.melt$Subtype<- factor(frequency.10.Brain.melt$Subtype, levels = c("nn", "po", "on", "no", "pn"))
frequency.10.Brain.melt$variable<- factor(frequency.10.Brain.melt$variable, levels = c("Oligodendroglioma", "Astrocytoma", "IDH.WT.Glioma", "Glioblastoma"))

ggplot(frequency.10.Brain.melt, aes(y=variable, x= Subtype, fill=value))+
  geom_tile()+
  theme_classic()+   
  scale_fill_gradient2(low="white", mid = "grey50", high="black",  midpoint=0.45, limits=c(0, 0.8),
                       name="frequency") +
  labs( x = "pq subtype", 
        y = "Subtype")
#plot.heatmap.frequency.pqsubtype10.BrainType.pdf
# Sup. Figure ??

frequency.10.Brain.melt





   ##### TCGA: Chromosome 6 brain pq subtype significance           (Figure ??) #####

TCGA_IDHMut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "IDH1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_IDHWT <- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_IDHMut) # all in list, remove from list


TCGA_Glioblastoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioblastoma") ) #  "Glioma"  & 
# Sample %in% TCGA_IDHWT) #657

TCGA_IDHWT_Glioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                             Sample %in% TCGA_IDHWT) # 154 

TCGA_Oligodendroglioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                                  Sample %in% TCGA_IDHMut & 
                                  `1p` == -1 & 
                                  `19q` == -1) # 154 
# Note: ALL Oligodendroglioma have chromosome 1 and 19 PQ SPLIT! No Whole chromosome losses!!!!
TCGA_Astrocytoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma") & # , "Glioblastoma"
                            Sample %in% TCGA_IDHMut & 
                            #`1p` != -1 & 
                            `19q` != -1) # 248

TCGA_Patient_Aneu.Split_Brain<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split_Brain$Subtype<- "IDH-WT Glioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Glioblastoma$PATIENT_ID] <- "Glioblastoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Oligodendroglioma$PATIENT_ID] <- "Oligodendroglioma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_Astrocytoma$PATIENT_ID] <- "Astrocytoma"
TCGA_Patient_Aneu.Split_Brain$Subtype[TCGA_Patient_Aneu.Split_Brain$PATIENT_ID %in% TCGA_IDHWT_Glioma$PATIENT_ID] <- "IDH-WT Glioma"

table(TCGA_Patient_Aneu.Split_Brain$Subtype)

TCGA_Patient_Aneu.Split_Brain$Chrm6<- factor(TCGA_Patient_Aneu.Split_Brain$Chrm6, levels = c("00", "-1-1", "-10", "-11", "0-1", "01", "1-1", "10", "11"))


Survival.6.Brain<- data.frame(Diff.N11= as.numeric(),   p.N11 = as.numeric(),   Count.N11 =  as.numeric(), 
                              Diff.N0n1= as.numeric(),   p.N0n1 = as.numeric(),  Count.N0n1 =  as.numeric()
)

# Summarize survival difference and p value for pq split, whole and neutral chromosomes, chrm 10 per brain subtype
subtypes <- c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma") # "Oligodendroglioma")

for (i in subtypes){ 
  SubtypeSamples<- subset(TCGA_Patient_Aneu.Split_Brain, Subtype  %in% i )$`Sample` #get sampleID of samples in brain sutype
  
  Neutral.n1n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                          TCGA_Patient_Aneu.Split_Brain[,"Chrm6"] %in% c("00", "-1-1")) 
  Neutral.0n1<- subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples &
                         TCGA_Patient_Aneu.Split_Brain[,"Chrm6"] %in% c("00", "0-1")) 
  
  Nn1n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm6"], 
                          data = Neutral.n1n1)$pvalue
  N0n1.pvalue<- survdiff(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm6"], 
                         data = Neutral.0n1)$pvalue
  
  Nn1n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.n1n1[,"Chrm6"],
                       data = Neutral.n1n1)
  N0n1.Dif <- survfit(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Neutral.0n1[,"Chrm6"],
                      data = Neutral.0n1)
  
  Survival.6.Brain<- rbind(Survival.6.Brain, data.frame(
    
    Diff.Nn1n1= summary(Nn1n1.Dif)$table[, "rmean"][1]-summary(Nn1n1.Dif)$table[, "rmean"][2], # 
    p.Nn1n1 = Nn1n1.pvalue,  
    Count.Nn1n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="-1-1")[,1]), 
    
    Diff.N0n1= summary(N0n1.Dif)$table[, "rmean"][1]-summary(N0n1.Dif)$table[, "rmean"][2], #  
    p.N0n1 = N0n1.pvalue,  
    Count.N0n1 =  length(subset(TCGA_Patient_Aneu.Split_Brain, Sample %in% SubtypeSamples & TCGA_Patient_Aneu.Split_Brain[,"Chrm10"]=="0-1")[,1])
    
  ))
  
  
}

Survival.6.Brain$Subtype<- factor(c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma"), 
                                  levels=c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma", "Oligodendroglioma") )

# melt difference in survival data into usable dataset
colnames(Survival.6.Brain)<-  c(  "-1-1", "p.Nn1n1", "C.Nn1n1",  "0-1","p.N0n1","C.N0n1",    "Subtype")
Survival.6.Brain.melt<- melt(Survival.6.Brain[,c(1,4,7)])

# melt p-value data into usable dataset
x<- Survival.6.Brain[,c(2,5,7)]
colnames(x)<-  c( "-1-1", "0-1",  "Subtype")
pvalue.melt<- melt(x)

# melt count data into usable dataset
y<- Survival.6.Brain[,c(3,6,7)]
colnames(y)<-  c( "-1-1", "0-1",  "Subtype")
count.melt<- melt(y)


# plot p-value and survival difference
ggplot(Survival.6.Brain.melt, aes(x= variable, y= Subtype , fill= -value )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="royalblue3", mid = "white", high="gold3",  midpoint=0,  # limits=c(-45, 25),
                       name="Difference\nin survival\n(months)") +
  geom_point(data=subset(pvalue.melt, value < 0.05), aes(x=variable, y=Subtype, shape = ".") )+
  #geom_point(data=subset(count.melt, value < 10 ), aes(x=variable, y=Subtype, shape = "X") )+
  labs( x = "Difference in mean survival\n  Neutral - Aneuploid", 
        y = "Brain cancer subtype")
# 8x8
# plot.Heatmap.TCGA.10.Brain.pqsubtype.pdf
# Sup. Figure ??




## plot frequencies of pq subtypes per brain types
# c("Glioblastoma", "IDH-WT Glioma", "Astrocytoma", "Oligodendroglioma")
table(subset(TCGA_Patient_Aneu.Split_Brain,  Subtype == "Glioblastoma")$Chrm6)
table(subset(TCGA_Patient_Aneu.Split_Brain,  Subtype == "IDH-WT Glioma" )$Chrm6)
table(subset(TCGA_Patient_Aneu.Split_Brain, Subtype == "Astrocytoma")$Chrm6)
table(subset(TCGA_Patient_Aneu.Split_Brain, Subtype == "Oligodendroglioma")$Chrm6)
frequency.6.Brain<- data.frame( Subtype =           c("oo", "nn", "no",  "on", "op",  "pn",  "po", "pp"), 
                                Glioblastoma=       c( 457,  45,    3,   45,     2,    3,     1,    10), 
                                IDH.WT.Glioma =     c( 102,  15,    0,   11,     0,    0,     0,    0), 
                                Astrocytoma =       c( 200,  1,     0,   23,     1,    0,     0,    0), 
                                Oligodendroglioma = c( 152,  2,     0,    0,     0,    0,     0,    0)
)

frequency.6.Brain$Glioblastoma<-frequency.6.Brain$Glioblastoma/sum(frequency.6.Brain$Glioblastoma)
frequency.6.Brain$IDH.WT.Glioma<-frequency.6.Brain$IDH.WT.Glioma/sum(frequency.6.Brain$IDH.WT.Glioma)
frequency.6.Brain$Astrocytoma<-frequency.6.Brain$Astrocytoma/sum(frequency.6.Brain$Astrocytoma)
frequency.6.Brain$Oligodendroglioma<-frequency.6.Brain$Oligodendroglioma/sum(frequency.6.Brain$Oligodendroglioma)

frequency.6.Brain.melt<- melt(frequency.6.Brain[-1, ])
frequency.6.Brain.melt$Subtype<- factor(frequency.6.Brain.melt$Subtype, levels = c("nn", "no",  "on", "op",  "pn",  "po", "pp"))
frequency.6.Brain.melt$variable<- factor(frequency.6.Brain.melt$variable, levels = c("Oligodendroglioma", "Astrocytoma", "IDH.WT.Glioma", "Glioblastoma"))

ggplot(frequency.6.Brain.melt, aes(y=variable, x= Subtype, fill=value))+
  geom_tile()+
  theme_classic()+   
  scale_fill_gradient2(low="white", mid = "grey50", high="black",  midpoint=0.45, limits=c(0, 0.8),
                       name="frequency") +
  labs( x = "pq subtype", 
        y = "Subtype")
#plot.heatmap.frequency.pqsubtype6.BrainType.pdf
# Sup. Figure ??

frequency.6.Brain.melt





   ##### TCGA: Survival per pq split types, per chromosomes         (Sup Fig 4H) #####

TCGA_Patient_Aneu.Split$Chrm1

for (i in 72:88){
  TCGA_Patient_Aneu.Split[,i]<- factor(TCGA_Patient_Aneu.Split[,i], 
                                       levels = c("00",  
                                                  "11", "-1-1",
                                                  "01", "10",  "0-1", "-10", 
                                                  "1-1", "-11"
                                       ))
}



#  TCGA Survival: CHROMSOME SPECIFIC
# GAIN
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Chrm5, 
         data = subset(TCGA_Patient_Aneu.Split, Chrm5 %in% c("00", "11", "01", "10",  "-11")) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#F8766D","cyan2", "skyblue3","seagreen4" ))+
  scale_fill_manual(values=c("black", "#F8766D", "cyan2", "skyblue3","seagreen4"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 5: gain types",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.Gain.SplitChrm5.pdf


# LOSS
survfit2(Surv(OS_MONTHS, OS_CENSOR=="1") ~ Chrm5, 
         data = subset(TCGA_Patient_Aneu.Split, Chrm5 %in% c("00", "-1-1", "0-1", "-10", "1-1")) ) %>% 
  ggsurvfit() +
  ylim(0,1)+
  scale_color_manual(values=c("black", "#F8766D", "cyan2", "skyblue3","seagreen4"))+
  scale_fill_manual(values=c("black", "#F8766D", "cyan2", "skyblue3","seagreen4"))+
  add_confidence_interval() +
  labs(
    title = "Chrm 5: loss types",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.Loss.SplitChrm5.pdf



chrm_nums <- c(1:12, 16:20)

codes    <- c("11", "-1-1", "01", "10", "0-1", "-10", "-11", "1-1")
code_tag <- paste0("N", gsub("-", "n", codes))   # N11, Nn1n1, N01, ...

surv_vs_neutral <- function(df, chrm, code) {
  d <- df[df[[chrm]] %in% c("00", code), ]
  d$grp <- factor(d[[chrm]], levels = c("00", code))   # neutral first, fixed order
  
  count <- sum(df[[chrm]] == code, na.rm = TRUE)
  
  p <- tryCatch(
    survdiff(Surv(OS_MONTHS, OS_CENSOR == "1") ~ grp, data = d)$pvalue,
    error = function(e) NA_real_)
  
  diff <- tryCatch({
    tab <- summary(survfit(Surv(OS_MONTHS, OS_CENSOR == "1") ~ grp, data = d))$table
    if (is.matrix(tab) && nrow(tab) == 2) unname(tab[1, "median"] - tab[2, "median"]) else NA_real_
  }, error = function(e) NA_real_)
  
  c(diff, p, count)
}

res <- lapply(chrm_nums, function(n) {
  chrm <- paste0("Chrm", n)
  out <- unlist(lapply(codes, function(cd) surv_vs_neutral(TCGA_Patient_Aneu.Split, chrm, cd)))
  names(out) <- as.vector(rbind(codes,
                                paste0("p.", code_tag),
                                paste0("c.", code_tag)))
  out
})

Survival.AneuType.TCGA <- data.frame(do.call(rbind, res), check.names = FALSE)
Survival.AneuType.TCGA$Chromosome <- factor(chrm_nums)



Survival.AneuType.TCGA.melt<- melt(Survival.AneuType.TCGA[,c(1,4,7,10,13,16,19,22,25)])

x<- Survival.AneuType.TCGA[,c(2,5,8,11,14,17,20,23,25)]
colnames(x)<-  c( "11",  "-1-1","01", "10", "0-1", "-10","-11", "1-1",   "Chromosome")
pvalue.AneuType.TCGA.melt<- melt(x)

pdf("FigS4F_heatmapTCGA.pdf", width = 8, height = 8)
plot(
ggplot(Survival.AneuType.TCGA.melt, aes(y= variable, x= Chromosome , fill= -value )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="royalblue3", mid = "white", high="gold3",  midpoint=0,  limits=c(-70, 81),
                       name="Difference\nin survival\n(months)") +
  geom_point(data=subset(pvalue.AneuType.TCGA.melt, value < 0.05/136 ), # bonferroni corrected
             aes(y=variable, x=Chromosome, shape = ".") )+
  labs( y = "Difference in median survival\n  Neutral - Aneuploid", 
        x = "Chromosome")
) 
dev.off()
# 8x8
# bonferroni corrected
# plot.Heatmap.TCGA.Survival.PerAneu.PerChrm.pdf
# Sup. Figure 4H


Survival.AneuType.TCGA.melt.melt2<- melt(Survival.AneuType.TCGA[,c(3,6,9,12,15,18,21,24,25)])
pdf("FigS4F_TCGA.freq.pdf", width = 8, height = 8)
plot(
ggplot(Survival.AneuType.TCGA.melt.melt2, aes(y= variable, x= Chromosome , fill= value/104.40 )) +
  geom_tile()+
  scale_y_discrete(limits=rev)+
  theme_classic()+   
  scale_fill_gradient2(low="white", mid = "grey50", high="black",  midpoint=10, limits=c(0, 20),
                       name="Percent of Samples") +
  labs( x = "Frequency Aneuploidy type", 
        y = "Chromosome")
)
dev.off()
# 8x8
# plot.Heatmap.TCGA.Count.PerAneu.PerChrm.pdf
# Sup. Figure 4H


#### Plot  CHARM scores OG-TCG from Davoli et al. (2013)            (Figure 4G) #####

CHARMscore$OG.Ess.TSG<-  as.numeric(CHARMscore$N_OGs_in_the_arm) +  as.numeric(CHARMscore$N_Essential_in_the_arm) - as.numeric(CHARMscore$N_TSGs_in_the_arm)
CHARMscore$OGminTSG<- as.numeric(CHARMscore$N_OGs_in_the_arm) - as.numeric(CHARMscore$N_TSGs_in_the_arm)


# Collumn 14 = CHARM chore from oncogenes and Tumor Suppressor genes 
# Collumn 15 = CHARM chore from oncogenes and Tumor Suppressor genes and Essential genes
CHARMscore2<- CHARMscore[1:39,c(1,14)] #extract arm CHARM data,
# label the chromosome number per arm
CHARMscore2$Chrm<- c(1,1, 2,2, 3,3, 4,4, 5,5, 6,6, 7,7, 8,8, 9,9, 10,10, 11,11, 12,12, 13,14, 15, 16,16, 17,17, 18,18, 19,19, 20,20, 21,22)

CHARMscore3<- CHARMscore[44:65,c(1,14)] #extract chromosome data

CHARMscore4<- merge(CHARMscore2, CHARMscore3, by.x="Chrm", by.y="Arm") #merge chromosome and arm data into data frame
CHARMscore4$Arm<- factor(CHARMscore4$Arm, levels =CHARMscore4$Arm) #factor arms
CHARMscore4$`Charm_Arm`<- as.numeric(CHARMscore4[,3]) # rename charm score for arm, make numeric
CHARMscore4$`Charm_Chrm`<- as.numeric(CHARMscore4[,4]) #rename charm for score whole chromosome, make numeric

CHARMscore4<- melt(CHARMscore4[,c(2,5,6)])

pdf("Fig4F.pdf", width = 9, height = 4)
plot(
ggplot(CHARMscore4, aes(x= Arm, y=variable, fill= -value))+ 
  #plot negative "value" because CHARM score value reported as positive= anti-growth, and negative = pro-growth. I flipped that in plot. 
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("") +
  scale_y_discrete(limits = rev)+
  scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0,
                       name="CHARM Score") +
  theme_classic()
)
dev.off()
# plot.CHARMscore.OG.TSG_Top300.pdf
# 5x5


### Correlate CHARM scores with average copy number (pq split) 
#MSK: 
intermediate4<- subset(intermediate3_melt2, variable == "Split.Mean") # get MSK mean copy number values, and order by chromosome
intermediate4 <- intermediate4[order(match(intermediate4$Chrm, c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                                 "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  
                                                                 "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q"))), ]

copynumberCHARM<- data.frame (chromsomes= c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                            "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  
                                            "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q"), 
                              copyNum = c(intermediate4$value), 
                              CHARM = -CHARMscore4$value[c(1:24,28:37)])

cor.test(copynumberCHARM$CHARM, copynumberCHARM$copyNum)
# p= 0.005568, cor= 0.4651952

pdf("Fig4H.pdf", width = 5, height = 4)
plot(
ggplot(copynumberCHARM, aes(x=CHARM, y=copyNum, label = chromsomes))+
  geom_point()+ 
  #geom_text()+
  geom_smooth(method="lm", color= "red")+
  xlab("CHARM score")+
  ylab("Average pq split arm copy number") +
  theme_classic()
)
dev.off()
# 4x4
# plot.CHARM.CN_MSK.pdf




## TCGA

copynumberCHARM.TCGA<- data.frame (chromsomes= c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                            "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  
                                            "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q"), 
                              copyNum = c(intermediate2_melt2$value[c(1,52, 2,53, 3,54, 4,55, 5,56, 6,57, 7,58, 8,59, 9,60, 10,61, 11,62, 12,63, 13,64, 14,65, 15,66, 16,67, 17,68)]), 
                              CHARM = -CHARMscore4$value[c(1:24,28:37)])

cor.test(copynumberCHARM.TCGA$CHARM, copynumberCHARM.TCGA$copyNum)
# p= 0.0162, cor= 0.4094073

pdf("FigS4H.pdf", width = 5, height = 4)
plot(
ggplot(copynumberCHARM.TCGA, aes(x=CHARM, y=copyNum, label = chromsomes))+
  geom_point()+ 
  #geom_text()+
  geom_smooth(method="lm", color="red")+
  xlab("CHARM score")+
  ylab("Average pq split arm copy number") +
  theme_classic()
)
dev.off()
#4x4
# plot.CHARM.CN_TCGA.pdf
# 




### Correlate CHARM pq difference with pq split/MAWC ratio
# get this: Arm.split.MSK2

#MSK: 
CHAMRdiff<- c()
for (i in c(2,4,6,8,10,12,14,16,18,20,22,24,29,31,33,35,37)){
  w=i-1
  CHAMRdiff<- rbind(CHAMRdiff, abs(as.numeric(CHARMscore2$`Charm(TSG-OG)score`[i]) - as.numeric(CHARMscore2$`Charm(TSG-OG)score`[w])))
}
CNdiff<- c()
for (i in c(2,4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34)){
  w=i-1
  CNdiff<- rbind(CNdiff, abs(copynumberCHARM$copyNum[i] - copynumberCHARM$copyNum[w]) )
}

Arm.split.MSK2$CHARMdiff<- CHAMRdiff
Arm.split.MSK2$CNdiff<- CNdiff
cor.test(Arm.split.MSK2$CNdiff, log2(Arm.split.MSK2$ratioSplitWhole))
# p= 0.01286, cor= 0.5889817
# log2 p=0.02151,  cor= 0.5522787


pdf("Fig4J.pdf", width = 5, height = 4)
plot(
ggplot(Arm.split.MSK2, aes(y= log2(ratioSplitWhole), x=CNdiff, label = Chromosome))+
  geom_point()+
  #geom_text()+
  #ylim(0,2.5)+
  geom_smooth(method="lm", color="red")+
  xlab("Difference in mean copy number\n of p and q arms (absolute)")+
  ylab("log2(pq split:MAWC ratio)") +
  theme_classic()
)
dev.off()
# plot.splitMAWCratio.DiffNC_MSK.pdf



# TCGA: 
CNdiff<- c()
for (i in c(2,4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34)){
  w=i-1
  CNdiff<- rbind(CNdiff, abs(copynumberCHARM.TCGA$copyNum[i] - copynumberCHARM.TCGA$copyNum[w]) )
}

Arm.split.TCGA2$CHARMdiff<- CHAMRdiff
Arm.split.TCGA2$CNdiff<- CNdiff
cor.test(Arm.split.TCGA2$CNdiff, log2(Arm.split.TCGA2$ratioSplitWhole))
# p= 0.003669, cor= 0.6637467
#log2: p= 0.001342, cor= 0.7120972

pdf("FigS4J.pdf", width = 5, height = 4)
plot(
ggplot(Arm.split.TCGA2, aes(y= log2(ratioSplitWhole), x=CNdiff, label = Chromosome))+
  geom_point()+
  #geom_text()+
  xlim(0,1.9)+
  geom_smooth(method="lm", color="red")+
  xlab("Difference in mean copy number\n of p and q arms (absolute)")+
  ylab("log2(pq split:MAWC ratio)") +
  theme_classic()
)
dev.off()
# plot.splitMAWCratio.DiffNC_TCGA.pdf


print("The pq split code has finished running!")
