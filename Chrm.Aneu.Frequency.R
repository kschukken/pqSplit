##### Depmap Chromosome aneuploidy frequency ####
# DepMap_Drug_AneuScore.R

### 231109
### Author: Klaske M. Schukken

### Overview: Get DepMap Data aneuploidy score, cell info, mutation data and CRISPR data
##  Plot chromosome gains and losses total, and per cancer type. 
##  Plot per suspension vs adhesive? 
##  correlate chromosome copy number (per chromosome) with top 30 TSG and Oncogenes. 


##### Libraries #####

library(ggplot2) 
library(reshape2)
library(tidyr)
library(tidyverse)
library(readxl)
library(ggpubr)
library("cowplot")
library(plyr)
library('gprofiler2')
library(xlsx)
library(maftools)

#MAF tool citation: Mayakonda A, Lin DC, Assenov Y, Plass C, Koeffler HP. 2018. Maftools: efficient and comprehensive analysis of somatic variants in cancer. Genome Resarch. PMID: 30341162
#if (!require("BiocManager"))
#  install.packages("BiocManager")
#BiocManager::install("maftools")

##### Get Data #####
setwd("/Volumes/Schukken_SSD/DepMap Chromosome Aneuploid Frequency/")

## Depmap Data: 
# sample_info.csv
# Metadata for all of DepMap’s cancer models/cell lines. A full description of each column is available in the DepMap Release README file.
# Downloaded November 9, 2023, from DepMap
# 22Q2
Cell_Info<- read.csv("sample_info.csv", header=TRUE)


# aneuploidy_scores.csv
# Aneuploidy data per cell line.  Including total aneuploidy score, and cell line mean ploidy and +/- Genome doubling
# Downloaded November 9, 2023, from DepMap
# May 2023 data
Aneuploidy_Scores<- read.csv("aneuploidy_scores.csv", header=TRUE)


# arm_call_scores.csv
# Aneuploidy gain/neutral/loss data per chromosoke arm. from DepMap
# Downloaded November 9, 2023
# May 2023 data
Arm_Call_Scores<- read.csv("arm_call_scores.csv", header=TRUE)



# CCLE_mutations.csv
# Gene mutation data from DepMap
# Downloaded November 9, 2023
# May 2023 data
CCLE_Mutations<- read.csv("CCLE_mutations.csv", header=TRUE)


# CRISPRGeneEffect.csv
# CRISPR screen data from DepMap
# Downloaded November 9, 2023
# May 2023 data
CRISPR_Gene_Effect<- read.csv("CRISPRGeneEffect.csv", header=TRUE)


## TCGA data: 
# 1-s2.0-S1535610818301119-mmc2.xlsx
# TCGA human tumor data, from Alison Taylor et al. (2018) 
# Genomic and Functional Approaches to Understanding Cancer Aneuploidy. 
# Volume 33, Issue 4, 9 April 2018, Pages 676-689.e3
# I removed the top row of Table S2, which was just the name, so the actual column names would be the headers. 
# Downloaded November 10, 2023
TCGA_Aneuploidy<- read.csv("1-s2.0-S1535610818301119-mmc2.csv", header=TRUE)



# TCGA human tumor data, mutational data
# made by Ryan Hagenson, November 2023
# Merges TCGA data downloaded November 14, 2023
TCGA_Mutation <- read.delim("TCGA-mutations.tsv", header=TRUE, sep="\t")


# TCGA human tumor data, patient data
# made by Ryan Hagenson, November 2023
# Merges TCGA data downloaded November 14, 2023
TCGA_Patient <- read.delim("TCGA-patients.tsv", header=TRUE, sep="\t")


# TCGA human tumor data, Sample data
# made by Ryan Hagenson, November 2023
# Merges TCGA data downloaded November 14, 2023
TCGA_Sample <- read.delim("TCGA-samples.tsv", header=TRUE, sep="\t")



#### MSK MET data 25k patient samples, primary and metastatic 
# Cite cBioPortal

#     Cerami et al. The cBio Cancer Genomics Portal: An Open Platform for Exploring Multidimensional Cancer Genomics Data. Cancer Discovery. May 2012 2; 401. PubMed.
#Gao et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci. Signal. 6, pl1 (2013). PubMed.
# de Bruijn et al. Analysis and Visualization of Longitudinal Genomic and Clinical Data from the AACR Project GENIE Biopharma Collaborative in cBioPortal. Cancer Res (2023). PubMed.

# MSK tumor tissue data 
# aneuploidy data from Ryan Hagenson from Science paper where he split chromosome aneuploidy by arm 

MSK_Aneuploidy<- read.csv("msk_met_2021_scores.csv")

# MSK tumor tissue data per sample
MSK_info <- read_tsv("msk_met_2021_clinical_data.tsv")

MSK_Mutation <- read.maf(maf = "data_mutations.txt")


##### Plot Chromosome Frequency #####
    #### DepMap ####

head(Aneuploidy_Scores)
Cell_Lines_Genome_Doubling<- subset(Aneuploidy_Scores, Genome.doublings >0 )$DepMap_ID
Cell_Lines_Diploid<- subset(Aneuploidy_Scores, Ploidy < 2.5 & Ploidy > 1.5 )$DepMap_ID
Cell_Lines_Triploid<- subset(Aneuploidy_Scores, Ploidy < 3.5 & Ploidy > 2.5 )$DepMap_ID
Cell_Lines_TetraploidPlus<- subset(Aneuploidy_Scores, Ploidy > 3.5 )$DepMap_ID
Cell_Lines_MonoPloid<- subset(Aneuploidy_Scores, Ploidy < 1.5 )$DepMap_ID

Mean_Aneuploid<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
Mean_Aneuploid<- rbind(Mean_Aneuploid, c("Monoploid", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_MonoPloid)[,2:40])  ))
Mean_Aneuploid<- rbind(Mean_Aneuploid, c("Diploid", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_Diploid)[,2:40])  ))
Mean_Aneuploid<- rbind(Mean_Aneuploid, c("Triploid", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_Triploid)[,2:40])  ))
Mean_Aneuploid<- rbind(Mean_Aneuploid, c("TetraploidPlus", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_TetraploidPlus)[,2:40])  ))

Mean_Aneuploid<- as.data.frame(Mean_Aneuploid)
colnames(Mean_Aneuploid)<- c("Ploidy", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_Aneuploid[, 2:40] <- sapply(Mean_Aneuploid[, 2:40], as.character)
Mean_Aneuploid[, 2:40] <- sapply(Mean_Aneuploid[, 2:40], as.numeric)
Mean_Aneuploid$Ploidy<- factor(Mean_Aneuploid$Ploidy, levels = c("All" ,"Monoploid", "Diploid", "Triploid", "TetraploidPlus")  )
Mean_Aneuploid_melt<- melt(Mean_Aneuploid) 
Mean_Aneuploid_melt$variable <- factor(Mean_Aneuploid_melt$variable, level = unique(rev(Mean_Aneuploid_melt$variable)))

ggplot(Mean_Aneuploid_melt, aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Ploidy") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_DepMap.pdf
# 5x6






head(Aneuploidy_Scores)
Cell_Lines_GD0<- subset(Aneuploidy_Scores, Genome.doublings ==0 )$DepMap_ID
Cell_Lines_GD1<- subset(Aneuploidy_Scores, Genome.doublings ==1 )$DepMap_ID
Cell_Lines_GD2<- subset(Aneuploidy_Scores, Genome.doublings ==2 )$DepMap_ID

Mean_Aneuploid2<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
Mean_Aneuploid2<- rbind(Mean_Aneuploid2, c("0", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_GD0)[,2:40])  ))
Mean_Aneuploid2<- rbind(Mean_Aneuploid2, c("1", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_GD1)[,2:40])  ))
Mean_Aneuploid2<- rbind(Mean_Aneuploid2, c("2", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_GD2)[,2:40])  ))


Mean_Aneuploid2<- as.data.frame(Mean_Aneuploid2)
colnames(Mean_Aneuploid2)<- c("Genome Doubling", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_Aneuploid2[, 2:40] <- sapply(Mean_Aneuploid2[, 2:40], as.character)
Mean_Aneuploid2[, 2:40] <- sapply(Mean_Aneuploid2[, 2:40], as.numeric)
Mean_Aneuploid2$`Genome Doubling`<- factor(Mean_Aneuploid2$`Genome Doubling`, levels = c("All" ,"0", "1", "2")  )
Mean_Aneuploid_melt2<- melt(Mean_Aneuploid2) 
Mean_Aneuploid_melt2$variable <- factor(Mean_Aneuploid_melt2$variable, level = unique(rev(Mean_Aneuploid_melt2$variable)))

ggplot(Mean_Aneuploid_melt2, aes(x= `Genome Doubling`, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Genome Doubling") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_GenomeDoubling_DepMap.pdf
# 5x6




    #### TCGA ####
head(TCGA_Aneuploidy)

TCGA_Aneuploid<- c("ALL", as.numeric(colMeans(TCGA_Aneuploidy[,14:52], na.rm=TRUE )) )
TCGA_Aneuploid<- rbind(TCGA_Aneuploid, c("0", colMeans(subset(TCGA_Aneuploidy, Genome_doublings == 0 )[,14:52], na.rm=TRUE )  ))
TCGA_Aneuploid<- rbind(TCGA_Aneuploid, c("1", colMeans(subset(TCGA_Aneuploidy, Genome_doublings == 1 )[,14:52], na.rm=TRUE)  ))
TCGA_Aneuploid<- rbind(TCGA_Aneuploid, c("2", colMeans(subset(TCGA_Aneuploidy, Genome_doublings == 2 )[,14:52], na.rm=TRUE)  ))

TCGA_Aneuploid<- as.data.frame(TCGA_Aneuploid)
colnames(TCGA_Aneuploid)<- c("Genome_Doubling",
                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TCGA_Aneuploid[, 2:40] <- sapply(TCGA_Aneuploid[, 2:40], as.character)
TCGA_Aneuploid[, 2:40] <- sapply(TCGA_Aneuploid[, 2:40], as.numeric)
TCGA_Aneuploid$Genome_Doubling<- factor(TCGA_Aneuploid$Genome_Doubling, levels = c("ALL" ,"0", "1", "2", "3+")  )
TCGA_Aneuploid_melt<- melt(TCGA_Aneuploid) 
TCGA_Aneuploid_melt$variable <- factor(TCGA_Aneuploid_melt$variable, level = unique(rev(TCGA_Aneuploid_melt$variable)))

ggplot(TCGA_Aneuploid_melt, aes(x= Genome_Doubling, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Genome_Doubling") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_TCGA.pdf
# 5x6



    #### MSK ####
head(MSK_Aneuploidy)

MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_Aneuploid2<- c("ALL", as.numeric(colMeans(MSK_Aneuploid[,c(3:41)], na.rm=TRUE )) )
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("High Purity", colMeans(subset(MSK_Aneuploid, `Tumor Purity`>75 )[,c(3:41)], na.rm=TRUE )  ))
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("Low Purity", colMeans(subset(MSK_Aneuploid, `Tumor Purity` <= 75 )[,c(3:41)], na.rm=TRUE)  ))

MSK_Aneuploid2<- as.data.frame(MSK_Aneuploid2)
colnames(MSK_Aneuploid2)<- c("Purity",
                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
MSK_Aneuploid2[, 2:40] <- sapply(MSK_Aneuploid2[, 2:40], as.character)
MSK_Aneuploid2[, 2:40] <- sapply(MSK_Aneuploid2[, 2:40], as.numeric)
MSK_Aneuploid2$Purity<- factor(MSK_Aneuploid2$Purity, levels = c("ALL" ,"High Purity", "Low Purity")  )
MSK_Aneuploid_melt<- melt(MSK_Aneuploid2) 
MSK_Aneuploid_melt$variable <- factor(MSK_Aneuploid_melt$variable, level = unique(rev(MSK_Aneuploid_melt$variable)))

ggplot(MSK_Aneuploid_melt, aes(x= Purity, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Purity") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Metastatic_MSK.pdf
# 5x6




    #### DepMap vs. TCGA vs. MSK ####

DepMap.TCGA.MSK_Aneuploid<- c("DepMap", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
DepMap.TCGA.MSK_Aneuploid<- rbind(DepMap.TCGA.MSK_Aneuploid, c("TCGA", as.numeric(colMeans(TCGA_Aneuploidy[,14:52], na.rm=TRUE )) )) 
DepMap.TCGA.MSK_Aneuploid<- rbind(DepMap.TCGA.MSK_Aneuploid, c("MSK", as.numeric(colMeans(MSK_Aneuploid[,3:41], na.rm=TRUE )) )) 


DepMap.TCGA.MSK_Aneuploid<- as.data.frame(DepMap.TCGA.MSK_Aneuploid)
colnames(DepMap.TCGA.MSK_Aneuploid)<- c("Database",
                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
DepMap.TCGA.MSK_Aneuploid[, 2:40] <- sapply(DepMap.TCGA.MSK_Aneuploid[, 2:40], as.character)
DepMap.TCGA.MSK_Aneuploid[, 2:40] <- sapply(DepMap.TCGA.MSK_Aneuploid[, 2:40], as.numeric)
DepMap.TCGA.MSK_Aneuploid_melt<- melt(DepMap.TCGA.MSK_Aneuploid) 
DepMap.TCGA.MSK_Aneuploid_melt$variable <- factor(DepMap.TCGA.MSK_Aneuploid_melt$variable, level = unique(rev(DepMap.TCGA.MSK_Aneuploid_melt$variable)))

ggplot(DepMap.TCGA.MSK_Aneuploid_melt, aes(x= Database, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Database") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.5, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_DepMap.TCGA.pdf
# 5x6



##### Chromosome gain/loss per Gene mutation ####
    #### DepMap ####
head(CCLE_Mutations)

CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]

CCLE_Mutations2<- subset(CCLE_Mutations2, isDeleterious == "True") # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data
CRISPR_Gene_Effect2<- subset(CRISPR_Gene_Effect, ModelID %in% Arm_Call_Scores$X)# only look at cells with chromosome arm data




Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53")$DepMap_ID #1292
Cell_Lines_APCMut<- subset(CCLE_Mutations, Hugo_Symbol == "APC")$DepMap_ID #448
Cell_Lines_BRCA2Mut<- subset(CCLE_Mutations, Hugo_Symbol == "BRCA2")$DepMap_ID #322
Cell_Lines_KRASMut<- subset(CCLE_Mutations, Hugo_Symbol == "KRAS")$DepMap_ID #287
Cell_Lines_ATRMut<- subset(CCLE_Mutations, Hugo_Symbol == "ATR")$DepMap_ID #233
Cell_Lines_RB1Mut<- subset(CCLE_Mutations, Hugo_Symbol == "RB1")$DepMap_ID #221
Cell_Lines_MYCMut<- subset(CCLE_Mutations, Hugo_Symbol == "MYC")$DepMap_ID #198
Cell_Lines_EGFRMut<- subset(CCLE_Mutations, Hugo_Symbol == "EGFR")$DepMap_ID #186
Cell_Lines_ERBB2Mut<- subset(CCLE_Mutations, Hugo_Symbol == "ERBB2")$DepMap_ID #139
Cell_Lines_ILKMut<- subset(CCLE_Mutations, Hugo_Symbol == "ILK")$DepMap_ID #52
Cell_Lines_PKMYT1Mut<- subset(CCLE_Mutations, Hugo_Symbol == "PKMYT1")$DepMap_ID #38
Cell_Lines_PRMT1Mut<- subset(CCLE_Mutations, Hugo_Symbol == "PRMT1")$DepMap_ID #38
Cell_Lines_FOSL1Mut<- subset(CCLE_Mutations, Hugo_Symbol == "FOSL1")$DepMap_ID #32



Mutant_subsets<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
Mutant_subsets<- rbind(Mutant_subsets, c("TP53", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53Mut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("APC", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_APCMut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRCA2", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_BRCA2Mut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KRAS", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_KRASMut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ATR", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_ATRMut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("RB1", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_RB1Mut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("MYC", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_MYCMut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("EGFR", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_EGFRMut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ERBB2", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_ERBB2Mut)[,2:40])  ))


Mutant_subsets<- rbind(Mutant_subsets, c("ILK", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_ILKMut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PKMYT1", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_PKMYT1Mut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PRMT1", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_PRMT1Mut)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FOSL1", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_FOSL1Mut)[,2:40])  ))

Mutant_subsets<- as.data.frame(Mutant_subsets)
colnames(Mutant_subsets)<- c("Mutant", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mutant_subsets[, 2:40] <- sapply(Mutant_subsets[, 2:40], as.character)
Mutant_subsets[, 2:40] <- sapply(Mutant_subsets[, 2:40], as.numeric)
Mutant_subsets$Mutant<- factor(Mutant_subsets$Mutant, levels = c("All" ,"TP53",  "APC", "BRCA2", "KRAS", "ATR", "RB1", "MYC", 
                                                                 "EGFR", "ERBB2", "ILK", "PKMYT1", "PRMT1", "FOSL1")  )
Mutant_subsets_melt<- melt(Mutant_subsets) 
Mutant_subsets_melt$variable <- factor(Mutant_subsets_melt$variable, level = unique(rev(Mutant_subsets_melt$variable)))

ggplot(Mutant_subsets_melt, aes(x= Mutant, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Mutant Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.52, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()





#  CRISPR screen beta score per gene X 
#  Seperate cells based on chromosome gain, neutral or loss 
#  Significant difference in gene CRISPR score per chromosome ploidy? 

GeneX<- "ERBB2"
Gain<- subset(Arm_Call_Scores, X1q > 0)$X
Neutral<- subset(Arm_Call_Scores, X1q == 0)$X
Loss<- subset(Arm_Call_Scores, X1q < 0)$X

Mutant_GeneX<- subset(CCLE_Mutations, Hugo_Symbol == GeneX)$DepMap_ID
NoMutant_GeneX<- setdiff(Arm_Call_Scores$X, Mutant_GeneX) 



test<- data.frame(Mutant= c(length(intersect(Mutant_GeneX, Gain)), 
                            length(intersect(Mutant_GeneX, Neutral)), 
                            length(intersect(Mutant_GeneX, Loss))), 
           No.Mutant = c(length(intersect(NoMutant_GeneX, Gain)), 
                         length(intersect(NoMutant_GeneX, Neutral)), 
                         length(intersect(NoMutant_GeneX, Loss)))  )

rownames(test) <- c("Gain", "Neutral", "loss")
test
chisq.test(test, correct = FALSE)


# TP53, 1q, p = 0.00056
# KRAS, 1q, p = 0.019
# ERBB2, 1q, p = 0.017
# MYC, 21q, p=0.012



    #### DepMap TP53 ####
head(CCLE_Mutations)

CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]

CCLE_Mutations2<- subset(CCLE_Mutations2, isDeleterious == "True") # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data
CRISPR_Gene_Effect2<- subset(CRISPR_Gene_Effect, ModelID %in% Arm_Call_Scores$X)# only look at cells with chromosome arm data




Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53")$DepMap_ID
Cell_Lines_TP53WT<- unique(CCLE_Mutations$DepMap_ID[!CCLE_Mutations$DepMap_ID %in% Cell_Lines_TP53Mut])


TP53_subsets<- c("TP53_WT", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53WT)[,2:40]))   
TP53_subsets<- rbind(TP53_subsets, c("TP53_Mut", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53Mut)[,2:40])  ))


TP53_subsets<- as.data.frame(TP53_subsets)
colnames(TP53_subsets)<- c("Ploidy", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TP53_subsets[, 2:40] <- sapply(TP53_subsets[, 2:40], as.character)
TP53_subsets[, 2:40] <- sapply(TP53_subsets[, 2:40], as.numeric)
TP53_subsets$Ploidy<- factor(TP53_subsets$Ploidy, levels = c("TP53_WT" ,"TP53_Mut")  )
TP53_subsets_melt<- melt(TP53_subsets) 
TP53_subsets_melt$variable <- factor(TP53_subsets_melt$variable, level = unique(rev(TP53_subsets_melt$variable)))

ggplot(TP53_subsets_melt, aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("TP53 Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.52, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CNV.TP53.pdf




GeneX<- "TP53"
Gain<- subset(Arm_Call_Scores, X1q > 0)$X
Neutral<- subset(Arm_Call_Scores, X1q == 0)$X
Loss<- subset(Arm_Call_Scores, X1q < 0)$X

Mutant_GeneX<- subset(CCLE_Mutations, Hugo_Symbol == "TP53")$DepMap_ID
NoMutant_GeneX<- setdiff(Arm_Call_Scores$X, Mutant_GeneX) 



test<- data.frame(Mutant= c(length(intersect(Mutant_GeneX, Gain)), length(intersect(Mutant_GeneX, Neutral)), length(intersect(Mutant_GeneX, Loss))), 
                  No.Mutant = c(length(intersect(NoMutant_GeneX, Gain)), length(intersect(NoMutant_GeneX, Neutral)), length(intersect(NoMutant_GeneX, Loss)))  )

rownames(test) <- c("Gain", "Neutral", "loss")
test
chisq.test(test, correct = FALSE)
# 1q gain more common in TP53 cell lines
# p= 5.6E-4



GeneX<- "TP53"
Gain<- subset(Arm_Call_Scores, X17q > 0)$X
Neutral<- subset(Arm_Call_Scores, X17q == 0)$X
Loss<- subset(Arm_Call_Scores, X17q < 0)$X

Mutant_GeneX<- subset(CCLE_Mutations, Hugo_Symbol == "TP53")$DepMap_ID
NoMutant_GeneX<- setdiff(Arm_Call_Scores$X, Mutant_GeneX) 



test<- data.frame(Mutant= c(length(intersect(Mutant_GeneX, Gain)), length(intersect(Mutant_GeneX, Neutral)), length(intersect(Mutant_GeneX, Loss))), 
                  No.Mutant = c(length(intersect(NoMutant_GeneX, Gain)), length(intersect(NoMutant_GeneX, Neutral)), length(intersect(NoMutant_GeneX, Loss)))  )

rownames(test) <- c("Gain", "Neutral", "loss")
test
chisq.test(test, correct = FALSE)
# chrm 17q loss more common in TP53 mutant
# p value = 1.3E-6



    #### DepMap top mutations co-occur with aneuploidy (??? working on...)####

head(CCLE_Mutations)

CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]

CCLE_Mutations2<- subset(CCLE_Mutations2, isDeleterious == "True") # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data

MutantGenes<- count(CCLE_Mutations2$Hugo_Symbol)
MutantGenes<- MutantGenes[order(-MutantGenes$freq),]
MutantGenes[1:30,1]


# APC, ARID1A, ATM, ATRX, BRAF, BRCA2, CDKN2A, CREBBP, EGFR, FAT1, FBXW7, GRIN2A, KMT2C, 
# KMT2D, KRAS, NF1, NOTCH1, PIK3CA, PTEN, PTPRD, PTPRT, RB1, SMAD4, TP53, ZFHX3

Mutant_subsets<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
Mutant_subsets<- rbind(Mutant_subsets, c("APC", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "APC")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ARID1A", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "ARID1A")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ATM", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "ATM")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ATRX", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "ATRX")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRAF", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "BRAF")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRCA2", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "BRCA2")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("CDKN2A", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "CDKN2A")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("CREBBP", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "CREBBP")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("EGFR", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "EGFR")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FAT1", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "FAT1")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FBXW7", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "FBXW7")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("GRIN2A", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "GRIN2A")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2C", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "KMT2C")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2D", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "KMT2D")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KRAS", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "KRAS")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("NF1", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "NF1")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("NOTCH1", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "NOTCH1")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PIK3CA", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "PIK3CA")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PTEN", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "PTEN")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PTPRD", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "PTPRD")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("RB1", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "RB1")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("SMAD4", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "SMAD4")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("TP53", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "TP53")$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ZFHX3", colMeans(subset(Arm_Call_Scores, 
                                                                 X %in% subset(CCLE_Mutations2, Hugo_Symbol == "ZFHX3")$DepMap_ID)[,2:40])  ))




Mutant_subsets<- as.data.frame(Mutant_subsets)
colnames(Mutant_subsets)<- c("Mutant", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mutant_subsets[, 2:40] <- sapply(Mutant_subsets[, 2:40], as.character)
Mutant_subsets[, 2:40] <- sapply(Mutant_subsets[, 2:40], as.numeric)
Mutant_subsets_melt<- melt(Mutant_subsets) 
Mutant_subsets_melt$variable <- factor(Mutant_subsets_melt$variable, level = unique(rev(Mutant_subsets_melt$variable)))

ggplot(Mutant_subsets_melt, aes(x= Mutant, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Mutant Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.52, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.Aneuploidy.perMutation_DepMap.pdf

# ATR 3q loss? 
# RB1 chrm 10 loss
# ABCA13, APC and EGFR - 18q loss
# NF1- 17q gain
# MYC - 17p gain, 4p gain 
# SMAD4- gain 2






##### Chromosome gain/loss by cancer type #####
    #### DepMap ####

head(Cell_Info)

Arm_Call_Scores2<- merge(Arm_Call_Scores, Cell_Info[,c(1,12,13,15)], by.x="X", by.y="DepMap_ID")
table(Arm_Call_Scores2$primary_disease)

Mean_Type<- c("All", as.numeric(colMeans(Arm_Call_Scores2[,2:40]))  )
## I only look at cancer cell type cancer types with at least 10 samples with aneuploid data: 
Mean_Type<- rbind(Mean_Type, c("Lung Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Lung Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Ovarian Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Ovarian Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Breast Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Breast Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Pancreatic Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Pancreatic Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Bladder Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Bladder Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Thyroid Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Thyroid Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Liver Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Liver Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Esophageal Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Esophageal Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Head and Neck Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Head and Neck Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Skin Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Skin Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Brain Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Brain Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Sarcoma", colMeans(subset(Arm_Call_Scores2, primary_disease== "Sarcoma")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Bone Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Bone Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Gastric Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Gastric Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Colon/Colorectal Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Colon/Colorectal Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Kidney Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Kidney Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Myeloma", colMeans(subset(Arm_Call_Scores2, primary_disease== "Myeloma")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Neuroblastoma", colMeans(subset(Arm_Call_Scores2, primary_disease== "Neuroblastoma")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Leukemia", colMeans(subset(Arm_Call_Scores2, primary_disease== "Leukemia")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Endometrial/Uterine Cancer", colMeans(subset(Arm_Call_Scores2, primary_disease== "Endometrial/Uterine Cancer")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Lymphoma", colMeans(subset(Arm_Call_Scores2, primary_disease== "Lymphoma")[,2:40])  ))
Mean_Type<- rbind(Mean_Type, c("Non-Cancerous", colMeans(subset(Arm_Call_Scores2, primary_disease== "Non-Cancerous")[,2:40])  ))



Mean_Type<- as.data.frame(Mean_Type)
colnames(Mean_Type)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_Type[, 2:40] <- sapply(Mean_Type[, 2:40], as.character)
Mean_Type[, 2:40] <- sapply(Mean_Type[, 2:40], as.numeric)
Mean_Type$Type<- factor(Mean_Type$Type, levels = Mean_Type$Type  )
Mean_Type_melt<- melt(Mean_Type) 
Mean_Type_melt$variable <- factor(Mean_Type_melt$variable, level = unique(rev(Mean_Type_melt$variable)))

ggplot(Mean_Type_melt, aes(x= Type, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_CancerType_DepMap.pdf
# 6x6


# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(Mean_Type)<- Mean_Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(Mean_Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_DepMap.pdf
# 10x10





    #### TCGA ####
head(TCGA_Aneuploidy)

TCGA_Aneuploid.Type<- c("PanCancer", as.numeric(colMeans(TCGA_Aneuploidy[,14:52], na.rm=TRUE )) )
for (i in 1:length(unique(TCGA_Aneuploidy$Type) )){
  TCGAType<- unique(TCGA_Aneuploidy$Type)[i]
  TCGA_Aneuploid.Type<- rbind(TCGA_Aneuploid.Type, c(as.character(TCGAType), colMeans(subset(TCGA_Aneuploidy, Type == TCGAType )[,14:52], na.rm=TRUE ))  )
  
}
TCGA_Aneuploid.Type
TCGA_Aneuploid.Type<- as.data.frame(TCGA_Aneuploid.Type)
colnames(TCGA_Aneuploid.Type)<- c("Type",
                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TCGA_Aneuploid.Type[, 2:40] <- sapply(TCGA_Aneuploid.Type[, 2:40], as.character)
TCGA_Aneuploid.Type[, 2:40] <- sapply(TCGA_Aneuploid.Type[, 2:40], as.numeric)
TCGA_Aneuploid.Type$Type<- factor(TCGA_Aneuploid.Type$Type, levels = c("PanCancer",  "PRAD", "THYM", "THCA", "LAML", "LGG", "DLBC", "PCPG", "UVM",
                                                                       "CHOL", "KIRC", "MESO", 
                                                                       "UCEC", "PAAD", "STAD", "BLCA", "CESC", "BRCA", "LIHC", "LUAD", 
                                                                       "SARC", "SKCM", "GBM", "KIRP", "READ", "COAD", 
                                                                       "ESCA", "HNSC", "LUSC", "OV", "UCS", 
                                                                       "TGCT", 
                                                                       "KICH", "ACC") )
                                  
                                  
                                  
TCGA_Aneuploid.Type_melt<- melt(TCGA_Aneuploid.Type) 
TCGA_Aneuploid.Type_melt$variable <- factor(TCGA_Aneuploid.Type_melt$variable, level = unique(rev(TCGA_Aneuploid.Type_melt$variable)))

ggplot(TCGA_Aneuploid.Type_melt, aes(x= Type, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_CancerType_TCGA.pdf
# 6x8

# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(TCGA_Aneuploid.Type)<- TCGA_Aneuploid.Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(TCGA_Aneuploid.Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_TCGA.pdf
# 10x10

    #### MSK ####
head(MSK_Aneuploidy)

MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_Aneuploid.Type<- c("PanCancer", as.numeric(colMeans(MSK_Aneuploid[,3:41], na.rm=TRUE )) )
for (i in 1:length(unique(MSK_Aneuploid$`Cancer Type`) )){
  MetType<- unique(MSK_Aneuploid$`Cancer Type`)[i]
  MSK_Aneuploid.Type<- rbind(MSK_Aneuploid.Type, c(as.character(MetType), 
                                                   colMeans(subset(MSK_Aneuploid, 
                                                                   `Cancer Type` == MetType )[,3:41], na.rm=TRUE ))  )
  
}
MSK_Aneuploid.Type
MSK_Aneuploid.Type<- as.data.frame(MSK_Aneuploid.Type)
colnames(MSK_Aneuploid.Type)<- c("Type",
                                  "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                  "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                  "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
MSK_Aneuploid.Type[, 2:40] <- sapply(MSK_Aneuploid.Type[, 2:40], as.character)
MSK_Aneuploid.Type[, 2:40] <- sapply(MSK_Aneuploid.Type[, 2:40], as.numeric)


MSK_Aneuploid.Type_melt<- melt(MSK_Aneuploid.Type) 
MSK_Aneuploid.Type_melt$variable <- factor(MSK_Aneuploid.Type_melt$variable, level = unique(rev(MSK_Aneuploid.Type_melt$variable)))

ggplot(MSK_Aneuploid.Type_melt, aes(x= Type, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_CancerType_MSK.pdf
# 6x8

# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(MSK_Aneuploid.Type)<- MSK_Aneuploid.Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(MSK_Aneuploid.Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_MET.pdf
# 10x10



##### Chromosome gain/loss by Primary / Metastasis: MSK slight difference #####
    #### DepMap ####

head(Cell_Info)

Arm_Call_Scores2<- merge(Arm_Call_Scores, Cell_Info[,c(1,12,13,15)], by.x="X", by.y="DepMap_ID")
table(Arm_Call_Scores2$primary_or_metastasis)

## I only look at cancer cell type cancer types with at least 10 samples with aneuploid data: 
Mean_P.M<-  c("NA", colMeans(subset(Arm_Call_Scores2, primary_or_metastasis== "")[,2:40])  )
Mean_P.M<- rbind(Mean_P.M, c("Primary", colMeans(subset(Arm_Call_Scores2, primary_or_metastasis== "Primary")[,2:40])  ))
Mean_P.M<- rbind(Mean_P.M, c("Metastasis", colMeans(subset(Arm_Call_Scores2, primary_or_metastasis== "Metastasis")[,2:40])  ))


Mean_P.M<- as.data.frame(Mean_P.M)
colnames(Mean_P.M)<- c("Primary.Metastasis", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                        "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                        "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_P.M[, 2:40] <- sapply(Mean_P.M[, 2:40], as.character)
Mean_P.M[, 2:40] <- sapply(Mean_P.M[, 2:40], as.numeric)
Mean_P.M$Primary.Metastasis<- factor(Mean_P.M$Primary.Metastasis, levels = Mean_P.M$Primary.Metastasis  )
Mean_P.M_melt<- melt(Mean_P.M) 
Mean_P.M_melt$variable <- factor(Mean_P.M_melt$variable, level = unique(rev(Mean_P.M_melt$variable)))

ggplot(Mean_P.M_melt, aes(x= Primary.Metastasis, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Primary or Metastasis") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Primary.Metastasis_DepMap.pdf
# 6x6






    #### TCGA ####
table(TCGA_Sample$SAMPLE_TYPE)
TCGA.Primary<- subset(TCGA_Sample, SAMPLE_TYPE == "Primary")$SAMPLE_ID
TCGA.Metastasis<- subset(TCGA_Sample, SAMPLE_TYPE == "Metastasis")$SAMPLE_ID
TCGA.Recurrence<- subset(TCGA_Sample, SAMPLE_TYPE == "Recurrence")$SAMPLE_ID

TCGA_Aneuploid.P.M<-  c("Primary", colMeans(subset(TCGA_Aneuploidy, Sample %in% TCGA.Primary)[,14:52], na.rm=TRUE )  )
TCGA_Aneuploid.P.M<- rbind(TCGA_Aneuploid.P.M, c("Metastasis", colMeans(subset(TCGA_Aneuploidy, Sample %in% TCGA.Metastasis)[,14:52], na.rm=TRUE )  ))

TCGA_Aneuploid.P.M<- as.data.frame(TCGA_Aneuploid.P.M)
colnames(TCGA_Aneuploid.P.M)<- c("Primary.Metastasis",
                                  "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                  "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                  "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")

TCGA_Aneuploid.P.M[, 2:40] <- sapply(TCGA_Aneuploid.P.M[, 2:40], as.character)
TCGA_Aneuploid.P.M[, 2:40] <- sapply(TCGA_Aneuploid.P.M[, 2:40], as.numeric)

TCGA_Aneuploid.P.M$Primary.Metastasis <- factor(TCGA_Aneuploid.P.M$Primary.Metastasis, levels = c("Primary", "Metastasis")  )


TCGA_Aneuploid.P.M_melt<- melt(TCGA_Aneuploid.P.M) 
TCGA_Aneuploid.P.M_melt$variable <- factor(TCGA_Aneuploid.P.M_melt$variable, level = unique(rev(TCGA_Aneuploid.P.M_melt$variable)))

ggplot(TCGA_Aneuploid.P.M_melt, aes(x= Primary.Metastasis, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Primary or Metastasis") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Primary.Metastasis_TCGA.pdf
# 6x8

# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(TCGA_Aneuploid.Type)<- TCGA_Aneuploid.Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(TCGA_Aneuploid.Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_TCGA.pdf
# 10x10

    #### MSK ####
head(MSK_Aneuploidy)

MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_Aneuploid2<- c("ALL", as.numeric(colMeans(MSK_Aneuploid[,c(3:41)], na.rm=TRUE )) )
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("Primary", colMeans(subset(MSK_Aneuploid, `Sample Type` == "Primary" )[,c(3:41)], na.rm=TRUE )  ))
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("Metastasis", colMeans(subset(MSK_Aneuploid, `Sample Type` == "Metastasis" )[,c(3:41)], na.rm=TRUE)  ))

MSK_Aneuploid2<- as.data.frame(MSK_Aneuploid2)
colnames(MSK_Aneuploid2)<- c("Metastatic",
                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
MSK_Aneuploid2[, 2:40] <- sapply(MSK_Aneuploid2[, 2:40], as.character)
MSK_Aneuploid2[, 2:40] <- sapply(MSK_Aneuploid2[, 2:40], as.numeric)
MSK_Aneuploid2$Metastatic<- factor(MSK_Aneuploid2$Metastatic, levels = c("ALL" ,"Primary", "Metastasis")  )
MSK_Aneuploid_melt<- melt(MSK_Aneuploid2) 
MSK_Aneuploid_melt$variable <- factor(MSK_Aneuploid_melt$variable, level = unique(rev(MSK_Aneuploid_melt$variable)))

ggplot(MSK_Aneuploid_melt, aes(x= Metastatic, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Tumor type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Metastatic_MSK.pdf
# 5x6




##### Significant difference: Whole chromosome vs Chromosome arm #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# compare frequency of arm splitting between DepMap and TCGA

Arm_Call_Scores$X1p #DepMap chromosome arm data

MergeChrmDepMap<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores$X1p, Arm_Call_Scores$X1q),
  Chrm2 = paste0(Arm_Call_Scores$X2p, Arm_Call_Scores$X2q),
  Chrm3 = paste0(Arm_Call_Scores$X3p, Arm_Call_Scores$X3q),
  Chrm4 = paste0(Arm_Call_Scores$X4p, Arm_Call_Scores$X4q),
  Chrm5 = paste0(Arm_Call_Scores$X5p, Arm_Call_Scores$X5q),
  Chrm6 = paste0(Arm_Call_Scores$X6p, Arm_Call_Scores$X6q),
  Chrm7 = paste0(Arm_Call_Scores$X7p, Arm_Call_Scores$X7q),
  Chrm8 = paste0(Arm_Call_Scores$X8p, Arm_Call_Scores$X8q),
  Chrm9 = paste0(Arm_Call_Scores$X9p, Arm_Call_Scores$X9q),
  Chrm10 = paste0(Arm_Call_Scores$X10p, Arm_Call_Scores$X10q),
  Chrm11 = paste0(Arm_Call_Scores$X11p, Arm_Call_Scores$X11q),
  Chrm12 = paste0(Arm_Call_Scores$X12p, Arm_Call_Scores$X12q),
  Chrm16 = paste0(Arm_Call_Scores$X16p, Arm_Call_Scores$X16q),
  Chrm17 = paste0(Arm_Call_Scores$X17p, Arm_Call_Scores$X17q),
  Chrm18 = paste0(Arm_Call_Scores$X18p, Arm_Call_Scores$X18q),
  Chrm19 = paste0(Arm_Call_Scores$X19p, Arm_Call_Scores$X19q)
  
)

Arm.split.DepMap<- data.frame( 
  Type = c("Split.DepMap", "CoAneuploid.DepMap"), 
  Chrm1 = c(length(which(MergeChrmDepMap$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm1 %in% c("-1-1", "11"))) ), 
  Chrm2 = c(length(which(MergeChrmDepMap$Chrm2 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm2 %in% c("-1-1", "11"))) ), 
  Chrm3 = c(length(which(MergeChrmDepMap$Chrm3 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm3 %in% c("-1-1", "11"))) ), 
  Chrm4 = c(length(which(MergeChrmDepMap$Chrm4 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm4 %in% c("-1-1", "11"))) ), 
  Chrm5 = c(length(which(MergeChrmDepMap$Chrm5 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm5 %in% c("-1-1", "11"))) ), 
  Chrm6 = c(length(which(MergeChrmDepMap$Chrm6 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm6 %in% c("-1-1", "11"))) ), 
  Chrm7 = c(length(which(MergeChrmDepMap$Chrm7 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm7 %in% c("-1-1", "11"))) ), 
  Chrm8 = c(length(which(MergeChrmDepMap$Chrm8 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm8 %in% c("-1-1", "11"))) ), 
  Chrm9 = c(length(which(MergeChrmDepMap$Chrm9 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm9 %in% c("-1-1", "11"))) ), 
  Chrm10 = c(length(which(MergeChrmDepMap$Chrm10 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm10 %in% c("-1-1", "11"))) ), 
  Chrm11 = c(length(which(MergeChrmDepMap$Chrm11 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm11 %in% c("-1-1", "11"))) ), 
  Chrm12 = c(length(which(MergeChrmDepMap$Chrm12 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm12 %in% c("-1-1", "11"))) ), 
  Chrm16 = c(length(which(MergeChrmDepMap$Chrm16 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm16 %in% c("-1-1", "11"))) ), 
  Chrm17 = c(length(which(MergeChrmDepMap$Chrm17 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm17 %in% c("-1-1", "11"))) ), 
  Chrm18 = c(length(which(MergeChrmDepMap$Chrm18 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm18 %in% c("-1-1", "11"))) ), 
  Chrm19 = c(length(which(MergeChrmDepMap$Chrm19 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm19 %in% c("-1-1", "11"))) )
  )


## TCGA data
MergeChrmTCGA<- data.frame(
  Chrm1 = paste0(TCGA_Aneuploidy$X1p, TCGA_Aneuploidy$X1q),
  Chrm2 = paste0(TCGA_Aneuploidy$X2p, TCGA_Aneuploidy$X2q),
  Chrm3 = paste0(TCGA_Aneuploidy$X3p, TCGA_Aneuploidy$X3q),
  Chrm4 = paste0(TCGA_Aneuploidy$X4p, TCGA_Aneuploidy$X4q),
  Chrm5 = paste0(TCGA_Aneuploidy$X5p, TCGA_Aneuploidy$X5q),
  Chrm6 = paste0(TCGA_Aneuploidy$X6p, TCGA_Aneuploidy$X6q),
  Chrm7 = paste0(TCGA_Aneuploidy$X7p, TCGA_Aneuploidy$X7q),
  Chrm8 = paste0(TCGA_Aneuploidy$X8p, TCGA_Aneuploidy$X8q),
  Chrm9 = paste0(TCGA_Aneuploidy$X9p, TCGA_Aneuploidy$X9q),
  Chrm10 = paste0(TCGA_Aneuploidy$X10p, TCGA_Aneuploidy$X10q),
  Chrm11 = paste0(TCGA_Aneuploidy$X11p, TCGA_Aneuploidy$X11q),
  Chrm12 = paste0(TCGA_Aneuploidy$X12p, TCGA_Aneuploidy$X12q),
  Chrm16 = paste0(TCGA_Aneuploidy$X16p, TCGA_Aneuploidy$X16q),
  Chrm17 = paste0(TCGA_Aneuploidy$X17p, TCGA_Aneuploidy$X17q),
  Chrm18 = paste0(TCGA_Aneuploidy$X18p, TCGA_Aneuploidy$X18q),
  Chrm19 = paste0(TCGA_Aneuploidy$X19p, TCGA_Aneuploidy$X19q)
  
)

Arm.split.TCGA<- data.frame( 
  Type = c("Split.TCGA", "CoAneuploid.TCGA"), 
  Chrm1 = c(length(which(MergeChrmTCGA$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("-1-1", "11"))) ), 
  Chrm2 = c(length(which(MergeChrmTCGA$Chrm2 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("-1-1", "11"))) ), 
  Chrm3 = c(length(which(MergeChrmTCGA$Chrm3 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("-1-1", "11"))) ), 
  Chrm4 = c(length(which(MergeChrmTCGA$Chrm4 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("-1-1", "11"))) ), 
  Chrm5 = c(length(which(MergeChrmTCGA$Chrm5 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("-1-1", "11"))) ), 
  Chrm6 = c(length(which(MergeChrmTCGA$Chrm6 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("-1-1", "11"))) ), 
  Chrm7 = c(length(which(MergeChrmTCGA$Chrm7 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("-1-1", "11"))) ), 
  Chrm8 = c(length(which(MergeChrmTCGA$Chrm8 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("-1-1", "11"))) ), 
  Chrm9 = c(length(which(MergeChrmTCGA$Chrm9 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("-1-1", "11"))) ), 
  Chrm10 = c(length(which(MergeChrmTCGA$Chrm10 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("-1-1", "11"))) ), 
  Chrm11 = c(length(which(MergeChrmTCGA$Chrm11 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("-1-1", "11"))) ), 
  Chrm12 = c(length(which(MergeChrmTCGA$Chrm12 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("-1-1", "11"))) ), 
  Chrm16 = c(length(which(MergeChrmTCGA$Chrm16 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("-1-1", "11"))) ), 
  Chrm17 = c(length(which(MergeChrmTCGA$Chrm17 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("-1-1", "11"))) ), 
  Chrm18 = c(length(which(MergeChrmTCGA$Chrm18 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("-1-1", "11"))) ), 
  Chrm19 = c(length(which(MergeChrmTCGA$Chrm19 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("-1-1", "11"))) )
)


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
  Chrm19 = paste0(MSK_Aneuploidy$X19p, MSK_Aneuploidy$X19q)
  
)

Arm.split.MSK<- data.frame( 
  Type = c("Split.MSK", "CoAneuploid.MSK"), 
  Chrm1 = c(length(which(MergeChrmMSK$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("-1-1", "11"))) ), 
  Chrm2 = c(length(which(MergeChrmMSK$Chrm2 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("-1-1", "11"))) ), 
  Chrm3 = c(length(which(MergeChrmMSK$Chrm3 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("-1-1", "11"))) ), 
  Chrm4 = c(length(which(MergeChrmMSK$Chrm4 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("-1-1", "11"))) ), 
  Chrm5 = c(length(which(MergeChrmMSK$Chrm5 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("-1-1", "11"))) ), 
  Chrm6 = c(length(which(MergeChrmMSK$Chrm6 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("-1-1", "11"))) ), 
  Chrm7 = c(length(which(MergeChrmMSK$Chrm7 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("-1-1", "11"))) ), 
  Chrm8 = c(length(which(MergeChrmMSK$Chrm8 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("-1-1", "11"))) ), 
  Chrm9 = c(length(which(MergeChrmMSK$Chrm9 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("-1-1", "11"))) ), 
  Chrm10 = c(length(which(MergeChrmMSK$Chrm10 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("-1-1", "11"))) ), 
  Chrm11 = c(length(which(MergeChrmMSK$Chrm11 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("-1-1", "11"))) ), 
  Chrm12 = c(length(which(MergeChrmMSK$Chrm12 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("-1-1", "11"))) ), 
  Chrm16 = c(length(which(MergeChrmMSK$Chrm16 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("-1-1", "11"))) ), 
  Chrm17 = c(length(which(MergeChrmMSK$Chrm17 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("-1-1", "11"))) ), 
  Chrm18 = c(length(which(MergeChrmMSK$Chrm18 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("-1-1", "11"))) ), 
  Chrm19 = c(length(which(MergeChrmMSK$Chrm19 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("-1-1", "11"))) )
)





Arm.Split.Merge<- rbind(Arm.split.TCGA, Arm.split.DepMap)


# Now make ChiSquare.Chrm where we have chromosome, percent of aneuploid chromosomes that are split (arms have different ploidy)
# per dataset, and the chi-squared test to see if rate of chromosome splitting is significantly different
# Chi squared test p-value is bonferroni corrected. 
ChiSquare.Chrm<- data.frame(Chrm = c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19), 
                            DepMap.Split = NA, # number of split chromosomes divided by number of coAneuploid
                            TCGA.Split = NA, 
                            MSK.Split = NA, 
                            ChiSquared.TCGA.P = NA, 
                            ChiSquared.MSK.P = NA)
for (i in 2:17){
  ChiTest<- chisq.test(data.frame(Arm.split.TCGA[,i], Arm.split.DepMap[,i])) 
  ChiTest2 <- chisq.test(data.frame(Arm.split.MSK[,i], Arm.split.DepMap[,i])) 
  ChiSquare.Chrm$TCGA.Split[i-1]<- 100*(Arm.split.TCGA[1,i]/sum(Arm.split.TCGA[,i]))
  ChiSquare.Chrm$MSK.Split[i-1]<- 100*(Arm.split.MSK[1,i]/sum(Arm.split.MSK[,i]))
  ChiSquare.Chrm$DepMap.Split[i-1]<- 100*(Arm.split.DepMap[1,i]/sum(Arm.split.DepMap[,i]))
  ChiSquare.Chrm$ChiSquared.TCGA.P[i-1]<- ChiTest$p.value*16 
  ChiSquare.Chrm$ChiSquared.MSK.P[i-1]<- ChiTest2$p.value*16 # bonferroni correction to chi squared test
}
ChiSquare.Chrm
ChiSquare.Chrm$DepMap.More.Splitting<- ChiSquare.Chrm$DepMap.Split > ChiSquare.Chrm$TCGA.Split

# Where Chrm = chromosome number, looking only at autosomal chromosomes with substantial p and q arms. 
# DepMap.Split percent of chromosomes in DepMap that have different p and q chromosome arm numbers 
# TCGA.Split percent of chromosomes in TCGA that have different p and q chromosome arm numbers
# ChiSquared.P chi-squared p-value testing difference in number of chromosomes split vs cis-aneuploid. Bonferroni corrected.

#  Chrm DepMap.Split TCGA.Split    ChiSquared.P
#     1     79.14894   81.59449    3.674015e+00 NS
#     2     64.77612   37.77633    3.787296e-18 *
#     3     80.75472   64.66249    1.184997e-11 *
#     4     42.30019   31.32716    2.907969e-05 *
#     5     76.57480   60.96552    3.742313e-10 *
#     6     62.82051   56.27284    1.607313e-01 NS
#     7     54.43686   28.52674    2.415885e-33 *
#     8     73.25770   67.66998    1.045385e-01 NS
#     9     57.81818   41.89189    7.757252e-11 *
#    10     54.20000   33.42786    1.548336e-17 *
#    11     67.57322   42.86353    2.387558e-21 *
#    12     66.74419   42.81831    2.405134e-18 *
#    16     57.52809   53.90495    2.675279e+00 NS
#    17     77.49077   59.24440    1.894682e-14 *
#    18     53.00172   33.50110    6.085660e-18 *
#    19     64.46809   46.06470    1.356899e-11 *

# For 12 of the 17 autosomal chromosomes with two chromosome arms, 
# DepMap (cell line) data has a significantly greater rate of chromosome splitting than TCGA (tumor tissue).  
# Chi squared p-value is Bonferroni corrected. The other 4 chromosomes are not significant. 
# the only chromosome where Depmap is less likely to split it's chromosome is 1q. Likely because 1q gain is 
# selected for in TP53-mutant cancers, and DepMap cell lines are more likely to be TP53 mutant than TCGA tissue samples. 

ChiSquare.Chrm.Melt<-melt(ChiSquare.Chrm[,1:4], id.vars="Chrm")
ggplot(ChiSquare.Chrm.Melt, aes(x=as.factor(Chrm), y=value, fill= variable))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=20)+
  geom_hline(yintercept=40)+
  geom_hline(yintercept=60)+
  geom_hline(yintercept=80)+
  geom_col(position = "dodge")+
  xlab("Chromosome")+
  ylab("Chromosome splitting (%)")+
  theme_classic()
# plot.Freq.ChrmSplit.DepMap.TCGA.pdf
# 6x4



##### Chromosome splitting in TP53 mutant vs WT: DepMap and TCGA #####
# Divide into TP53-WT vs TP53- mutant groups: 

## DepMap TP53 Wildtype: 
# For 1q only, are chromosome arms gained/lost together or split (ignore neutral) 
# compare frequency of arm splitting between DepMap and TCGA 
# DepMap data: 
Cell_Lines_TP53Mut<- unique(subset(CCLE_Mutations, Hugo_Symbol == "TP53")$DepMap_ID)
Cell_Lines_TP53WT<- unique(CCLE_Mutations$DepMap_ID[!CCLE_Mutations$DepMap_ID %in% Cell_Lines_TP53Mut])
# DepMap TP53 Mutant: 1,089
# DepMap TP53 WT: 682
# DepMap Percent TP53 mutant: 61.5%


Arm_Call_Scores$X1p #DepMap chromosome arm data

Arm_Call_Scores_TP53WT<- subset(Arm_Call_Scores, X %in% Cell_Lines_TP53WT)

DepMap1q.TP53WT<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_TP53WT$X1p, Arm_Call_Scores_TP53WT$X1q)
)

Arm.split.1q.TP53WT.DepMap<- data.frame( 
  Type = c("Split.DepMap", "CoAneuploid.DepMap"), 
  Chrm1 = c(length(which(DepMap1q.TP53WT$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(DepMap1q.TP53WT$Chrm1 %in% c("-1-1", "11"))) )
)
Arm.split.1q.TP53WT.DepMap
# DepMap TP53-WT percent chrm 1 splitting: 85.5%
table(Arm_Call_Scores_TP53WT$X1q)
# -1    0    1 
# 13   203  73 
# 25.3 % of DepMap TP53-WT tumors have a 1q gain




### Now for DepMap TP53-Mutant: 
# first look at DepMap. subset to get depmap TP53 mutant cell data
Arm_Call_Scores$X1p #DepMap chromosome arm data

Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53")$DepMap_ID

Arm_Call_Scores_TP53Mut<- subset(Arm_Call_Scores, X %in% Cell_Lines_TP53Mut)

DepMap1q.TP53Mut<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_TP53Mut$X1p, Arm_Call_Scores_TP53Mut$X1q)
)

Arm.split.1q.TP53Mut.DepMap<- data.frame( 
  Type = c("Split.DepMap", "CoAneuploid.DepMap"), 
  Chrm1 = c(length(which(DepMap1q.TP53Mut$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(DepMap1q.TP53Mut$Chrm1 %in% c("-1-1", "11"))) )
)
# DepMap TP53-Mutant percent chrm 1 splitting: 77.3%

table(Arm_Call_Scores_TP53Mut$X1q)
# -1    0    1 
#  84  465  142 
# 20.5 % of DepMap TP53-mutant tumors have a 1q gain



## TCGA data TP53 WT
TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53")$Tumor_Sample_Barcode)
# remove: splice_donor_variant,intron_variant, splice_region_variant,intron_variant, splice_region_variant,synonymous_variant
# synonymous_variant, 5_prime_UTR_variant, 3_prime_UTR_variant



TCGA_TP53WT <- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% Cell_Lines_TP53Mut])
length(TCGA_TP53Mut) # 3,863 samples
length(TCGA_TP53WT)  # 10,115 samples
# TCGA percent TP53 mutant: 27.6%



TCGA_Aneuploidy$X1p #TCGA chromosome arm data
TCGA_Aneuploidy_TP53WT<- subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53WT)

TCGA1q.TP53WT<- data.frame(
  Chrm1 = paste0(TCGA_Aneuploidy_TP53WT$X1p, TCGA_Aneuploidy_TP53WT$X1q)
)

Arm.split.1q.TP53WT.TCGA<- data.frame( 
  Type = c("Split.TCGA", "CoAneuploid.TCGA"), 
  Chrm1 = c(length(which(TCGA1q.TP53WT$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(TCGA1q.TP53WT$Chrm1 %in% c("-1-1", "11"))) )
)
Arm.split.1q.TP53WT.TCGA
# percent split TCGA TP53 WT: 81.8% 

table(TCGA_Aneuploidy_TP53WT$X1q)
# -1    0    1 
# 394 5763 2480 
# 28.7 % of TCGA TP53-WT tumors have a 1q gain




# Now TCGA TP53 mutant
TCGA_Aneuploidy_TP53Mut<- subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53Mut)

TCGA1q.TP53Mut<- data.frame(
  Chrm1 = paste0(TCGA_Aneuploidy_TP53Mut$X1p, TCGA_Aneuploidy_TP53Mut$X1q)
)

Arm.split.1q.TP53Mut.TCGA<- data.frame( 
  Type = c("Split.TCGA", "CoAneuploid.TCGA"), 
  Chrm1 = c(length(which(TCGA1q.TP53Mut$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(TCGA1q.TP53Mut$Chrm1 %in% c("-1-1", "11"))) )
)
Arm.split.1q.TP53Mut.TCGA
# Percent split TCGA TP53 Mutant: 75.6% 


table(TCGA_Aneuploidy_TP53Mut$X1q)
# -1    0    1 
# 197 1912 1017 
# 32.6 % of TCGA TP53-mutant tumors have a 1q gain



### Summary: 
# DepMap Percent TP53 mutant: 61.5%
# TCGA percent TP53 mutant: 27.6%


# 25.3 % of DepMap TP53-WT tumors have a 1q gain
# 20.5 % of DepMap TP53-mutant tumors have a 1q gain
# 28.7 % of TCGA TP53-WT tumors have a 1q gain
# 32.6 % of TCGA TP53-mutant tumors have a 1q gain


# DepMap TP53-WT percent chrm 1 splitting: 85.5%
# DepMap TP53-Mutant percent chrm 1 splitting: 77.3%
# TCGA TP53 WT percent chrm 1 splitting: 81.8% 
# TCGA TP53 Mutant percent chrm 1 splitting: 75.6% 

# TP53 WT cancers are more likely to split chromosome 1
