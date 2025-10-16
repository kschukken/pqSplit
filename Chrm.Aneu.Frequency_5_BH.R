##### Depmap Chromosome aneuploidy frequency ####
# DepMap_Drug_AneuScore.R

### 231109
### Author: Klaske M. Schukken

### Overview: Get DepMap Data aneuploidy score, cell info, mutation data and CRISPR data
##  Plot chromosome gains and losses total, and per cancer type. 
##  Plot per suspension vs adhesive? 
##  correlate chromosome copy number (per chromosome) with top 30 TSG and Oncogenes. 

## Updated by Barbara Hernando (16/10/2025)


##### Libraries #####

rm(list=ls(all=TRUE))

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
library("readr")
library("reshape2")
library(survival)
library(ggsurvfit)
library(dplyr)
library(this.path)

##### Paths #####
BASE=dirname(dirname(this.path()))
DATA_DIR = file.path(BASE,"data")
OUTPUT_DIR=file.path(BASE,"pqSplit/outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(BASE,"pqSplit/plots")
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)


##### Get Data #####

#### DEPMAP ####
# Model.csv
# Sample info about DepMap cell lines
# Metadata for all of DepMap’s cancer models/cell lines. A full description of each column is available in the DepMap Release README file.
# Current DepMap Release data, including CRISPR Screens, PRISM Drug Screens, Copy Number, Mutation, Expression, and Fusions
# DepMap, Broad (2024). DepMap 24Q2 Public. Figshare+. Dataset. https://doi.org/10.25452/figshare.plus.25880521.v1

# Downloaded November 8, 2024
# 24Q2
Cell_Info<- read.csv(file.path(DATA_DIR,"Model.csv"), header=TRUE)


# aneuploidy_scores.csv
# Aneuploidy data per cell line.  Including total aneuploidy score, and cell line mean ploidy and +/- Genome doubling
# Downloaded November 9, 2023, from DepMap
# May 2023 data
Aneuploidy_Scores<- read.csv(file.path(DATA_DIR,"aneuploidy_scores.csv"), header=TRUE)


# arm_call_scores.csv
# Aneuploidy gain/neutral/loss data per chromosoke arm. from DepMap
# Downloaded November 9, 2023
# May 2023 data
Arm_Call_Scores<- read.csv(file.path(DATA_DIR,"arm_call_scores.csv"), header=TRUE)


# CCLE_mutations.csv
# Gene mutation data from DepMap
# Downloaded November 9, 2023
# May 2023 data
CCLE_Mutations<- read.csv(file.path(DATA_DIR,"CCLE_mutations.csv"), header=TRUE)


# CRISPRGeneEffect.csv
# CRISPR screen data from DepMap
# Downloaded November 9, 2023
# May 2023 data
CRISPR_Gene_Effect<- read.csv(file.path(DATA_DIR,"CRISPRGeneEffect.csv"), header=TRUE)


# OmicsExpressionProteinCodingGenesTPMLogp1.csv
# DepMap RNA expression files
# DepMap, Broad (2024). DepMap 24Q4 Public. Figshare+. Dataset.
# downloaded April 9, 2025
# DepMap Public 24Q4
DepMap_Expression<- read.csv(file.path(DATA_DIR,"OmicsExpressionProteinCodingGenesTPMLogp1.csv"), header=TRUE)


#### TCGA ####
# 1-s2.0-S1535610818301119-mmc2.xlsx
# TCGA human tumor data, from Alison Taylor et al. (2018) 
# Genomic and Functional Approaches to Understanding Cancer Aneuploidy. 
# Volume 33, Issue 4, 9 April 2018, Pages 676-689.e3
# I removed the top row of Table S2, which was just the name, so the actual column names would be the headers. 
# Downloaded November 10, 2023
TCGA_Aneuploidy<- read.csv(file.path(DATA_DIR,"1-s2.0-S1535610818301119-mmc2.csv"), header=TRUE, sep = ";")


# TCGA human tumor data, mutational data
# made by Ryan Hagenson, November 2023
# Merges TCGA data downloaded November 14, 2023
TCGA_Mutation <- read.delim(file.path(DATA_DIR,"TCGA-mutations.tsv"), header=TRUE, sep="\t")


# TCGA human tumor data, patient data
# made by Ryan Hagenson, November 2023
# Merges TCGA data downloaded November 14, 2023
TCGA_Patient <- read.delim(file.path(DATA_DIR,"TCGA-patients.tsv"), header=TRUE, sep="\t")


# TCGA human tumor data, Sample data
# made by Ryan Hagenson, November 2023
# Merges TCGA data downloaded November 14, 2023
TCGA_Sample <- read.delim(file.path(DATA_DIR,"TCGA-samples.tsv"), header=TRUE, sep="\t")


#### MSK ####
# MET data 25k patient samples, primary and metastatic 
# Cite cBioPortal

# Cerami et al. The cBio Cancer Genomics Portal: An Open Platform for Exploring Multidimensional Cancer Genomics Data. Cancer Discovery. May 2012 2; 401. PubMed.
# Gao et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci. Signal. 6, pl1 (2013). PubMed.
# de Bruijn et al. Analysis and Visualization of Longitudinal Genomic and Clinical Data from the AACR Project GENIE Biopharma Collaborative in cBioPortal. Cancer Res (2023). PubMed.

# MSK tumor tissue data 
# aneuploidy data from Ryan Hagenson from Science paper where he split chromosome aneuploidy by arm 
MSK_Aneuploidy<- read.csv(file.path(DATA_DIR,"msk_met_2021_scores.csv"))

# MSK tumor tissue data per sample
MSK_info <- read_tsv(file.path(DATA_DIR,"msk_met_2021_clinical_data.tsv"))

MSK_Mutation <- read.maf(maf = file.path(DATA_DIR,"data_mutations.txt"))


##### Color Themes & Top Mutant Genes ####

# Chromosome gain = Red, "indianred2"
# Chromosome loss = Blue, "skyblue2"

# DepMap =   purple "#F8766D", 
# MSK    =   Green  "#00BA38"
# TCGA   =   Cyan   "#619CFF" 

# Most mutated Cancer Genes: Oncogenes and Tumor supressor genes 
# 30 genes from the top 50 mutated cancer genes from 
# https://www.nature.com/articles/s41467-021-26213-y
# Figure 3a 
# Cancer gene mutation frequencies for the U.S. population, Nature, 2021
# Gaurav Mendiratta, Eugene Ke, Meraj Aziz, David Liarakos, Melinda Tong & Edward C. Stites 

genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)


##### Plot Chromosome Aneuploidy #####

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

#Mean_Aneuploid2<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
#Mean_Aneuploid2<- rbind(Mean_Aneuploid2, c("0", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_GD0)[,2:40])  ))
Mean_Aneuploid2<- c("0", colMeans(subset(Arm_Call_Scores, X %in% Cell_Lines_GD0)[,2:40]))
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
# plot.ChrmCNV_GenomeDoubling_DepMap_scale.pdf
# 5x6


## Now plot percent gain and percent loss per chromosome arm: 
Arm_Call_Scores 

Per.GainLoss.PerChrm<- data.frame(ChrmLoss = character(), 
                                  ChrmNeutral = character(), 
                                  ChrmGain = character() )
for (i in 2:40){
  Per.GainLoss.PerChrm<- rbind (Per.GainLoss.PerChrm, 100*prop.table(table(Arm_Call_Scores[,i])))  # Get percent loss/gain per chrm arm
  
}
colnames(Per.GainLoss.PerChrm)<- c("Loss", "Neutral", "Gain")
Per.GainLoss.PerChrm$Chrm_Arm <- c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
"8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
"16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")

Per.GainLoss.PerChrm2<- melt(Per.GainLoss.PerChrm[,c(1,3,4)])
Per.GainLoss.PerChrm2$Chrm_Arm <- factor(Per.GainLoss.PerChrm2$Chrm_Arm, level = unique(Per.GainLoss.PerChrm2$Chrm_Arm))

# plot by chrm number
Per.GainLoss.PerChrm2$Chrm_Arm <- factor(Per.GainLoss.PerChrm2$Chrm_Arm, level = unique(Per.GainLoss.PerChrm2$Chrm_Arm))

# Plot by most gained
Per.GainLoss.PerChrm<- Per.GainLoss.PerChrm[order(Per.GainLoss.PerChrm$Gain),]
Per.GainLoss.PerChrm2$Chrm_Arm <- factor(Per.GainLoss.PerChrm2$Chrm_Arm, level = Per.GainLoss.PerChrm$Chrm_Arm ) 

ggplot(Per.GainLoss.PerChrm2, aes(x=Chrm_Arm, y=value, fill= variable))+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("skyblue2", "indianred2"))+
  xlab("Chromosome")+
  ylab("Percent loss and gain")+
  theme_classic()
# Plot.ChrmGain.ChrmLoss.OrderGain_DepMap.pdf 
# 11x5



#### TCGA ####
head(TCGA_Aneuploidy)

#TCGA_Aneuploid<- c("ALL", as.numeric(colMeans(TCGA_Aneuploidy[,14:52], na.rm=TRUE )) )
#TCGA_Aneuploid<- rbind(TCGA_Aneuploid, c("0", colMeans(subset(TCGA_Aneuploidy, Genome_doublings == 0 )[,14:52], na.rm=TRUE )  ))
TCGA_Aneuploid<- c("0", colMeans(subset(TCGA_Aneuploidy, Genome_doublings == 0 )[,14:52], na.rm=TRUE )  )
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
  xlab("Genome Doubling") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="TCGA\nChrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_TCGA.pdf
# 5x6


## Now plot percent gain and percent loss per chromosome arm: 
TCGA_Aneuploidy 

Per.GainLoss.PerChrm_TCGA<- data.frame(ChrmLoss = character(), 
                                  ChrmNeutral = character(), 
                                  ChrmGain = character() )
for (i in 14:52){
  Per.GainLoss.PerChrm_TCGA<- rbind (Per.GainLoss.PerChrm_TCGA, 100*prop.table(table(TCGA_Aneuploidy[,i])))  # Get percent loss/gain per chrm arm
  
}
colnames(Per.GainLoss.PerChrm_TCGA)<- c("Loss", "Neutral", "Gain")
Per.GainLoss.PerChrm_TCGA$Chrm_Arm <- c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                   "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                   "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")

Per.GainLoss.PerChrm_TCGA2<- melt(Per.GainLoss.PerChrm_TCGA[,c(1,3,4)])
# plot by chrm number
Per.GainLoss.PerChrm_TCGA2$Chrm_Arm <- factor(Per.GainLoss.PerChrm_TCGA2$Chrm_Arm, level = unique(Per.GainLoss.PerChrm_TCGA2$Chrm_Arm))
# Plot by most gained
Per.GainLoss.PerChrm_TCGA<- Per.GainLoss.PerChrm_TCGA[order(Per.GainLoss.PerChrm_TCGA$Gain),]
Per.GainLoss.PerChrm_TCGA2$Chrm_Arm <- factor(Per.GainLoss.PerChrm_TCGA2$Chrm_Arm, level = Per.GainLoss.PerChrm_TCGA$Chrm_Arm ) 


ggplot(Per.GainLoss.PerChrm_TCGA2, aes(x=Chrm_Arm, y=value, fill= variable))+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("skyblue2", "indianred2"))+
  xlab("Chromosome")+
  ylab("Percent loss and gain")+
  theme_classic()
# Plot.ChrmGain.ChrmLoss.OrderGain_TCGA_redblue.pdf 
# 11x5



#### MSK ####
head(MSK_Aneuploidy)

# plot by high vs low purity: 
MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_Info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_Aneuploid2<- c("ALL", as.numeric(colMeans(MSK_Aneuploid[,c(3:41)], na.rm=TRUE )) )
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("High Purity", colMeans(subset(MSK_Aneuploid, `Tumor Purity`>80 )[,c(3:41)], na.rm=TRUE )  ))
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("Low Purity", colMeans(subset(MSK_Aneuploid, `Tumor Purity` <= 80 )[,c(3:41)], na.rm=TRUE)  ))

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
# plot.ChrmCNV_byPurity_MSK.pdf
# 5x6


MSK_Aneuploid2<- c("ALL", as.numeric(colMeans(MSK_Aneuploid[,c(3:41)], na.rm=TRUE )) )
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("High Purity", colMeans(subset(MSK_Aneuploid, `Tumor Purity`>80 )[,c(3:41)], na.rm=TRUE )  ))
MSK_Aneuploid2<- rbind(MSK_Aneuploid2, c("Low Purity", colMeans(subset(MSK_Aneuploid, `Tumor Purity` <= 80 )[,c(3:41)], na.rm=TRUE)  ))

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
# plot.ChrmCNV_byPurity_MSK.pdf
# 5x6


# Tries removing all non-aneuploid cell lines, but that didn't help much. Still much lower aneuploidy than other datasets. 

## Now plot percent gain and percent loss per chromosome arm: 
MSK_Aneuploidy 

Per.GainLoss.PerChrm_MSK<- data.frame(ChrmLoss = character(), 
                                       ChrmNeutral = character(), 
                                       ChrmGain = character() )
for (i in 3:41){
  Per.GainLoss.PerChrm_MSK<- rbind (Per.GainLoss.PerChrm_MSK, 100*prop.table(table(MSK_Aneuploidy[,i])))  # Get percent loss/gain per chrm arm
  
}
colnames(Per.GainLoss.PerChrm_MSK)<- c("Loss", "Neutral", "Gain")
Per.GainLoss.PerChrm_MSK$Chrm_Arm <- c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                        "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                        "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")

Per.GainLoss.PerChrm_MSK2<- melt(Per.GainLoss.PerChrm_MSK[,c(1,3,4)])
# plot by chrm number
Per.GainLoss.PerChrm_MSK2$Chrm_Arm <- factor(Per.GainLoss.PerChrm_MSK2$Chrm_Arm, level = unique(Per.GainLoss.PerChrm_MSK2$Chrm_Arm))
# Plot by most gained
Per.GainLoss.PerChrm_MSK<- Per.GainLoss.PerChrm_MSK[order(Per.GainLoss.PerChrm_MSK$Gain),]
Per.GainLoss.PerChrm_MSK2$Chrm_Arm <- factor(Per.GainLoss.PerChrm_MSK2$Chrm_Arm, level = Per.GainLoss.PerChrm_MSK$Chrm_Arm ) 


ggplot(Per.GainLoss.PerChrm_MSK2, aes(x=Chrm_Arm, y=value, fill= variable))+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("skyblue2", "indianred2"))+
  xlab("Chromosome")+
  ylab("Percent loss and gain")+
  theme_classic()
# Plot.ChrmGain.ChrmLoss.OrderGain_MSK_redblue.pdf 
# 11x5



#### DepMap vs. TCGA vs. MSK ####

DepMap.TCGA.MSK_Aneuploid<- c("DepMap Cell Lines", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
DepMap.TCGA.MSK_Aneuploid<- rbind(DepMap.TCGA.MSK_Aneuploid, c("TCGA Tumor", as.numeric(colMeans(TCGA_Aneuploidy[,14:52], na.rm=TRUE )) )) 
DepMap.TCGA.MSK_Aneuploid<- rbind(DepMap.TCGA.MSK_Aneuploid, c("MSK Tumor", as.numeric(colMeans(MSK_Aneuploid[,3:41], na.rm=TRUE )) )) 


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
# plot.ChrmCNV_Ploidy_DepMap.MSK.TCGA.pdf
# 7x6, portrait

# for comparison to other heatmaps, limits at -1 to 1: 
ggplot(DepMap.TCGA.MSK_Aneuploid_melt, aes(x= Database, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Database") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_Ploidy_DepMap.MSK.TCGA_Lim1.1.pdf
# 6x5 
# write.csv(DepMap.TCGA.MSK_Aneuploid, "Average.ChrmCN.PerDataset.DepMap.MSK.TCGA.csv")

colMeans(DepMap.TCGA.MSK_Aneuploid[,2:40])


## Percent chromosome arms that are aneuploid total: 
# DepMap
AllChrm.DepMap<-0
AneuploidChrm.DepMap<- 0
for (i in 2:40){
  AneuploidChrm.DepMap<- AneuploidChrm.DepMap+ sum(table(Arm_Call_Scores[,i])[c(1,3)])
  AllChrm.DepMap<- AllChrm.DepMap + sum(table(Arm_Call_Scores[,i]))
}
AneuploidChrm.DepMap/ AllChrm.DepMap 
#37.7% of DepMap chrm arms are aneuploid 


# TCGA
AllChrm.TCGA<-0
AneuploidChrm.TCGA<- 0
for (i in 14:52){
  AneuploidChrm.TCGA<- AneuploidChrm.TCGA+ sum(table(TCGA_Aneuploidy[,i])[c(1,3)])
  AllChrm.TCGA<- AllChrm.TCGA + sum(table(TCGA_Aneuploidy[,i]))
}
AneuploidChrm.TCGA/ AllChrm.TCGA 
#28.9% of TCGA chrm arms are aneuploid 



# MSK
AllChrm.MSK<-0
AneuploidChrm.MSK<- 0
for (i in 3:41){
  AneuploidChrm.MSK<- AneuploidChrm.MSK+ sum(table(MSK_Aneuploidy[,i])[c(1,3)])
  AllChrm.MSK<- AllChrm.MSK + sum(table(MSK_Aneuploidy[,i]))
}
AneuploidChrm.MSK/ AllChrm.MSK 
#16.9% of MSK chrm arms are aneuploid 



## Chromosomes with largest differences between DepMap and Tumor chromosome ratios: 
DepMap.TCGA.MSK_diff<- t(DepMap.TCGA.MSK_Aneuploid)

colnames(DepMap.TCGA.MSK_diff)<- DepMap.TCGA.MSK_diff[1,]
DepMap.TCGA.MSK_diff<- as.data.frame(DepMap.TCGA.MSK_diff)
DepMap.TCGA.MSK_diff$ChrmArm <- rownames(DepMap.TCGA.MSK_diff)
DepMap.TCGA.MSK_diff<- DepMap.TCGA.MSK_diff[-1,]
DepMap.TCGA.MSK_diff$`DepMap Cell Lines`<- as.numeric(DepMap.TCGA.MSK_diff$`DepMap Cell Lines`)
DepMap.TCGA.MSK_diff$`TCGA Tumor`<- as.numeric(DepMap.TCGA.MSK_diff$`TCGA Tumor`)
DepMap.TCGA.MSK_diff$`MSK Tumor`<- as.numeric(DepMap.TCGA.MSK_diff$`MSK Tumor`)


DepMap.TCGA.MSK_diff$DepMap_MSK_Diff<- abs(DepMap.TCGA.MSK_diff$`DepMap Cell Lines`-DepMap.TCGA.MSK_diff$`MSK Tumor`)
DepMap.TCGA.MSK_diff$DepMap_TCGA_Diff<- abs(DepMap.TCGA.MSK_diff$`DepMap Cell Lines`-DepMap.TCGA.MSK_diff$`TCGA Tumor`)



#### Average chromosome aneuploidy per genome doubling #####

head(Aneuploidy_Scores)
Cell_Lines_GD0<- subset(Aneuploidy_Scores, Genome.doublings ==0 )$DepMap_ID
Cell_Lines_GD1<- subset(Aneuploidy_Scores, Genome.doublings !=0 )$DepMap_ID
#Cell_Lines_GD2<- subset(Aneuploidy_Scores, Genome.doublings ==2 )$DepMap_ID

DepMap.Aneu.GD<- c("-", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_GD0)[,2:40])))
DepMap.Aneu.GD<- rbind(DepMap.Aneu.GD, c("+", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_GD1)[,2:40])  )))
#DepMap.Aneu.GD<- rbind(DepMap.Aneu.GD, c("2", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_GD2)[,2:40])  )))


DepMap.Aneu.GD<- as.data.frame(DepMap.Aneu.GD)
DepMap.Aneu.GD[, 2:40] <- sapply(DepMap.Aneu.GD[, 2:40], as.character)
DepMap.Aneu.GD[, 2:40] <- sapply(DepMap.Aneu.GD[, 2:40], as.numeric)
DepMap.Aneu.GD$`Genome Doubling`<- factor(DepMap.Aneu.GD$V1, levels = c("All" ,"-", "+")  )
DepMap.Aneu.GD$Mean<- rowMeans(DepMap.Aneu.GD[, 2:40])


#TCGA
TCGA_Aneuploid.GD<- c("-", colMeans(abs(subset(TCGA_Aneuploidy, Genome_doublings == 0 )[,14:52]), na.rm=TRUE )  )
TCGA_Aneuploid.GD<- rbind(TCGA_Aneuploid.GD, c("+", colMeans(abs(subset(TCGA_Aneuploidy, Genome_doublings != 0 )[,14:52]), na.rm=TRUE)  ))
#TCGA_Aneuploid.GD<- rbind(TCGA_Aneuploid.GD, c("2", colMeans(abs(subset(TCGA_Aneuploidy, Genome_doublings == 2 )[,14:52]), na.rm=TRUE)  ))

TCGA_Aneuploid.GD<- as.data.frame(TCGA_Aneuploid.GD)
TCGA_Aneuploid.GD[, 2:40] <- sapply(TCGA_Aneuploid.GD[, 2:40], as.character)
TCGA_Aneuploid.GD[, 2:40] <- sapply(TCGA_Aneuploid.GD[, 2:40], as.numeric)
TCGA_Aneuploid.GD$Genome_Doubling<- factor(TCGA_Aneuploid.GD$V1, levels = c("ALL" ,"-", "+", "2", "3+")  )
TCGA_Aneuploid.GD$Means<- rowMeans(TCGA_Aneuploid.GD[,2:40])


Aneu.GD<- data.frame(Genome_Doubling= c("-","+"), DepMap= DepMap.Aneu.GD$Mean, TCGA= TCGA_Aneuploid.GD$Means )
Aneu.GD_melt<- melt(Aneu.GD)

ggplot(Aneu.GD_melt, aes(x= variable, y=value, fill= Genome_Doubling))+
  geom_bar(position = "dodge", stat = "identity")+
  ylab("Frequency chromosome arm aneuploidy")+
  xlab("Genome doubling") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.PercentAneu_GenomeDoubling_DepMap.TCGA.pdf 
# 5x6 


# chi-squared : 
# TCGA: 
TGD0<- table(melt(abs(subset(TCGA_Aneuploidy, Genome_doublings == 0 )[,14:52]))$value)
TGD1<- table(melt(abs(subset(TCGA_Aneuploidy, Genome_doublings != 1 )[,14:52]))$value)
#TGD2<- table(melt(abs(subset(TCGA_Aneuploidy, Genome_doublings == 2 )[,14:52]))$value)

x<- chisq.test(rbind(TGD0, TGD1))
x$p.value # 0 



# t-test : 
# DepMap: 
DMGD0<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_GD0)[,2:40]))$value)
DMGD1<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_GD1)[,2:40]))$value)
#DMGD2<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_GD2)[,2:40]))$value)

x<- chisq.test(rbind(DMGD0, DMGD1))
x$p.value # 0 



#### Average chromosome aneuploidy per TP53 status #####

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

#DepMap
CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]
# CCLE_Mutations2<- subset(CCLE_Mutations2, isDeleterious == "True") # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, !(Variant_Classification %in% ignoreMutations))  # only look at mutations that NOT silent mutations or 5;UTR etc. mutations
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data
CRISPR_Gene_Effect2<- subset(CRISPR_Gene_Effect, X %in% Arm_Call_Scores$X)# only look at cells with chromosome arm data


Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID
Cell_Lines_TP53WT<- unique(CRISPR_Gene_Effect$X[!CRISPR_Gene_Effect$X %in% Cell_Lines_TP53Mut])


TP53_DepMap.Aneu<- c("TP53_WT", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53WT)[,2:40])))   
TP53_DepMap.Aneu<- rbind(TP53_DepMap.Aneu, c("TP53_Mut", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53Mut)[,2:40]))  ))

TP53_DepMap.Aneu<- data.frame(TP53_DepMap.Aneu)
TP53_DepMap.Aneu[, 2:40] <- sapply(TP53_DepMap.Aneu[, 2:40], as.character)
TP53_DepMap.Aneu[1, 2:40] <- as.numeric(TP53_DepMap.Aneu[1, 2:40])
TP53_DepMap.Aneu[2, 2:40] <- as.numeric(TP53_DepMap.Aneu[2, 2:40])
TP53_DepMap.Aneu$Mean <- c(mean(as.numeric(TP53_DepMap.Aneu[1, 2:40])), mean(as.numeric(TP53_DepMap.Aneu[2, 2:40])))


# MSK
MSK_TP53Mut<- subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
MSK_TP53WT<- unique(MSK_Mutation$Tumor_Sample_Barcode[!MSK_Mutation$Tumor_Sample_Barcode %in% Cell_Lines_TP53Mut])


TP53_MSK.Aneu<- c("TP53_WT", colMeans(abs(subset(MSK_Aneuploid, SAMPLE_ID %in% MSK_TP53WT)[,3:41]), na.rm=TRUE))   
TP53_MSK.Aneu<- rbind(TP53_MSK.Aneu, c("TP53_Mut", colMeans(abs(subset(MSK_Aneuploid, SAMPLE_ID %in% MSK_TP53Mut)[,3:41]), na.rm=TRUE)  ))

TP53_MSK.Aneu<- data.frame(TP53_MSK.Aneu)
TP53_MSK.Aneu[, 2:40] <- sapply(TP53_MSK.Aneu[, 2:40], as.character)
TP53_MSK.Aneu[1, 2:40] <- as.numeric(TP53_MSK.Aneu[1, 2:40])
TP53_MSK.Aneu[2, 2:40] <- as.numeric(TP53_MSK.Aneu[2, 2:40])
TP53_MSK.Aneu$Mean <- c(mean(as.numeric(TP53_MSK.Aneu[1, 2:40])), mean(as.numeric(TP53_MSK.Aneu[2, 2:40])))

# TCGA
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode #4434
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% Cell_Lines_TP53Mut]) #10,115

TP53_TCGA.Aneu<- c("TP53_WT", colMeans(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53WT)[,14:52]), na.rm=TRUE))   
TP53_TCGA.Aneu<- rbind(TP53_TCGA.Aneu, c("TP53_Mut", colMeans(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53Mut)[,14:52]), na.rm=TRUE)  ))

TP53_TCGA.Aneu<- data.frame(TP53_TCGA.Aneu)
TP53_TCGA.Aneu[, 2:40] <- sapply(TP53_TCGA.Aneu[, 2:40], as.character)
TP53_TCGA.Aneu[1, 2:40] <- as.numeric(TP53_TCGA.Aneu[1, 2:40])
TP53_TCGA.Aneu[2, 2:40] <- as.numeric(TP53_TCGA.Aneu[2, 2:40])
TP53_TCGA.Aneu$Mean <- c(mean(as.numeric(TP53_TCGA.Aneu[1, 2:40])), mean(as.numeric(TP53_TCGA.Aneu[2, 2:40])))

Aneu.TP53<- data.frame(TP53= factor(c("WT", "Mutant"), levels=c("WT", "Mutant")) , 
                       DepMap= TP53_DepMap.Aneu$Mean, 
                       MSK= TP53_MSK.Aneu$Mean, 
                       TCGA= TP53_TCGA.Aneu$Mean
)
Aneu.TP53_melt<- melt(Aneu.TP53)

ggplot(Aneu.TP53_melt, aes(x= variable, y=value, fill= TP53))+
  geom_bar(position = "dodge", stat = "identity")+
  ylab("Frequency chromosome arm aneuploidy")+
  xlab("TP53 status") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.PercentAneu_TP53.pdf 
# 4x5


# Chi-squared test : comparing neutral vs aneuploid categorical values
# TCGA: 
TCGA.TP53WT<- table(melt(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53WT)[,14:52]))$value)
TCGA.TP53Mut<- table(melt(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53Mut)[,14:52]))$value)

x<- chisq.test(rbind(TCGA.TP53WT, TCGA.TP53Mut))
x$p.value # 0


# chi-squared test : 
# DepMap: 
DepMap.TP53WT<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53WT)[,2:40]))$value)
DepMap.TP53Mut<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_TP53Mut)[,2:40]))$value)

x<- chisq.test(rbind(DepMap.TP53WT, DepMap.TP53Mut))
x$p.value # 2.169588e-90


# chi-squared MSK
MSK.TP53WT<- table(melt(abs(subset(MSK_Aneuploid, SAMPLE_ID %in% MSK_TP53WT)[,3:41]))$value)
MSK.TP53Mut<- table(melt(abs(subset(MSK_Aneuploid, SAMPLE_ID %in% MSK_TP53Mut)[,3:41]))$value)

x<- chisq.test(rbind(MSK.TP53WT, MSK.TP53Mut))
x$p.value # 0



#### Average chromosome aneuploidy per Primary/Metastasis #####

head(Aneuploidy_Scores)
Cell_Lines_Met<- subset(Cell_Info, PrimaryOrMetastasis =="Metastatic" )$ModelID
Cell_Lines_Pri<- subset(Cell_Info, PrimaryOrMetastasis == "Primary")$ModelID

DepMap.Aneu.PriMet<- c("Primary", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_Pri)[,2:40])))
DepMap.Aneu.PriMet<- rbind(DepMap.Aneu.PriMet, c("Metastasis", colMeans(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_Met)[,2:40])  )))

DepMap.Aneu.PriMet<- as.data.frame(DepMap.Aneu.PriMet)

DepMap.Aneu.PriMet[, 2:40] <- sapply(DepMap.Aneu.PriMet[, 2:40], as.character)
DepMap.Aneu.PriMet[, 2:40] <- sapply(DepMap.Aneu.PriMet[, 2:40], as.numeric)
DepMap.Aneu.PriMet$Mean<- rowMeans(DepMap.Aneu.PriMet[, 2:40])
DepMap.Aneu.PriMet$Mean


#TCGA
TCGA_Met<- subset(TCGA_Sample, SAMPLE_TYPE =="Metastasis" )$SAMPLE_ID
TCGA_Pri<- subset(TCGA_Sample, SAMPLE_TYPE == "Primary")$SAMPLE_ID

TCGA_Aneuploid.PriMet<- c("Primary", colMeans(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_Pri )[,14:52]), na.rm=TRUE )  )
TCGA_Aneuploid.PriMet<- rbind(TCGA_Aneuploid.PriMet, c("Metastasis", colMeans(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_Met  )[,14:52]), na.rm=TRUE)  ))

TCGA_Aneuploid.PriMet<- as.data.frame(TCGA_Aneuploid.PriMet)
TCGA_Aneuploid.PriMet[, 2:40] <- sapply(TCGA_Aneuploid.PriMet[, 2:40], as.character)
TCGA_Aneuploid.PriMet[, 2:40] <- sapply(TCGA_Aneuploid.PriMet[, 2:40], as.numeric)
TCGA_Aneuploid.PriMet$Mean<- rowMeans(TCGA_Aneuploid.PriMet[,2:40])
TCGA_Aneuploid.PriMet$Mean



# MSK
MSK_Pri<- subset(MSK_Info, `Sample Type` == "Primary" & `Metastatic patient` == FALSE)$`Sample ID` #Primary sample from  Primary patient
MSK_PriMet<- subset(MSK_Info, `Sample Type` == "Primary" & `Metastatic patient` == TRUE)$`Sample ID`
MSK_Met<- subset(MSK_Info, `Sample Type` == "Metastasis" & `Metastatic patient` == TRUE)$`Sample ID`

MSK_Aneuploid.PriMet<- c("Primary", colMeans(abs(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Pri )[,3:41]), na.rm=TRUE )  )
MSK_Aneuploid.PriMet<- rbind(MSK_Aneuploid.PriMet, c("Primary tumor in matestatic patient", colMeans(abs(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_PriMet )[,3:41]), na.rm=TRUE)  ))
MSK_Aneuploid.PriMet<- rbind(MSK_Aneuploid.PriMet, c("Metastasis", colMeans(abs(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Met  )[,3:41]), na.rm=TRUE)  ))

MSK_Aneuploid.PriMet<- as.data.frame(MSK_Aneuploid.PriMet)
MSK_Aneuploid.PriMet[, 2:40] <- sapply(MSK_Aneuploid.PriMet[, 2:40], as.character)
MSK_Aneuploid.PriMet[, 2:40] <- sapply(MSK_Aneuploid.PriMet[, 2:40], as.numeric)
MSK_Aneuploid.PriMet$Mean<- rowMeans(MSK_Aneuploid.PriMet[,2:40])
MSK_Aneuploid.PriMet$Mean

Aneu.PriMet<- data.frame(Status= c("Primary", "Primary tumor in matestatic patient", "Metastasis"), 
                         DepMap= c(DepMap.Aneu.PriMet$Mean[1], NA, DepMap.Aneu.PriMet$Mean[2]), 
                         MSK= MSK_Aneuploid.PriMet$Mean, 
                         TCGA=  c(TCGA_Aneuploid.PriMet$Mean[1], NA, TCGA_Aneuploid.PriMet$Mean[2]))
Aneu.PriMet_melt<- melt(Aneu.PriMet)


ggplot(Aneu.PriMet_melt, aes(x= variable, y=value, fill= Status))+
  geom_bar(position = "dodge", stat = "identity")+
  ylab("Frequency chromosome arm aneuploidy")+
  xlab("Tumor Status") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.PercentAneu_Metastasis.pdf 
# 5x6 


# chi-squared: 
# TCGA: 
TPri<- table(melt(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_Pri )[,14:52]))$value)
TMet<- table(melt(abs(subset(TCGA_Aneuploidy, Sample %in% TCGA_Met )[,14:52]))$value)

x<- chisq.test(rbind(TPri, TMet))
x$p.value # 7.127732e-109


# chi-squared: 
# DepMap: 
DMPri<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_Pri)[,2:40]))$value)
DMMet<- table(melt(abs(subset(Arm_Call_Scores, X %in% Cell_Lines_Met)[,2:40]))$value)

x<- chisq.test(rbind(DMPri, DMMet))
x$p.value # 4.405897e-16


# chi-squared: 
# MSK: 
MSKPP<- table(melt(abs(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Pri )[,3:41]))$value)
MSKPM<- table(melt(abs(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_PriMet )[,3:41]))$value)
MSKMM<- table(melt(abs(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_Met )[,3:41]))$value)

x<- chisq.test(rbind(MSKPP, MSKPM))
x$p.value # 0
x<- chisq.test(rbind(MSKPP, MSKMM))
x$p.value # 0
x<- chisq.test(rbind(MSKPM, MSKMM))
x$p.value # 7.018681e-191



#### Largest differences in gain or loss ####
Per.GainLoss.PerChrm_MSK2
Per.GainLoss.PerChrm_TCGA2
Per.GainLoss.PerChrm2

# Merge DepMap, MSK, TCGA
GainLoss.PerChrm.DepMap.MSK<- merge(Per.GainLoss.PerChrm2, Per.GainLoss.PerChrm_MSK2, by.x=c("Chrm_Arm", "variable"), by.y= c("Chrm_Arm", "variable"))
GainLoss.PerChrm.DepMap.TCGA<- merge(Per.GainLoss.PerChrm2, Per.GainLoss.PerChrm_TCGA2, by.x=c("Chrm_Arm", "variable"), by.y= c("Chrm_Arm", "variable"))


# find difference between percent gain DepMap-MSK, DepMap-TCGA, Loss DepMap-MSK, Loss DepMap-TCGA
GainLoss.PerChrm.DepMap.MSK$Diff<- GainLoss.PerChrm.DepMap.MSK$value.y - GainLoss.PerChrm.DepMap.MSK$value.x #Percent gain/loss in MSK minus DepMap
GainLoss.PerChrm.DepMap.MSK$RankDepMap<- rank(GainLoss.PerChrm.DepMap.MSK$value.x)
GainLoss.PerChrm.DepMap.MSK$RankMSK<- rank(GainLoss.PerChrm.DepMap.MSK$value.y)
GainLoss.PerChrm.DepMap.MSK$RankDiff<- GainLoss.PerChrm.DepMap.MSK$RankMSK - GainLoss.PerChrm.DepMap.MSK$RankDepMap
GainLoss.PerChrm.DepMap.MSK<- GainLoss.PerChrm.DepMap.MSK[order(GainLoss.PerChrm.DepMap.MSK$RankDiff),] #Percent gain/loss in TCGA minus DepMap



GainLoss.PerChrm.DepMap.TCGA$Diff<- GainLoss.PerChrm.DepMap.TCGA$value.y - GainLoss.PerChrm.DepMap.TCGA$value.x
GainLoss.PerChrm.DepMap.TCGA$RankDepMap<- rank(GainLoss.PerChrm.DepMap.TCGA$value.x)
GainLoss.PerChrm.DepMap.TCGA$RankTCGA<- rank(GainLoss.PerChrm.DepMap.TCGA$value.y)
GainLoss.PerChrm.DepMap.TCGA$RankDiff<- GainLoss.PerChrm.DepMap.TCGA$RankTCGA - GainLoss.PerChrm.DepMap.TCGA$RankDepMap
GainLoss.PerChrm.DepMap.TCGA<- GainLoss.PerChrm.DepMap.TCGA[order(GainLoss.PerChrm.DepMap.TCGA$RankDiff),] #Percent gain/loss in TCGA minus DepMap

#write.csv(GainLoss.PerChrm.DepMap.TCGA, "RankTest.ChrmGainLossFreq.DepMap.TCGA.csv")
# More common DepMap: 19p gain, 22q gain, 3p gain, 1q gain
# More common TCGA:  8q loss, 1q loss, 7p loss, 1p gain
#write.csv(GainLoss.PerChrm.DepMap.MSK, "RankTest.ChrmGainLossFreq.DepMap.MSK.csv") 
# More common in DepMap: 3p gain, 18q gain, 20q loss, 22q gain 
# More common in MSK: 2q loss, 7q loss, 8q loss, 1q loss and 2p loss 


#Plot DepMap vs TCGA
Per.GainLoss.PerChrm_D.T<- merge(Per.GainLoss.PerChrm2, Per.GainLoss.PerChrm_TCGA2, by.x= c("Chrm_Arm", "variable"), by.y=c("Chrm_Arm", "variable")) 

ggplot(subset(Per.GainLoss.PerChrm_D.T, variable=="Gain"), aes(x=value.x, y=value.y, label = Chrm_Arm))+
  geom_point()+
  geom_text(aes(label=ifelse(value.x>0, as.character(Chrm_Arm),'')),hjust=0,vjust=0)+
  stat_smooth(method=lm, color = "red")+
  xlab("Frequency of chromosome gain (DepMap cell line)")+
  ylab("Frequency of chromosome gain (TCGA tumors)")+
  theme_classic()
# Plot.ChrmGain.DepMap.TCGA.pdf 
# 4x4


ggplot(subset(Per.GainLoss.PerChrm_D.T, variable=="Loss"), aes(x=value.x, y=value.y, label = Chrm_Arm))+
  geom_point()+
  geom_text(aes(label=ifelse(value.x>0, as.character(Chrm_Arm),'')),hjust=0,vjust=0)+
  stat_smooth(method=lm, color = "red")+
  xlab("Frequency of chromosome loss (DepMap cell line)")+
  ylab("Frequency of chromosome loss (TCGA tumors)")+
  theme_classic()
# Plot.ChrmLoss.DepMap.TCGA.pdf 
# 4x4


#Plot DepMap vs MSK
Per.GainLoss.PerChrm_D.M<- merge(Per.GainLoss.PerChrm2, Per.GainLoss.PerChrm_MSK2, by.x= c("Chrm_Arm", "variable"), by.y=c("Chrm_Arm", "variable")) 

ggplot(subset(Per.GainLoss.PerChrm_D.M, variable=="Gain"), aes(x=value.x, y=value.y, label = Chrm_Arm))+
  geom_point()+
  geom_text(aes(label=ifelse(value.x>0, as.character(Chrm_Arm),'')),hjust=0,vjust=0)+
  stat_smooth(method=lm, color = "red")+
  xlab("Frequency of chromosome gain (DepMap cell line)")+
  ylab("Frequency of chromosome gain (MSK tumors)")+
  theme_classic()
# Plot.ChrmGain.DepMap.MSK.pdf 
# 11x5

ggplot(subset(Per.GainLoss.PerChrm_D.M, variable=="Loss"), aes(x=value.x, y=value.y, label = Chrm_Arm))+
  geom_point()+
  geom_text(aes(label=ifelse(value.x>0, as.character(Chrm_Arm),'')),hjust=0,vjust=0)+
  stat_smooth(method=lm, color = "red")+
  xlab("Frequency of chromosome loss (DepMap cell line)")+
  ylab("Frequency of chromosome loss (MSK tumors)")+
  theme_classic()
# Plot.ChrmLoss.DepMap.MSK.pdf 
# 11x5


# Correlation between percent gain and loss in DepMap and tumor datasets
cor.test(subset(Per.GainLoss.PerChrm_D.M, variable=="Loss")$value.x, subset(Per.GainLoss.PerChrm_D.M, variable=="Loss")$value.y)
# 0.842 p =1.937e-11
cor.test(subset(Per.GainLoss.PerChrm_D.M, variable=="Gain")$value.x, subset(Per.GainLoss.PerChrm_D.M, variable=="Gain")$value.y)
# 0.906 p= 2.102e-15
cor.test(subset(Per.GainLoss.PerChrm_D.T, variable=="Loss")$value.x, subset(Per.GainLoss.PerChrm_D.T, variable=="Loss")$value.y)
# 0.900 p =6.22e-15
cor.test(subset(Per.GainLoss.PerChrm_D.T, variable=="Gain")$value.x, subset(Per.GainLoss.PerChrm_D.T, variable=="Gain")$value.y)
# 0.934 p= 4.420666e-18


Per.GainLoss.PerChrm_D.M.T<- merge(Per.GainLoss.PerChrm_D.M, Per.GainLoss.PerChrm_TCGA2, by.x= c("Chrm_Arm", "variable"), by.y=c("Chrm_Arm", "variable"))
colnames(Per.GainLoss.PerChrm_D.M.T)<- c("Chrm_Arm", "variable","DepMap", "MSK", "TCGA")
Per.GainLoss.PerChrm_D.M.T$TCGA.min.DepMap<- Per.GainLoss.PerChrm_D.M.T$TCGA - Per.GainLoss.PerChrm_D.M.T$DepMap
Per.GainLoss.PerChrm_D.M.T$MSK.min.DepMap<- Per.GainLoss.PerChrm_D.M.T$MSK - Per.GainLoss.PerChrm_D.M.T$DepMap
Per.GainLoss.PerChrm_D.M.T$Cutoff<- Per.GainLoss.PerChrm_D.M.T$TCGA.min.DepMap> 0 & Per.GainLoss.PerChrm_D.M.T$MSK.min.DepMap> 0


ggplot(subset(Per.GainLoss.PerChrm_D.M.T, variable == "Gain"), aes(x=TCGA.min.DepMap, y = MSK.min.DepMap, color = Cutoff))+ 
  geom_point()+
  geom_text(aes(label=as.character(Chrm_Arm)), hjust=0, vjust=0)+
  scale_color_manual(values=c("Black", "Red"))+
  xlab("Difference in Percent gain TCGA - Depmap")+
  ylab("Difference in Percent gain MSK - Depmap")+
  theme_classic()
# Plot.DiffMeanCN.TumorMinCell_Gain.pdf 
# 4x4


ggplot(subset(Per.GainLoss.PerChrm_D.M.T, variable == "Loss"), aes(x=TCGA.min.DepMap, y = MSK.min.DepMap, color = Cutoff))+ 
  geom_point()+
  geom_text(aes(label=as.character(Chrm_Arm)), hjust=0, vjust=0)+
  scale_color_manual(values=c("Black", "Red"))+
  xlab("Difference in Percent loss TCGA - Depmap")+
  ylab("Difference in Percent loss MSK - Depmap")+
  theme_classic()
# Plot.DiffMeanCN.TumorMinCell_Loss.pdf 
# 4x4


##### Chromosome gain/loss per Gene mutation ####
chroms <- expand.grid(c("p", "q"), c(seq(1, 22, 1), "X", "Y")) %>%
  apply(1, function(row) paste0(row[[2]], row[[1]]))

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)


#### DepMap ####
head(CCLE_Mutations)

CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]

CCLE_Mutations2<- subset(CCLE_Mutations2, !(Variant_Classification %in% ignoreMutations))  # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data
CRISPR_Gene_Effect2<- subset(CRISPR_Gene_Effect, X %in% Arm_Call_Scores$X)# only look at cells with chromosome arm data


#Mutant_subsets<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
Mutant_subsets<-  c("TP53", colMeans(subset(Arm_Call_Scores, X %in% 
                                              subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  )
Mutant_subsets<- rbind(Mutant_subsets, c("APC", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRAF", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "BRAF" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PTEN", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "PTEN" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KRAS", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "KRAS" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PIK3CA", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations, Hugo_Symbol == "PIK3CA" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("EGFR", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "EGFR" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("RB1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations, Hugo_Symbol == "RB1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRCA2", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "BRCA2" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ATM", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations, Hugo_Symbol == "ATM" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2D", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "KMT2D" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("NF1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations, Hugo_Symbol == "NF1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("CTNNB1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations, Hugo_Symbol == "CTNNB1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("TRRAP", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "TRRAP" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))

Mutant_subsets<- rbind(Mutant_subsets, c("LRP1B", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "LRP1B" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FAT4", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "FAT4" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2C", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "KMT2C" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ARID1A", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations, Hugo_Symbol == "ARID1A" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FAT1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "FAT1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ZFHX3", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "ZFHX3" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("CREBBP", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations, Hugo_Symbol == "CREBBP" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("GRIN2A", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations, Hugo_Symbol == "GRIN2A" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PDE4DIP", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                      subset(CCLE_Mutations, Hugo_Symbol == "PDE4DIP" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PTPRT", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "PTPRT" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ERBB4", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "ERBB4" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2A", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "KMT2A" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("UBR5", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "UBR5" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("NOTCH1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations, Hugo_Symbol == "NOTCH1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("MTOR", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations, Hugo_Symbol == "MTOR" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("MED12", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations, Hugo_Symbol == "MED12" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))


Mutant_subsets<- as.data.frame(Mutant_subsets)
colnames(Mutant_subsets)<- c("Mutant", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mutant_subsets[, 2:40] <- sapply(Mutant_subsets[, 2:40], as.character)
Mutant_subsets[, 2:40] <- sapply(Mutant_subsets[, 2:40], as.numeric)
Mutant_subsets$Mutant<- factor(Mutant_subsets$Mutant, levels = c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR" ))

Mutant_subsets_melt<- melt(Mutant_subsets) 
Mutant_subsets_melt$variable <- factor(Mutant_subsets_melt$variable, level = unique(rev(Mutant_subsets_melt$variable)))

ggplot(Mutant_subsets_melt, aes(x= Mutant, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Mutant Status: DepMap") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.7, 0.7),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
## plot.chrmCNV.perMutation_DepMap.pdf
#10x10



#  CRISPR screen beta score per gene X 
#  Seperate cells based on chromosome gain, neutral or loss 
#  Significant difference in gene CRISPR score per chromosome ploidy? 

GeneX<- "TP53"
Gain<- subset(Arm_Call_Scores, X12p > 0)$X
Neutral<- subset(Arm_Call_Scores, X12p == 0)$X
Loss<- subset(Arm_Call_Scores, X12p < 0)$X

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

CCLE_Mutations2<- subset(CCLE_Mutations2, !(Variant_Classification %in% ignoreMutations))  # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data
CRISPR_Gene_Effect2<- subset(CRISPR_Gene_Effect, X %in% Arm_Call_Scores$X)# only look at cells with chromosome arm data


Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID
Cell_Lines_TP53WT<- unique(CRISPR_Gene_Effect$X[!CRISPR_Gene_Effect$X %in% Cell_Lines_TP53Mut])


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
                       name="DepMap\nChrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CNV.TP53.pdf


# Chromosome 1 only: 
ggplot(TP53_subsets_melt[c(1:4),], aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("TP53 Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.52, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.Chrm1.TP53.pdf



GeneX<- "TP53"
Gain<- subset(Arm_Call_Scores, X1q > 0)$X
Neutral<- subset(Arm_Call_Scores, X1q == 0)$X
Loss<- subset(Arm_Call_Scores, X1q < 0)$X

Mutant_GeneX<- subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID
NoMutant_GeneX<- setdiff(Arm_Call_Scores$X, Mutant_GeneX) 

test<- data.frame(Mutant= c(length(intersect(Mutant_GeneX, Gain)), length(intersect(Mutant_GeneX, Neutral)), length(intersect(Mutant_GeneX, Loss))), 
                  No.Mutant = c(length(intersect(NoMutant_GeneX, Gain)), length(intersect(NoMutant_GeneX, Neutral)), length(intersect(NoMutant_GeneX, Loss)))  )

rownames(test) <- c("Gain", "Neutral", "loss")
test
chisq.test(test, correct = FALSE)
# 1q gain more common in TP53-WT cell lines
# p= 5.0E-4



GeneX<- "TP53"
Gain<- subset(Arm_Call_Scores, X17q > 0)$X
Neutral<- subset(Arm_Call_Scores, X17q == 0)$X
Loss<- subset(Arm_Call_Scores, X17q < 0)$X

Mutant_GeneX<- subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID
NoMutant_GeneX<- setdiff(Arm_Call_Scores$X, Mutant_GeneX) 

test<- data.frame(Mutant= c(length(intersect(Mutant_GeneX, Gain)), length(intersect(Mutant_GeneX, Neutral)), length(intersect(Mutant_GeneX, Loss))), 
                  No.Mutant = c(length(intersect(NoMutant_GeneX, Gain)), length(intersect(NoMutant_GeneX, Neutral)), length(intersect(NoMutant_GeneX, Loss)))  )

rownames(test) <- c("Gain", "Neutral", "loss")
test

chisq.test(test, correct = FALSE)
# chrm 17q loss more common in TP53 mutant
# chrm 17p loss more common in TP53 mutant
# p value = 9.0E-7 



#### TCGA TP53: 1q not more gained in TP53 WT  ####
ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% Cell_Lines_TP53Mut])


TP53_subsets_TCGA<- c("TP53_WT", colMeans(subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53WT)[,14:52], na.rm=TRUE))   
TP53_subsets_TCGA<- rbind(TP53_subsets_TCGA, c("TP53_Mut", colMeans(subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53Mut)[,14:52], na.rm=TRUE)  ))


TP53_subsets_TCGA<- as.data.frame(TP53_subsets_TCGA)
colnames(TP53_subsets_TCGA)<- c("Ploidy", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                           "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                           "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TP53_subsets_TCGA[, 2:40] <- sapply(TP53_subsets_TCGA[, 2:40], as.character)
TP53_subsets_TCGA[, 2:40] <- sapply(TP53_subsets_TCGA[, 2:40], as.numeric)
TP53_subsets_TCGA$Ploidy<- factor(TP53_subsets_TCGA$Ploidy, levels = c("TP53_WT" ,"TP53_Mut")  )
TP53_TCGA_melt<- melt(TP53_subsets_TCGA) 
TP53_TCGA_melt$variable <- factor(TP53_TCGA_melt$variable, level = unique(rev(TP53_TCGA_melt$variable)))


ggplot(TP53_TCGA_melt, aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("TCGA TP53 Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.6, 0.6),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TCGA.CNV.TP53.pdf


# Chromosome 1 only: 
ggplot(TP53_TCGA_melt[c(1:4),], aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("TCGA TP53 Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.52, 0.5),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# 1q note more gained in TP53 WT # plot.TCGA.Chrm1.TP53.pdf




#### MSK TP53 ####
ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

MSK_TP53Mut<- subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
MSK_TP53WT<- unique(MSK_Mutation$Tumor_Sample_Barcode[!MSK_Mutation$Tumor_Sample_Barcode %in% Cell_Lines_TP53Mut])


TP53_subsets_MSK<- c("TP53_WT", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_TP53WT)[,3:41], na.rm=TRUE))   
TP53_subsets_MSK<- rbind(TP53_subsets_MSK, c("TP53_Mut", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% MSK_TP53Mut)[,3:41], na.rm=TRUE)  ))


TP53_subsets_MSK<- as.data.frame(TP53_subsets_MSK)
colnames(TP53_subsets_MSK)<- c("Ploidy", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TP53_subsets_MSK[, 2:40] <- sapply(TP53_subsets_MSK[, 2:40], as.character)
TP53_subsets_MSK[, 2:40] <- sapply(TP53_subsets_MSK[, 2:40], as.numeric)
TP53_subsets_MSK$Ploidy<- factor(TP53_subsets_MSK$Ploidy, levels = c("TP53_WT" ,"TP53_Mut")  )
TP53_MSK_melt<- melt(TP53_subsets_MSK) 
TP53_MSK_melt$variable <- factor(TP53_MSK_melt$variable, level = unique(rev(TP53_MSK_melt$variable)))


ggplot(TP53_MSK_melt, aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("TCGA TP53 Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.6, 0.6),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CNV.TP53.pdf


# Chromosome 1 only: 
ggplot(TP53_MSK_melt[c(1:4),], aes(x= Ploidy, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("TCGA TP53 Status") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.52, 0.52),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.Chrm1.TP53.pdf




#### DepMap other mutation aneuploidy patterns ####
genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)
head(CCLE_Mutations)

GeneList<- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)

CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]

CCLE_Mutations2<- subset(CCLE_Mutations2, !(Variant_Classification %in% ignoreMutations))  # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data

MutantGenes<- count(CCLE_Mutations2$Hugo_Symbol)
MutantGenes<- MutantGenes[order(-MutantGenes$freq),]
MutantGenes[1:30,1]
# Genes that have 80+ DepMap cells with mutations: TP53, KMT2D, ARID1A, APC, PTEN, RB1, NF1, KMT2C, 


# APC, ARID1A, ATM, ATRX, BRAF, BRCA2, CDKN2A, CREBBP, EGFR, FAT1, FBXW7, GRIN2A, KMT2C, 
# KMT2D, KRAS, NF1, NOTCH1, PIK3CA, PTEN, PTPRD, PTPRT, RB1, SMAD4, TP53, ZFHX3


#Mutant_subsets<- c("All", as.numeric(colMeans(Arm_Call_Scores[,2:40]))  )
Mutant_subsets<-  c("TP53", colMeans(subset(Arm_Call_Scores, X %in% 
                                              subset(CCLE_Mutations2, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  )
Mutant_subsets<- rbind(Mutant_subsets, c("APC", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations2, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRAF", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "BRAF" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PTEN", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "PTEN" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KRAS", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "KRAS" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PIK3CA", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations2, Hugo_Symbol == "PIK3CA" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("EGFR", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "EGFR" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("RB1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations2, Hugo_Symbol == "RB1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("BRCA2", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "BRCA2" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ATM", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations2, Hugo_Symbol == "ATM" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2D", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "KMT2D" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("NF1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                  subset(CCLE_Mutations2, Hugo_Symbol == "NF1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("CTNNB1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations2, Hugo_Symbol == "CTNNB1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("TRRAP", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "TRRAP" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))

Mutant_subsets<- rbind(Mutant_subsets, c("LRP1B", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "LRP1B" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FAT4", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "FAT4" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2C", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "KMT2C" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ARID1A", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations2, Hugo_Symbol == "ARID1A" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("FAT1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "FAT1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ZFHX3", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "ZFHX3" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("CREBBP", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations2, Hugo_Symbol == "CREBBP" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("GRIN2A", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations2, Hugo_Symbol == "GRIN2A" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PDE4DIP", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                      subset(CCLE_Mutations2, Hugo_Symbol == "PDE4DIP" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("PTPRT", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "PTPRT" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("ERBB4", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "ERBB4" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("KMT2A", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "KMT2A" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("UBR5", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "UBR5" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("NOTCH1", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                     subset(CCLE_Mutations2, Hugo_Symbol == "NOTCH1" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("MTOR", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                   subset(CCLE_Mutations2, Hugo_Symbol == "MTOR" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))
Mutant_subsets<- rbind(Mutant_subsets, c("MED12", colMeans(subset(Arm_Call_Scores, X %in% 
                                                                    subset(CCLE_Mutations2, Hugo_Symbol == "MED12" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)[,2:40])  ))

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
  xlab("Mutant Status DepMap") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.chrmCNV.perMutation_DepMap.pdf
# 8x8



#### DepMap Mutation Co-Occurrence ######

# For each mutation get Mutant and non-Mutant data
#   get chromosome gain vs neutral/loss data
#   get chromosome loss vs neutral/gain data
# Do fisher exact test per chromosome arm on mutant vs no mutant
# Put it into a dataset

MutationList <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)

chroms <- expand.grid(c("p", "q"), c(seq(1, 22, 1), "X", "Y")) %>%
  apply(1, function(row) paste0(row[[2]], row[[1]]))

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA" )

DepMap.MutualExclusivity.PerMutant<- data.frame(GeneMut= as.character(), 
                                              Chrm_arm = as.character(), 
                                              Dataset = as.character(),
                                              
                                              NoGain.NoMut = numeric(), 
                                              Gain.Mut	= numeric(), 
                                              Gain.NoMut = numeric(), 
                                              NoGain.Mut = numeric(), 
                                              GainvsNeutralLoss_P = numeric(), 
                                              GainvsNeutralLoss_OddsRatio = numeric(),
                                              
                                              NoLoss.NoMut = numeric(), 
                                              Loss.Mut	= numeric(), 
                                              NoLoss.Mut = numeric(), 
                                              Loss.NoMut = numeric(), 
                                              LossvsNeutralGain_P = numeric(), 
                                              LossvsNeutralGain_OddsRatio = numeric() )   

for (Mutant in 1:length(MutationList)){  #Per mutation 
  Mut_Tumors<- subset(CCLE_Mutations, Hugo_Symbol == MutationList[Mutant] & 
                        !(Variant_Classification %in% ignoreMutations))$DepMap_ID
  NoMut_Tumors<- subset(Arm_Call_Scores, ! X %in% Mut_Tumors)$X
  
  
  
  for (i in 2:40){ # Per chromosome arm ***
    NoGain.NoMutx <- length(subset(Arm_Call_Scores, X %in% NoMut_Tumors & !Arm_Call_Scores[i] == 1)$X)
    Gain.NoMutx <- length(subset(Arm_Call_Scores, X %in% NoMut_Tumors & Arm_Call_Scores[i] == 1 )$X)
    Gain.Mutx	<- length(subset(Arm_Call_Scores, X %in% Mut_Tumors & Arm_Call_Scores[i] == 1 )$X)
    NoGain.Mutx <- length(subset(Arm_Call_Scores, X %in% Mut_Tumors & !Arm_Call_Scores[i] == 1 )$X)
    GainvsNeutralLoss_test <- fisher.test(data.frame( NoMut = c(NoGain.NoMutx, Gain.NoMutx), 
                                                      Mutation = c(NoGain.Mutx, Gain.Mutx) ))
    
    NoLoss.NoMutx = length(subset(Arm_Call_Scores, X %in% NoMut_Tumors & !Arm_Call_Scores[i] == -1)$X)
    Loss.NoMutx	= length(subset(Arm_Call_Scores, X %in% NoMut_Tumors & Arm_Call_Scores[i] == -1)$X)
    NoLoss.Mutx = length(subset(Arm_Call_Scores, X %in% Mut_Tumors & !Arm_Call_Scores[i] == -1)$X)
    Loss.Mutx = length(subset(Arm_Call_Scores, X %in% Mut_Tumors & Arm_Call_Scores[i] == -1)$X)
    LossvsNeutralGain_test <- fisher.test(data.frame( NoMut = c(NoLoss.NoMutx, Loss.NoMutx), 
                                                      Mutation = c(NoLoss.Mutx, Loss.Mutx)))
    
    DepMap.MutualExclusivity.PerMutant<- rbind(DepMap.MutualExclusivity.PerMutant, 
                                             data.frame(GeneMut= MutationList[Mutant],
                                                        Chrm_arm = colnames(Arm_Call_Scores)[i],
                                                        Dataset = "CCLE_mutations",
                                                        
                                                        NoGain.NoMut = NoGain.NoMutx,
                                                        Gain.NoMut = Gain.NoMutx, 
                                                        NoGain.Mut = NoGain.Mutx,  
                                                        Gain.Mut	= Gain.Mutx, 
                                                        GainvsNeutralLoss_P = GainvsNeutralLoss_test$p.value, 
                                                        GainvsNeutralLoss_OddsRatio = GainvsNeutralLoss_test$estimate,
                                                        
                                                        NoLoss.NoMut = NoLoss.NoMutx, 
                                                        Loss.NoMut = Loss.NoMutx, 
                                                        NoLoss.Mut = NoLoss.Mutx, 
                                                        Loss.Mut	= Loss.Mutx,
                                                        LossvsNeutralGain_P = LossvsNeutralGain_test$p.value, 
                                                        LossvsNeutralGain_OddsRatio = LossvsNeutralGain_test$estimate ) )
    
  }
}


head(DepMap.MutualExclusivity.PerMutant)
DepMap.MutualExclusivity.PerMutant$log2OddsRatio_Gain<- log2(DepMap.MutualExclusivity.PerMutant$GainvsNeutralLoss_OddsRatio)
DepMap.MutualExclusivity.PerMutant$log2OddsRatio_Loss<- log2(DepMap.MutualExclusivity.PerMutant$LossvsNeutralGain_OddsRatio)
DepMap.MutualExclusivity.PerMutant$Chrm_arm<- sub('.', '', DepMap.MutualExclusivity.PerMutant$Chrm_arm) # turn arm label from "x1q" into "1q"
DepMap.MutualExclusivity.PerMutant$Chrm_arm<- factor(DepMap.MutualExclusivity.PerMutant$Chrm_arm, 
                                                     levels = c("22q","21q","20q", "20p", "19q", "19p", "18q", "18p", "17q", "17p", "16q", "16p", 
                                                                "15q", "14q", "13q","12q", "12p", "11q","11p",  "10q", "10p","9q",  "9p", "8q","8p",
                                                                "7q", "7p", "6q","6p","5q",   "5p", "4q", "4p","3q", "3p", "2q", "2p", "1q","1p") )


ggplot(DepMap.MutualExclusivity.PerMutant, aes(x=GeneMut, y=Chrm_arm, fill = log2OddsRatio_Gain))+
  geom_tile()+
  xlab("Chromosome arm")+
  ylab("Gene Mutation") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Gain") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CoOccurance.PerMutant_Gain_lim5.pdf
# 10x10


ggplot(DepMap.MutualExclusivity.PerMutant, aes(x=GeneMut, y=Chrm_arm, fill = log2OddsRatio_Loss))+
  geom_tile()+
  xlab("Chromosome arm")+
  ylab("Gene Mutation") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CoOccurance.PerMutant_Loss_lim5.pdf
# 10x10


# volcano plot significance vs difference: 
DepMap.MutualExclusivity.PerMutant$Gene_chrm<-paste(DepMap.MutualExclusivity.PerMutant$GeneMut, DepMap.MutualExclusivity.PerMutant$Chrm_arm)


## Plot ratio and p-value
# Loss: 
ggplot(DepMap.MutualExclusivity.PerMutant, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Mut_Loss.pdf
# 5x5


# Gain: 
ggplot(DepMap.MutualExclusivity.PerMutant, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>1 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Mut_Gain.pdf
# 5x5
# write.csv(DepMap.MutualExclusivity.PerMutant, "DepMap.MutualExclusivity.PerMutant.csv")


# seperate TP53 from others: 
#TP53 Only 
DepMap.MutualExclusivity.TP53<- subset(DepMap.MutualExclusivity.PerMutant, GeneMut == "TP53")


## Plot ratio and p-value
# Loss: 
ggplot(DepMap.MutualExclusivity.TP53, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>0.5 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_x_continuous(limits= c(-3.25, 2.5))+
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Mut_Loss_TP53.pdf
# 5x5


# Gain: 
ggplot(DepMap.MutualExclusivity.TP53, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>0.5 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  scale_x_continuous(limits= c(-3.25, 2.5))+
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Mut_Gain_TP53.pdf
# 5x5




# No TP53: 
DepMap.MutualExclusivity.PerMutant_NoTP53<- subset(DepMap.MutualExclusivity.PerMutant, GeneMut != "TP53")

## Plot ratio and p-value
# Loss: 
ggplot(DepMap.MutualExclusivity.PerMutant_NoTP53, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>0.5 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_x_continuous(limits= c(-3.25, 2.5))+
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Mut_Loss_NoTP53.pdf
# 5x5


# Gain: 
ggplot(DepMap.MutualExclusivity.PerMutant_NoTP53, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>0.5 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  scale_x_continuous(limits= c(-3.25, 2.5))+
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Mut_Gain_NoTP53.pdf
# 5x5



# Oncogene and TSG with chromosome loci
TCG.Onco.Loci<- c("TP53 17p", "PIK3CA 3q", "LRP1B 2q", "KRAS 12p", "APC 5q", "FAT4 4q", "KMT2D 12q", "KMT2C 7q", "BRAF 7q", "ARID1A 1p", 
                  "FAT1 4q", "PTEN 10q", "ATM 11q", "ZFHX3 16q", "CREBBP 16p", "GRIN2A 16p", "NF1 17q", "PDE4DIP 1q", "PTPRT 20q", "TRRAP 7q", 
                  "ERBB4 2q", "KMT2A 11q", "RB1 13q", "BRCA2 13q", "UBR5 8q", "NOTCH1 9q", "MTOR 1p", "MED12 Xq", "CTNNB1 3p", "EGFR 7p")
TSG.Onco.DepMap.oddsratio<- subset(DepMap.MutualExclusivity.PerMutant, Gene_chrm %in% TCG.Onco.Loci)
TSG.Onco.DepMap.oddsratio
## Plot ratio and p-value
# Gain: 
ggplot(TSG.Onco.DepMap.oddsratio, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse( GainvsNeutralLoss_P< 0.05, 
                             as.character(Gene_chrm),'')),hjust=1,vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.DepMap.odssRatioPvalue_Mut_Gain_MutChrm.pdf
# 5x5


# Loss: 
ggplot(TSG.Onco.DepMap.oddsratio, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(LossvsNeutralGain_P< 0.05, 
                             as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.DepMap.odssRatioPvalue_Mut_Loss_MutationChrm.pdf
# 5x5


#### DepMap    APC, Colorectal and Ts13   overlap? #####

DepMap_APCMut_Ts13<- subset(Arm_Call_Scores, X %in% subset(CCLE_Mutations, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)
DepMap_APCWT_Ts13<- subset(Arm_Call_Scores, ! X %in% subset(CCLE_Mutations, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)


DepMap_APCWT_CRC_Ts13 <- subset(DepMap_APCWT_Ts13, X %in% 
                               subset(Cell_Info,  `OncotreeLineage` == "Bowel")$`ModelID`)
DepMap_APCWT_NotCRC_Ts13 <- subset(DepMap_APCWT_Ts13, X %in% 
                                  subset(Cell_Info,  ! `OncotreeLineage` == "Bowel")$`ModelID`)
DepMap_APCMut_CRC_Ts13 <- subset(DepMap_APCMut_Ts13, X %in% 
                                subset(Cell_Info,   `OncotreeLineage` == "Bowel")$`ModelID`)
DepMap_APCMut_NotCRC_Ts13 <- subset(DepMap_APCMut_Ts13, X %in% 
                                   subset(Cell_Info,  ! `OncotreeLineage` == "Bowel")$`ModelID`)



#              Number of cells with:     Loss/neutral 13       Gain 13          Ts13%
table(DepMap_APCMut_CRC_Ts13$X13q)     #         31              16             34.0%
table(DepMap_APCMut_NotCRC_Ts13$X13q)  #         102               3            2.8%
table(DepMap_APCWT_CRC_Ts13$X13q)      #         4               5              55.6%
table(DepMap_APCWT_NotCRC_Ts13$X13q)   #         764             74             8.8%



#### TCGA   other mutation aneuploidy patterns ####
genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)
head(TCGA_Mutation)

GeneList <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)


Mutant_subsets.TCGA<- c("TP53", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52], 
                                         na.rm=TRUE)  )# 1283)
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("APC", colMeans(subset(TCGA_Aneuploidy, 
                                                                          Sample %in% subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52], 
                                                                   na.rm=TRUE)  ))# 1283

Mutant_subsets.TCGA<-  c("TP53", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                  subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  )
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("APC", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                          subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("BRAF", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "BRAF" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("PTEN", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "PTEN" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("KRAS", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "KRAS" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("PIK3CA", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                             subset(TCGA_Mutation, Hugo_Symbol == "PIK3CA" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("EGFR", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "EGFR" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("RB1", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                          subset(TCGA_Mutation, Hugo_Symbol == "RB1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("BRCA2", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "BRCA2" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("ATM", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                          subset(TCGA_Mutation, Hugo_Symbol == "ATM" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("KMT2D", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "KMT2D" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("NF1", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                          subset(TCGA_Mutation, Hugo_Symbol == "NF1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("CTNNB1", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                             subset(TCGA_Mutation, Hugo_Symbol == "CTNNB1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("TRRAP", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "TRRAP" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))

Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("LRP1B", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "LRP1B" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("FAT4", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "FAT4" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("KMT2C", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "KMT2C" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("ARID1A", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                             subset(TCGA_Mutation, Hugo_Symbol == "ARID1A" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("FAT1", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "FAT1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("ZFHX3", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "ZFHX3" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("CREBBP", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                             subset(TCGA_Mutation, Hugo_Symbol == "CREBBP" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("GRIN2A", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                             subset(TCGA_Mutation, Hugo_Symbol == "GRIN2A" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("PDE4DIP", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                              subset(TCGA_Mutation, Hugo_Symbol == "PDE4DIP" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("PTPRT", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "PTPRT" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("ERBB4", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "ERBB4" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("KMT2A", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "KMT2A" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("UBR5", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "UBR5" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("NOTCH1", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                             subset(TCGA_Mutation, Hugo_Symbol == "NOTCH1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("MTOR", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                           subset(TCGA_Mutation, Hugo_Symbol == "MTOR" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))
Mutant_subsets.TCGA<- rbind(Mutant_subsets.TCGA, c("MED12", colMeans(subset(TCGA_Aneuploidy, Sample %in% 
                                                                            subset(TCGA_Mutation, Hugo_Symbol == "MED12" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,14:52],  na.rm=TRUE)  ))

Mutant_subsets.TCGA<- as.data.frame(Mutant_subsets.TCGA)
colnames(Mutant_subsets.TCGA)<- c("Mutant", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mutant_subsets.TCGA[, 2:40] <- sapply(Mutant_subsets.TCGA[, 2:40], as.character)
Mutant_subsets.TCGA[, 2:40] <- sapply(Mutant_subsets.TCGA[, 2:40], as.numeric)
Mutant_subsets.TCGA_melt<- melt(Mutant_subsets.TCGA) 
Mutant_subsets.TCGA_melt$variable <- factor(Mutant_subsets.TCGA_melt$variable, level = unique(rev(Mutant_subsets.TCGA_melt$variable)))


ggplot(Mutant_subsets.TCGA_melt, aes(x= Mutant, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Mutant Status TCGA") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.chrmCNV.perMutation_TCGA.pdf
# 8x8



#### TCGA   Mutation Co-Occurrence ######

# For each mutation get Mutant and non-Mutant data
#   get chromosome gain vs neutral/loss data
#   get chromosome loss vs neutral/gain data
# Do fisher exact test per chromosome arm on mutant vs no mutant
# Put it into a dataset

MutationList<- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)
chroms <- expand.grid(c("p", "q"), c(seq(1, 22, 1), "X", "Y")) %>%
  apply(1, function(row) paste0(row[[2]], row[[1]]))

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA" )

TCGA.MutualExclusivity.PerMutant<- data.frame(GeneMut= as.character(), 
                                             Chrm_arm = as.character(), 
                                             Dataset = as.character(),
                                             
                                             NoGain.NoMut = numeric(), 
                                             Gain.Mut	= numeric(), 
                                             Mut.NoGain = numeric(), 
                                             Gain.NoMut = numeric(), 
                                             GainvsNeutralLoss_P = numeric(), 
                                             GainvsNeutralLoss_OddsRatio = numeric(),
                                             
                                             NoLoss.NoMut = numeric(), 
                                             Loss.Mut	= numeric(), 
                                             Mut.NoLoss = numeric(), 
                                             Loss.NoMut = numeric(), 
                                             LossvsNeutralGain_P = numeric(), 
                                             LossvsNeutralGain_OddsRatio = numeric() )   

for (Mutant in 1:length(MutationList)){  #Per mutation 
  Mut_Tumors<- subset(TCGA_Mutation, Hugo_Symbol == MutationList[Mutant] & 
                        !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
  NoMut_Tumors<- subset(TCGA_Aneuploidy, ! Sample %in% Mut_Tumors)$Sample
  
  
  
  for (i in 14:52){ # Per chromosome arm ***
    NoGain.NoMutx <- length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & !TCGA_Aneuploidy[i] == 1)$Sample)
    Gain.NoMutx <- length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & TCGA_Aneuploidy[i] == 1 )$Sample)
    Gain.Mutx	<- length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & TCGA_Aneuploidy[i] == 1 )$Sample)
    NoGain.Mutx <- length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & !TCGA_Aneuploidy[i] == 1 )$Sample)
    GainvsNeutralLoss_test <- fisher.test(data.frame( NoMut = c(NoGain.NoMutx, Gain.NoMutx), Mutation = c(NoGain.Mutx, Gain.Mutx) ))
    
    NoLoss.NoMutx = length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & !TCGA_Aneuploidy[i] == -1)$Sample)
    Loss.NoMutx	= length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & TCGA_Aneuploidy[i] == -1)$Sample)
    NoLoss.Mutx = length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & !TCGA_Aneuploidy[i] == -1)$Sample)
    Loss.Mutx = length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & TCGA_Aneuploidy[i] == -1)$Sample)
    LossvsNeutralGain_test <- fisher.test(data.frame( NoMut = c(NoLoss.NoMutx, Loss.NoMutx), Mutation = c(NoLoss.Mutx, Loss.Mutx)))
    
    TCGA.MutualExclusivity.PerMutant<- rbind(TCGA.MutualExclusivity.PerMutant, 
                                            data.frame(GeneMut= MutationList[Mutant],
                                                       Chrm_arm = colnames(TCGA_Aneuploidy)[i],
                                                       Dataset = "TCGA-mutations",
                                                       
                                                       NoGain.NoMut = NoGain.NoMutx,
                                                       Gain.NoMut = Gain.NoMutx, 
                                                       NoGain.Mut = NoGain.Mutx,  
                                                       Gain.Mut	= Gain.Mutx, 
                                                       GainvsNeutralLoss_P = GainvsNeutralLoss_test$p.value, 
                                                       GainvsNeutralLoss_OddsRatio = GainvsNeutralLoss_test$estimate,
                                                       
                                                       NoLoss.NoMut = NoLoss.NoMutx, 
                                                       Loss.NoMut = Loss.NoMutx, 
                                                       NoLoss.Mut = NoLoss.Mutx, 
                                                       Loss.Mut	= Loss.Mutx,
                                                       LossvsNeutralGain_P = LossvsNeutralGain_test$p.value, 
                                                       LossvsNeutralGain_OddsRatio = LossvsNeutralGain_test$estimate ) )
    
  }
}


head(TCGA.MutualExclusivity.PerMutant)
TCGA.MutualExclusivity.PerMutant$log2OddsRatio_Gain<- log2(TCGA.MutualExclusivity.PerMutant$GainvsNeutralLoss_OddsRatio)
TCGA.MutualExclusivity.PerMutant$log2OddsRatio_Loss<- log2(TCGA.MutualExclusivity.PerMutant$LossvsNeutralGain_OddsRatio)
TCGA.MutualExclusivity.PerMutant$Chrm_arm<- sub('.', '', TCGA.MutualExclusivity.PerMutant$Chrm_arm) # turn arm label from "x1q" into "1q"
TCGA.MutualExclusivity.PerMutant$Chrm_arm<- factor(TCGA.MutualExclusivity.PerMutant$Chrm_arm, 
                                                   levels = c("22q","21q","20q", "20p", "19q", "19p", "18q", "18p", "17q", "17p", "16q", "16p", 
                                                              "15q", "14q", "13q","12q", "12p", "11q","11p",  "10q", "10p","9q",  "9p", "8q","8p",
                                                              "7q", "7p", "6q","6p","5q",   "5p", "4q", "4p","3q", "3p", "2q", "2p", "1q","1p") )



ggplot(TCGA.MutualExclusivity.PerMutant, aes(x=GeneMut, y=Chrm_arm, fill = log2OddsRatio_Gain))+
  geom_tile()+
  xlab("Chromosome arm")+
  ylab("Gene Mutation") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,  limits=c(-5, 5),
                       name="Co-occurance\nArm Gain\nTCGA") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TCGA.CoOccurance.PerMutant_Gain_lim5.pdf
# 10x10


ggplot(TCGA.MutualExclusivity.PerMutant, aes(x=GeneMut, y=Chrm_arm, fill = log2OddsRatio_Loss))+
  geom_tile()+
  xlab("Chromosome arm")+
  ylab("Gene Mutation") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Loss\nTCGA") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TCGA.CoOccurance.PerMutant_Loss_lim5.pdf
# 10x10


TCGA.MutualExclusivity.PerMutant$Gene_chrm<-paste(TCGA.MutualExclusivity.PerMutant$GeneMut, TCGA.MutualExclusivity.PerMutant$Chrm_arm)
# volcano plot significance vs difference: 



## Plot ratio and p-value
# Loss: 
ggplot(TCGA.MutualExclusivity.PerMutant, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(Gene_chrm)), 
                             as.character(Gene_chrm),'')),hjust=0,vjust=0) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Mut_Loss.pdf
# 5x5

# Gain: 
ggplot(TCGA.MutualExclusivity.PerMutant, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>1 & GainvsNeutralLoss_P< (0.05/length(Gene_chrm)), 
                             as.character(Gene_chrm),'')),hjust=0,vjust=0) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Mut_Gain.pdf
# 5x5

#  write.csv(TCGA.MutualExclusivity.PerMutant, "TCGA.MutualExclusivity.PerMutant.csv")


# seperate TP53 from others: 
#TP53 Only 
TCGA.MutualExclusivity.TP53<- subset(TCGA.MutualExclusivity.PerMutant, GeneMut == "TP53")


## Plot ratio and p-value
# Loss: 
ggplot(TCGA.MutualExclusivity.TP53, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Mut_Loss_TP53.pdf
# 5x5


# Gain: 
ggplot(TCGA.MutualExclusivity.TP53, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>1 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Mut_Gain_TP53.pdf
# 5x5



# No TP53: 
TCGA.MutualExclusivity.PerMutant_NoTP53<- subset(TCGA.MutualExclusivity.PerMutant, GeneMut != "TP53")

## Plot ratio and p-value
# Loss: 
ggplot(TCGA.MutualExclusivity.PerMutant_NoTP53, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Mut_Loss_NoTP53.pdf
# 5x5


# Gain: 
ggplot(TCGA.MutualExclusivity.PerMutant_NoTP53, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>0.5 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Mut_Gain_NoTP53.pdf
# 5x5



# Oncogene and TSG with chromosome loci
TCG.Onco.Loci<- c("TP53 17p", "PIK3CA 3q", "LRP1B 2q", "KRAS 12p", "APC 5q", "FAT4 4q", "KMT2D 12q", "KMT2C 7q", "BRAF 7q", "ARID1A 1p", 
                  "FAT1 4q", "PTEN 10q", "ATM 11q", "ZFHX3 16q", "CREBBP 16p", "GRIN2A 16p", "NF1 17q", "PDE4DIP 1q", "PTPRT 20q", "TRRAP 7q", 
                  "ERBB4 2q", "KMT2A 11q", "RB1 13q", "BRCA2 13q", "UBR5 8q", "NOTCH1 9q", "MTOR 1p", "MED12 Xq", "CTNNB1 3p", "EGFR 7p")
TSG.Onco.TCGA.oddsratio<- subset(TCGA.MutualExclusivity.PerMutant, Gene_chrm %in% TCG.Onco.Loci)
TSG.Onco.TCGA.oddsratio

## Plot ratio and p-value
# Gain: 
ggplot(TSG.Onco.TCGA.oddsratio, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse( GainvsNeutralLoss_P< 0.05, 
                              as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.TCGA.odssRatioPvalue_Mut_Gain_MutationChrm.pdf
# 5x5


# Loss: 
ggplot(TSG.Onco.TCGA.oddsratio, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(LossvsNeutralGain_P< 0.05, 
                             as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.TCGA.odssRatioPvalue_Mut_Loss_MutationChrm.pdf
# 5x5


ggplot(TSG.Onco.TCGA.oddsratio, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(LossvsNeutralGain_P< 0.05, 
                             as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_y_continuous(limits= c(0, 80))+
  theme_classic()
# plot.TCGA.odssRatioPvalue_Mut_Loss_MutationChrm_YLim80.pdf
# 5x5




#### TCGA   Mutation Co-Occurrence: plot with passenger/not a passenger labels #####

## Manually went through Cancer co-occrence and labeled which samples were pan-cancer arm trends, which were significant (P< 0.0005 and OddsRatio >2.25)
# of samples that were significant and not pan-cancer arm trends, I labeled samples as "Passengers" or "Not a Passenger" manually. 
# Using Split&whole chromosome aneuploidy data (see below)

TCGA.OddsRatio_Mutation.Passanger.Gain<- read_xlsx("TCGA.CoOccurence.PerMutant_Passenger.xlsx", sheet="Gain")

# Gain: 
ggplot(TCGA.OddsRatio_Mutation.Passanger.Gain, aes(y= -log2(GainvsNeutralLoss_P), 
                                          x=log2(as.numeric(GainvsNeutralLoss_OddsRatio)), 
                                          color = `SplitvWholedata: IsPassenger?`))+
  geom_point()+
  geom_text(aes(label=ifelse(`SplitvWholedata: IsPassenger?` %in%  c("Not a Passenger"), 
                             as.character(`Mutant_ChrmArm`),'')),hjust=1,vjust= -0.5) + 
  scale_color_manual(values=c("Purple", "Black", "Grey60", "Red4", "grey60"))+
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.TCGA.oddsRatioPvalue_Mutant_Gain_PassengerLabels.pdf
# 5x5


TCGA.OddsRatio_Mutation.Passanger.Loss<- read_xlsx("TCGA.CoOccurence.PerMutant_Passenger.xlsx", sheet="Loss")

# Loss: 
ggplot(TCGA.OddsRatio_Mutation.Passanger.Loss, aes(y= -log2(LossvsNeutralGain_P), 
                                          x=log2(as.numeric(LossvsNeutralGain_OddsRatio)), 
                                          color = `SplitvWholedata: IsPassenger?`))+
  geom_point()+
  geom_text(aes(label=ifelse(`SplitvWholedata: IsPassenger?` %in%  c("Not a Passenger"), 
                             as.character(Mutant_ChrmArm),'')),hjust=1,vjust= -0.5) + 
  scale_color_manual(values=c("Purple", "Black", "Grey60", "Red4", "Black"))+
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.TCGA.oddsRatioPvalue_Mutant_Loss_PassengerLabels.pdf
# 5x5


#  write.csv(TCGA.MutualExclusivity.PerCancerType, "TCGA.CoOccurence.PerCancerType.csv")


#### TCGA   APC, Colorectal and Ts13   overlap? #####

TCGA_APCMut_Ts13<- subset(TCGA_Aneuploidy, 
        Sample %in% subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_APCWT_Ts13<- subset(TCGA_Aneuploidy, 
       ! Sample %in% subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)


TCGA_APCWT_CRC_Ts13 <- subset(TCGA_APCWT_Ts13, Sample %in% 
                                subset(TCGA_Sample,  CANCER_TYPE == "Colorectal Cancer")$SAMPLE_ID)
TCGA_APCWT_NotCRC_Ts13 <- subset(TCGA_APCWT_Ts13, Sample %in% 
                                   subset(TCGA_Sample,  ! CANCER_TYPE == "Colorectal Cancer")$SAMPLE_ID)
TCGA_APCMut_CRC_Ts13 <- subset(TCGA_APCMut_Ts13, Sample %in% 
                                 subset(TCGA_Sample,   CANCER_TYPE == "Colorectal Cancer")$SAMPLE_ID)
TCGA_APCMut_NotCRC_Ts13 <- subset(TCGA_APCMut_Ts13, Sample %in% 
                                    subset(TCGA_Sample,  ! CANCER_TYPE == "Colorectal Cancer")$SAMPLE_ID)


#              Number of cells with:   Loss/neutral 13       Gain 13          Ts13%
table(TCGA_APCMut_CRC_Ts13$X13q)     #         134                225          62.7%
table(TCGA_APCMut_NotCRC_Ts13$X13q)  #         299                37           11.0%
table(TCGA_APCWT_CRC_Ts13$X13q)      #         97                 91           48.4%
table(TCGA_APCWT_NotCRC_Ts13$X13q)   #         7429               506          6.38%

#              Number of cells with:   Loss/neutral 20q       Gain 20q          Ts20q%
table(TCGA_APCMut_CRC_Ts13$X20q)     #         75                 304            80.2%
table(TCGA_APCMut_NotCRC_Ts13$X20q)  #         260                99             27.6%
table(TCGA_APCWT_CRC_Ts13$X20q)      #         80                 120            60.0%
table(TCGA_APCWT_NotCRC_Ts13$X20q)   #         6349               2342           26.9%




#### MSK    other mutation aneuploidy patterns ####
genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)
head(MSK_Mutation)
#MSK_Aneuploidy
GeneList <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)



Mutant_subsets.MSK<-  c("TP53", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                              subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  )
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("APC", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                  subset(MSK_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("BRAF", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "BRAF" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("PTEN", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "PTEN" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("KRAS", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "KRAS" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("PIK3CA", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                     subset(MSK_Mutation, Hugo_Symbol == "PIK3CA" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("EGFR", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "EGFR" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("RB1", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                  subset(MSK_Mutation, Hugo_Symbol == "RB1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("BRCA2", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "BRCA2" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("ATM", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                  subset(MSK_Mutation, Hugo_Symbol == "ATM" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("KMT2D", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "KMT2D" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("NF1", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                  subset(MSK_Mutation, Hugo_Symbol == "NF1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("CTNNB1", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                     subset(MSK_Mutation, Hugo_Symbol == "CTNNB1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("TRRAP", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "TRRAP" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))

Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("LRP1B", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "LRP1B" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("FAT4", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "FAT4" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("KMT2C", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "KMT2C" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("ARID1A", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                     subset(MSK_Mutation, Hugo_Symbol == "ARID1A" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("FAT1", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "FAT1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("ZFHX3", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "ZFHX3" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("CREBBP", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                     subset(MSK_Mutation, Hugo_Symbol == "CREBBP" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("GRIN2A", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                     subset(MSK_Mutation, Hugo_Symbol == "GRIN2A" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("PDE4DIP", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                      subset(MSK_Mutation, Hugo_Symbol == "PDE4DIP" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("PTPRT", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "PTPRT" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("ERBB4", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "ERBB4" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("KMT2A", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "KMT2A" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("UBR5", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "UBR5" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("NOTCH1", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                     subset(MSK_Mutation, Hugo_Symbol == "NOTCH1" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("MTOR", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                   subset(MSK_Mutation, Hugo_Symbol == "MTOR" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))
Mutant_subsets.MSK<- rbind(Mutant_subsets.MSK, c("MED12", colMeans(subset(MSK_Aneuploidy, SAMPLE_ID %in% 
                                                                    subset(MSK_Mutation, Hugo_Symbol == "MED12" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)[,3:41], na.rm=TRUE)  ))



Mutant_subsets.MSK<- as.data.frame(Mutant_subsets.MSK)
colnames(Mutant_subsets.MSK)<- c("Mutant", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                  "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                  "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mutant_subsets.MSK[, 2:40] <- sapply(Mutant_subsets.MSK[, 2:40], as.character)
Mutant_subsets.MSK[, 2:40] <- sapply(Mutant_subsets.MSK[, 2:40], as.numeric)
Mutant_subsets.MSK_melt<- melt(Mutant_subsets.MSK) 
Mutant_subsets.MSK_melt$variable <- factor(Mutant_subsets.MSK_melt$variable, level = unique(rev(Mutant_subsets.MSK_melt$variable)))

ggplot(Mutant_subsets.MSK_melt, aes(x= Mutant, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Mutant Status MSK") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1,1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.chrmCNV.perMutation_MSK.pdf
# 8x8




#### MSK    Mutation Co-Occurence ######

# For each mutation get Mutant and non-Mutant data
#   get chromosome gain vs neutral/loss data
#   get chromosome loss vs neutral/gain data
# Do fisher exact test per chromosome arm on mutant vs no mutant
# Put it into a dataset

MutationList<- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)

chroms <- expand.grid(c("p", "q"), c(seq(1, 22, 1), "X", "Y")) %>%
  apply(1, function(row) paste0(row[[2]], row[[1]]))

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA" )

MSK.MutualExclusivity.PerMutant<- data.frame(GeneMut= as.character(), 
                                             Chrm_arm = as.character(), 
                                             Dataset = as.character(),
                                             
                                             NoGain.NoMut = numeric(), 
                                             Gain.Mut	= numeric(), 
                                             Mut.NoGain = numeric(), 
                                             Gain.NoMut = numeric(), 
                                             GainvsNeutralLoss_P = numeric(), 
                                             GainvsNeutralLoss_OddsRatio = numeric(),
                                             
                                             NoLoss.NoMut = numeric(), 
                                             Loss.Mut	= numeric(), 
                                             Mut.NoLoss = numeric(), 
                                             Loss.NoMut = numeric(), 
                                             LossvsNeutralGain_P = numeric(), 
                                             LossvsNeutralGain_OddsRatio = numeric() )   

for (Mutant in 1:length(MutationList)){  #Per mutation 
  Mut_Tumors<- subset(MSK_Mutation, Hugo_Symbol == MutationList[Mutant] & 
                           !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
  NoMut_Tumors<- subset(MSK_Aneuploidy, ! SAMPLE_ID %in% Mut_Tumors)$SAMPLE_ID
  
  
  
  for (i in 3:41){ # Per chromosome arm
  NoGain.NoMutx <- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & !MSK_Aneuploidy[i] == 1)$SAMPLE_ID)
  Gain.NoMutx <- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & MSK_Aneuploidy[i] == 1 )$SAMPLE_ID)
  Gain.Mutx	<- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & MSK_Aneuploidy[i] == 1 )$SAMPLE_ID)
  NoGain.Mutx <- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & !MSK_Aneuploidy[i] == 1 )$SAMPLE_ID)
  GainvsNeutralLoss_test <- fisher.test(data.frame( NoMut = c(NoGain.NoMutx, Gain.NoMutx), Mutation = c(NoGain.Mutx, Gain.Mutx) ))
  
  NoLoss.NoMutx = length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & !MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
  Loss.NoMutx	= length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
  NoLoss.Mutx = length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & !MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
  Loss.Mutx = length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
  LossvsNeutralGain_test <- fisher.test(data.frame( NoMut = c(NoLoss.NoMutx, Loss.NoMutx), Mutation = c(NoLoss.Mutx, Loss.Mutx)))
  
  MSK.MutualExclusivity.PerMutant<- rbind(MSK.MutualExclusivity.PerMutant, 
                                          data.frame(GeneMut= MutationList[Mutant],
                                                     Chrm_arm = colnames(MSK_Aneuploidy)[i],
                                                     Dataset = "msk_met_2021",
                                                     
                                                     NoGain.NoMut = NoGain.NoMutx,
                                                     Gain.NoMut = Gain.NoMutx, 
                                                     NoGain.Mut = NoGain.Mutx,  
                                                     Gain.Mut	= Gain.Mutx, 
                                                     GainvsNeutralLoss_P = GainvsNeutralLoss_test$p.value, 
                                                     GainvsNeutralLoss_OddsRatio = GainvsNeutralLoss_test$estimate,
                                                     
                                                     NoLoss.NoMut = NoLoss.NoMutx, 
                                                     Loss.NoMut = Loss.NoMutx, 
                                                     NoLoss.Mut = NoLoss.Mutx, 
                                                     Loss.Mut	= Loss.Mutx,
                                                     LossvsNeutralGain_P = LossvsNeutralGain_test$p.value, 
                                                     LossvsNeutralGain_OddsRatio = LossvsNeutralGain_test$estimate ) )
  
  }
}


head(MSK.MutualExclusivity.PerMutant)
MSK.MutualExclusivity.PerMutant$log2OddsRatio_Gain<- log2(MSK.MutualExclusivity.PerMutant$GainvsNeutralLoss_OddsRatio)
MSK.MutualExclusivity.PerMutant$log2OddsRatio_Loss<- log2(MSK.MutualExclusivity.PerMutant$LossvsNeutralGain_OddsRatio)
MSK.MutualExclusivity.PerMutant$Chrm_arm<- sub('.', '', MSK.MutualExclusivity.PerMutant$Chrm_arm) # turn arm label from "x1q" into "1q"
MSK.MutualExclusivity.PerMutant$Chrm_arm<- factor(MSK.MutualExclusivity.PerMutant$Chrm_arm, 
                                                  levels = c("22q","21q","20q", "20p", "19q", "19p", "18q", "18p", "17q", "17p", "16q", "16p", 
                                                             "15q", "14q", "13q","12q", "12p", "11q","11p",  "10q", "10p","9q",  "9p", "8q","8p",
                                                             "7q", "7p", "6q","6p","5q",   "5p", "4q", "4p","3q", "3p", "2q", "2p", "1q","1p") )



ggplot(MSK.MutualExclusivity.PerMutant, aes(x=GeneMut, y=Chrm_arm, fill = log2OddsRatio_Gain))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Gene Mutation") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Gain") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CoOccurance.PerMutant_Gain_lim5.pdf
# 10x10


ggplot(MSK.MutualExclusivity.PerMutant, aes(x=GeneMut, y=Chrm_arm, fill = log2OddsRatio_Loss))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Gene Mutation") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CoOccurance.PerMutant_Loss_lim5.pdf



# Volcano plot significance vs difference: 
MSK.MutualExclusivity.PerMutant$Gene_chrm<-paste(MSK.MutualExclusivity.PerMutant$GeneMut, MSK.MutualExclusivity.PerMutant$Chrm_arm)

## Plot ratio and p-value
# Loss: 
ggplot(MSK.MutualExclusivity.PerMutant, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(GeneMut)), 
                             as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Mut_Loss.pdf
# 5x5

# Gain: 
ggplot(MSK.MutualExclusivity.PerMutant, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>1 & GainvsNeutralLoss_P< (0.05/length(GeneMut)), 
                             as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Mut_Gain.pdf
# 5x5



# seperate TP53 from others: 
#TP53 Only 
MSK.MutualExclusivity.TP53<- subset(MSK.MutualExclusivity.PerMutant, GeneMut == "TP53")


## Plot ratio and p-value
# Loss: 
ggplot(MSK.MutualExclusivity.TP53, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Mut_Loss_TP53.pdf
# 5x5


# Gain: 
ggplot(MSK.MutualExclusivity.TP53, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>1 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Mut_Gain_TP53.pdf
# 5x5




# No TP53: 
MSK.MutualExclusivity.PerMutant_NoTP53<- subset(MSK.MutualExclusivity.PerMutant, GeneMut != "TP53")

## Plot ratio and p-value
# Loss: 
ggplot(MSK.MutualExclusivity.PerMutant_NoTP53, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1 & LossvsNeutralGain_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')), hjust=1, vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Mut_Loss_NoTP53.pdf
# 5x5


# Gain: 
ggplot(MSK.MutualExclusivity.PerMutant_NoTP53, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>0.5 & GainvsNeutralLoss_P< (0.05/length(LossvsNeutralGain_P)), 
                             as.character(Gene_chrm),'')),hjust=1, vjust= 0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  scale_x_continuous(limits= c(-3.25, 3))+
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Mut_Gain_NoTP53.pdf
# 5x5

# write.csv(MSK.MutualExclusivity.PerMutant, "MSK.MutualExclusivity.PerMutant.csv")


## Plot ratio and p-value for mutation specific chromosomes: 
# Oncogene and TSG with chromosome loci

TSG.Onco.Loci<- c(  "TP53 17p", "PIK3CA 3q", "LRP1B 2q", "KRAS 12p", "APC 5q", "FAT4 4q", "KMT2D 12q", "KMT2C 7q", "BRAF 7q", "ARID1A 1p", 
                    "FAT1 4q", "PTEN 10q", "ATM 11q", "ZFHX3 16q", "CREBBP 16p", "GRIN2A 16p", "NF1 17q", "PDE4DIP 1q", "PTPRT 20q", "TRRAP 7q", 
                    "ERBB4 2q", "KMT2A 11q", "RB1 13q", "BRCA2 13q", "UBR5 8q", "NOTCH1 9q", "MTOR 1p", "MED12 Xq", "CTNNB1 3p", "EGFR 7p")
TSG.Onco.MSK.oddsratio<- subset(MSK.MutualExclusivity.PerMutant, Gene_chrm %in% TSG.Onco.Loci)


## Plot ratio and p-value
# Gain: 
ggplot(TSG.Onco.MSK.oddsratio, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse( GainvsNeutralLoss_P< 0.0025, 
                              as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.MSK.odssRatioPvalue_Mut_Gain_mutationChrm.pdf
# 5x5
# EGFR 7p*!, PTEN 10q gain, KRAS 12p gain, ERBB2 17q gain, APC mutations 5q loss. 



# Loss: 
ggplot(TSG.Onco.MSK.oddsratio, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(LossvsNeutralGain_P< 0.0025, 
                             as.character(Gene_chrm),'')),hjust=1,vjust=-0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.MSK.odssRatioPvalue_Mut_Loss_mutationChrm.pdf
# 5x5

# TP53 17q loss and CDKN2A and 9p loss most Significant




#### MSK   APC, Colorectal and Ts13   overlap? #####

MSK_APCMut_Ts13<- subset(MSK_Aneuploidy, 
                         SAMPLE_ID %in% subset(MSK_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
MSK_APCWT_Ts13<- subset(MSK_Aneuploidy, 
                         ! SAMPLE_ID %in% subset(MSK_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)


MSK_APCWT_CRC_Ts13 <- subset(MSK_APCWT_Ts13, SAMPLE_ID %in% 
                                subset(MSK_Info,  `Cancer Type` == "Colorectal Cancer")$`Sample ID`)
MSK_APCWT_NotCRC_Ts13 <- subset(MSK_APCWT_Ts13, SAMPLE_ID %in% 
                                   subset(MSK_Info,  ! `Cancer Type` == "Colorectal Cancer")$`Sample ID`)
MSK_APCMut_CRC_Ts13 <- subset(MSK_APCMut_Ts13, SAMPLE_ID %in% 
                                 subset(MSK_Info,   `Cancer Type` == "Colorectal Cancer")$`Sample ID`)
MSK_APCMut_NotCRC_Ts13 <- subset(MSK_APCMut_Ts13, SAMPLE_ID %in% 
                                    subset(MSK_Info,  ! `Cancer Type` == "Colorectal Cancer")$`Sample ID`)


MSK_APCMut_Met_Ts13 <- subset(MSK_APCMut_Ts13, SAMPLE_ID %in% 
                                subset(MSK_Info,  `Sample Type` == "Metastasis")$`Sample ID`)
MSK_APCMut_Primary_Ts13 <- subset(MSK_APCMut_Ts13, SAMPLE_ID %in% 
                                   subset(MSK_Info,  `Sample Type`  == "Primary")$`Sample ID`)
MSK_APCWT_Met_Ts13 <- subset(MSK_APCWT_Ts13, SAMPLE_ID %in% 
                               subset(MSK_Info,  `Sample Type` == "Metastasis")$`Sample ID`)
MSK_APCWT_Primary_Ts13 <- subset(MSK_APCWT_Ts13, SAMPLE_ID %in% 
                                  subset(MSK_Info,  `Sample Type` == "Primary")$`Sample ID`)


#              Number of cells with:     Loss/neutral 13       Gain 13          Ts13%
table(MSK_APCMut_CRC_Ts13$X13q)     #         1518              1166            43.44%
table(MSK_APCMut_NotCRC_Ts13$X13q)  #         902               57              5.9%
table(MSK_APCWT_CRC_Ts13$X13q)      #         616               248             28.7%
table(MSK_APCWT_NotCRC_Ts13$X13q)   #         20174             1094            5.4%
# In non-colorectal cancers, very little difference in 13 gain +/- APC mutant, 
# but in colorectal cancer, APC mutant increases occurrence of Ts13 1.5 fold


#              Number of cells with:     Loss/neutral 13       Gain 13          Ts13%
table(MSK_APCMut_Met_Ts13$X13q)     #         69+816              447           33.6%
table(MSK_APCMut_Primary_Ts13$X13q)  #        1461+74             776           33.6%
table(MSK_APCWT_Met_Ts13$X13q)      #         1320+6907           584           6.6%
table(MSK_APCWT_Primary_Ts13$X13q)   #        1690+10873          758           5.7%
# While APC Mutant has big effect on Ts13 gain, Metastatic vs Primary distribution has little effect on % Ts13. 



#              Number of cells with:   Loss/neutral 20q       Gain 20q          Ts20q%
table(MSK_APCMut_CRC_Ts13$X20q)     #       1373                1311            48.8%
table(MSK_APCMut_NotCRC_Ts13$X20q)  #       825                 134             14.0%
table(MSK_APCWT_CRC_Ts13$X20q)      #       624                 240             27.8%
table(MSK_APCWT_NotCRC_Ts13$X20q)   #       18679               2589            12.2%



Percent.Ts13.APC.CRC<- data.frame(dataset=c("DepMap", "DepMap", "DepMap", "DepMap", 
                                            "MSK", "MSK", "MSK", "MSK", 
                                            "TCGA","TCGA","TCGA","TCGA"), 
                                  Condition = c("APCWT.notCRC", "APCWT.CRC", "APCMut.notCRC", "APCMut.CRC", 
                                                "APCWT.notCRC", "APCWT.CRC", "APCMut.notCRC", "APCMut.CRC",  
                                                "APCWT.notCRC", "APCWT.CRC", "APCMut.notCRC", "APCMut.CRC"), 
                                  PercentTs13 = c(8.8,55.6,2.8,34.0,  5.4,28.7,5.9,43.4,   6.38,48.4,11.0,62.7))
Percent.Ts13.APC.CRC2<-melt(Percent.Ts13.APC.CRC)
Percent.Ts13.APC.CRC2$Condition<- factor(Percent.Ts13.APC.CRC2$Condition, 
                                            levels = c("APCWT.notCRC", "APCMut.notCRC", "APCWT.CRC", "APCMut.CRC"))

ggplot(Percent.Ts13.APC.CRC2, aes(x=dataset, y=value, fill= Condition))+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("grey20", "grey40", "grey60",  "grey80"))+
  xlab("Dataset")+
  ylab("Percent with gain Chromosome 13")+
  theme_classic()
# Plot.Ts13.CRC.APC_freq.pdf 
# 4x5


##### Chromosome gain/loss by cancer type #####

#### DepMap ####

head(Cell_Info)

Arm_Call_Scores2<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,14,15,16,17,18)], by.x="X", by.y="ModelID")
table(subset(Arm_Call_Scores2, OncotreeLineage== "Lymphoid")$OncotreePrimaryDisease)
table(subset(Arm_Call_Scores2, OncotreeLineage== "Lung")$OncotreePrimaryDisease)

Arm_Call_Scores3<- subset(Arm_Call_Scores2, OncotreePrimaryDisease != "Non-Cancerous") #remove non-cancer samples

## I only look at cancer cell type cancer types with at least 5 samples with aneuploid data: 
Lineage<- rownames(table(Arm_Call_Scores3$OncotreeLineage))

Mean_Type<- data.frame()

for (i in 2:length(Lineage)){ # I do not look at ampila of Vater because only 1 sample
  Mean_Type<- rbind(Mean_Type, c(Lineage[i], colMeans(subset(Arm_Call_Scores3, OncotreeLineage== Lineage[i])[,2:40]) ))
}

Mean_Type<- rbind(Mean_Type, c("xNon-Cancerous", colMeans(subset(Arm_Call_Scores2, OncotreePrimaryDisease == "Non-Cancerous")[,2:40])  ))



Mean_Type<- as.data.frame(Mean_Type)
colnames(Mean_Type)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_Type[, 2:40] <- sapply(Mean_Type[, 2:40], as.character)
Mean_Type[, 2:40] <- sapply(Mean_Type[, 2:40], as.numeric)
# Mean_Type$Type<- factor(Mean_Type$Type, levels = Mean_Type$Type  )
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

#write.csv( table(Arm_Call_Scores2$OncotreeLineage), "DepMap.Num.PrimaryDisease.csv")



# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(Mean_Type)<- Mean_Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(Mean_Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_DepMap.pdf
# 10x10

# chrm 6 arm separation highest in breast, liver, Lymphoma and myeloma


### Specifically look up kidney subtypes: 
Arm_Call_Scores3<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,8,14,15,16,17,18)], by.x="X", by.y="ModelID")
subset(Cell_Info, OncotreeLineage== "Kidney")
table(subset(Arm_Call_Scores3, OncotreeLineage== "Kidney")$OncotreeSubtype)

## I only look at cancer cell type cancer types with at least 10 samples with aneuploid data: 
Mean_Type2<- c("Renal Carcinoma, clear cell", colMeans(subset(Arm_Call_Scores3, OncotreeSubtype== "Renal Clear Cell Carcinoma")[,2:40])  )
#Mean_Type2<- rbind(Mean_Type2, c("Renal Carcinoma, transitional cell", colMeans(subset(Arm_Call_Scores3, OncotreeSubtype== "Renal Carcinoma, transitional cell")[,2:40])  ))
Mean_Type2<- rbind(Mean_Type2, c("Renal Cell Carcinoma", colMeans(subset(Arm_Call_Scores3, OncotreeSubtype== "Renal Cell Carcinoma")[,2:40])  ))


Mean_Type2<- as.data.frame(Mean_Type2)
colnames(Mean_Type2)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                        "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                        "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_Type2[, 2:40] <- sapply(Mean_Type2[, 2:40], as.character)
Mean_Type2[, 2:40] <- sapply(Mean_Type2[, 2:40], as.numeric)
# Mean_Type$Type<- factor(Mean_Type$Type, levels = Mean_Type$Type  )
Mean_Type2_melt<- melt(Mean_Type2) 
Mean_Type2_melt$variable <- factor(Mean_Type2_melt$variable, level = unique(rev(Mean_Type2_melt$variable)))

ggplot(Mean_Type2_melt, aes(x= Type, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_KidneyCancerType_DepMap.pdf
# 6x6



### Specifically look up Brain subtypes: 
Arm_Call_Scores3<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,8,14,15,16,17,18)], by.x="X", by.y="ModelID")
subset(Cell_Info, OncotreeLineage== "CNS/Brain")
table(subset(Arm_Call_Scores3, OncotreeLineage== "CNS/Brain")$OncotreePrimaryDisease)

## I only look at cancer cell type cancer types with at least 10 samples with aneuploid data: 
Mean_Type2<- c("Diffuse Glioma", colMeans(subset(Arm_Call_Scores3, OncotreePrimaryDisease== "Diffuse Glioma")[,2:40])  )
Mean_Type2<- rbind(Mean_Type2, c("Embryonal Brain Tumor", colMeans(subset(Arm_Call_Scores3, OncotreePrimaryDisease== "Embryonal Tumor")[,2:40])  ))


Mean_Type2<- as.data.frame(Mean_Type2)
colnames(Mean_Type2)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                         "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                         "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
Mean_Type2[, 2:40] <- sapply(Mean_Type2[, 2:40], as.character)
Mean_Type2[, 2:40] <- sapply(Mean_Type2[, 2:40], as.numeric)
# Mean_Type$Type<- factor(Mean_Type$Type, levels = Mean_Type$Type  )
Mean_Type2_melt<- melt(Mean_Type2) 
Mean_Type2_melt$variable <- factor(Mean_Type2_melt$variable, level = unique(rev(Mean_Type2_melt$variable)))

ggplot(Mean_Type2_melt, aes(x= Type, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_BrainCancerType_DepMap.pdf
# 6x6

#write.csv( table(Arm_Call_Scores3$Subtype), "DepMap.Num.Subtypes.csv")



#### DepMap Total aneuploidy ####
Arm_Call_Scores2<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,14,15,16,17,18)], by.x="X", by.y="ModelID")

Arm_Call_Scores3<- subset(Arm_Call_Scores2, OncotreePrimaryDisease != "Non-Cancerous") #remove non-cancer samples

## I only look at cancer cell type cancer types with at least 5 samples with aneuploid data: 
Lineage<- rownames(table(Arm_Call_Scores3$OncotreeLineage))

TotalAneu_Type<- data.frame()

for (i in 2:length(Lineage)){ # I do not look at ampila of Vater because only 1 sample
  TotalAneu_Type<- rbind(TotalAneu_Type, c(Lineage[i], colMeans(abs(subset(Arm_Call_Scores3, OncotreeLineage== Lineage[i])[,2:40])) ))
}

TotalAneu_Type<- rbind(TotalAneu_Type, c("xNon-Cancerous", colMeans(abs(subset(Arm_Call_Scores2, OncotreePrimaryDisease == "Non-Cancerous")[,2:40]))  ))
TotalAneu_Type<- as.data.frame(TotalAneu_Type)

TotalAneu_Type[, 2:40] <- sapply(TotalAneu_Type[, 2:40], as.character)
TotalAneu_Type[, 2:40] <- sapply(TotalAneu_Type[, 2:40], as.numeric)
TotalAneu_Type$MeanAneuploid<- rowSums(TotalAneu_Type[, 2:40])
colnames(TotalAneu_Type)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean Aneuploidy")

TotalAneu_Type<- TotalAneu_Type[order(TotalAneu_Type$`Mean Aneuploidy`),]
TotalAneu_Type$Type<- factor(TotalAneu_Type$Type, 
                                             levels = c(TotalAneu_Type$Type))

ggplot(TotalAneu_Type, aes(x= Type, y=`Mean Aneuploidy`))+
  geom_bar(stat="identity")+
  ylab("Aneuploidy")+
  xlab("Type") +
  #scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
  #                     name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TotalAneuploidy_CancerType_DepMap.pdf
# 6x6

#write.csv( TotalAneu_Type, "DepMap.TotalAneuploidy_Type.csv")


#### DepMap cancer Type Co-Occurrence ######

# For each cancer type, get ploidy per cancer type vs not type
#   get chromosome gain vs neutral/loss data
#   get chromosome loss vs neutral/gain data
# Do fisher exact test per chromosome arm on cancer type vs not type
# Put it into a dataset

CancerType<- rownames(table(Arm_Call_Scores3$OncotreeLineage))
CancerType<- c("Biliary Tract"  ,           "Bladder/Urinary Tract"  ,   "Bone"    ,                 
               "Bowel"          ,           "Breast"                 ,   "CNS/Brain"    ,             "Esophagus/Stomach"  ,      
                "Head and Neck"  ,           "Kidney"                ,    "Liver"   ,                 
               "Lung"           ,           "Lymphoid"                ,  "Myeloid"  ,                 "Ovary/Fallopian Tube"  ,   
               "Pancreas"        ,          "Peripheral Nervous System", "Pleura"   ,                 "Prostate"    ,             
                "Skin"         ,             "Soft Tissue"           ,    "Thyroid"  ,                 "Uterus"  )



chroms <- expand.grid(c("p", "q"), c(seq(1, 22, 1), "X", "Y")) %>%
  apply(1, function(row) paste0(row[[2]], row[[1]]))

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA" )

DepMap.MutualExclusivity.PerType<- data.frame(CancerType= as.character(), 
                                                Chrm_arm = as.character(), 
                                                Dataset = as.character(),
                                                
                                                NoGain.NotType = numeric(), 
                                                Gain.Type	= numeric(), 
                                                NoGain.Type = numeric(), 
                                                Gain.NotType = numeric(), 
                                                GainvsNeutralLoss_P = numeric(), 
                                                GainvsNeutralLoss_OddsRatio = numeric(),
                                                
                                                NoLoss.NotType = numeric(), 
                                                Loss.Type	= numeric(), 
                                                NoLoss.Type = numeric(), 
                                                Loss.NotType = numeric(), 
                                                LossvsNeutralGain_P = numeric(), 
                                                LossvsNeutralGain_OddsRatio = numeric() )   

for (Type in CancerType ){  #Per mutation 
  CancerType_Tumors<- subset(Cell_Info, OncotreeLineage == Type)$ModelID
  NotCancerType_Tumors<- subset(Cell_Info, ! OncotreeLineage == Type)$ModelID
  
  
  
  for (i in 2:40){ # Per chromosome arm ***
    NoGain.NotTypex <- length(subset(Arm_Call_Scores, X %in% NotCancerType_Tumors & !Arm_Call_Scores[i] == 1)$X)
    Gain.NotTypex <- length(subset(Arm_Call_Scores, X %in% NotCancerType_Tumors & Arm_Call_Scores[i] == 1 )$X)
    Gain.Typex	<- length(subset(Arm_Call_Scores, X %in% CancerType_Tumors & Arm_Call_Scores[i] == 1 )$X)
    NoGain.Typex <- length(subset(Arm_Call_Scores, X %in% CancerType_Tumors & !Arm_Call_Scores[i] == 1 )$X)
    GainvsNeutralLoss_test <- fisher.test(data.frame( NotType = c(NoGain.NotTypex, Gain.NotTypex), CancerType = c(NoGain.Typex, Gain.Typex) ))
    
    NoLoss.NotTypex = length(subset(Arm_Call_Scores, X %in% NotCancerType_Tumors & !Arm_Call_Scores[i] == -1)$X)
    Loss.NotTypex	= length(subset(Arm_Call_Scores, X %in% NotCancerType_Tumors & Arm_Call_Scores[i] == -1)$X)
    NoLoss.Typex = length(subset(Arm_Call_Scores, X %in% CancerType_Tumors & !Arm_Call_Scores[i] == -1)$X)
    Loss.Typex = length(subset(Arm_Call_Scores, X %in% CancerType_Tumors & Arm_Call_Scores[i] == -1)$X)
    LossvsNeutralGain_test <- fisher.test(data.frame( NotType = c(NoLoss.NotTypex, Loss.NotTypex), CancerType = c(NoLoss.Typex, Loss.Typex)))
    
    DepMap.MutualExclusivity.PerType<- rbind(DepMap.MutualExclusivity.PerType, 
                                               data.frame(CancerType= Type, 
                                                          Chrm_arm = colnames(Arm_Call_Scores)[i],
                                                          Dataset = "DepMap",
                                                          
                                                          NoGain.NotType = NoGain.NotTypex,
                                                          Gain.NotType = Gain.NotTypex, 
                                                          NoGain.Type = NoGain.Typex,  
                                                          Gain.Type	= Gain.Typex, 
                                                          GainvsNeutralLoss_P = GainvsNeutralLoss_test$p.value, 
                                                          GainvsNeutralLoss_OddsRatio = GainvsNeutralLoss_test$estimate,
                                                          
                                                          NoLoss.NotType = NoLoss.NotTypex, 
                                                          Loss.NotType = Loss.NotTypex, 
                                                          NoLoss.Type = NoLoss.Typex, 
                                                          Loss.Type	= Loss.Typex,
                                                          LossvsNeutralGain_P = LossvsNeutralGain_test$p.value, 
                                                          LossvsNeutralGain_OddsRatio = LossvsNeutralGain_test$estimate ) )
    
  }
}


head(DepMap.MutualExclusivity.PerType)
DepMap.MutualExclusivity.PerType$log2OddsRatio_Gain<- log2(DepMap.MutualExclusivity.PerType$GainvsNeutralLoss_OddsRatio)
DepMap.MutualExclusivity.PerType$log2OddsRatio_Loss<- log2(DepMap.MutualExclusivity.PerType$LossvsNeutralGain_OddsRatio)
DepMap.MutualExclusivity.PerType$Chrm_arm<- sub('.', '', DepMap.MutualExclusivity.PerType$Chrm_arm) # turn arm label from "x1q" into "1q"
DepMap.MutualExclusivity.PerType$Chrm_arm<- factor(DepMap.MutualExclusivity.PerType$Chrm_arm, 
                                                  levels = c("22q","21q","20q", "20p", "19q", "19p", "18q", "18p", "17q", "17p", "16q", "16p", 
                                                                       "15q", "14q", "13q","12q", "12p", "11q","11p",  "10q", "10p","9q",  "9p", "8q","8p",
                                                                       "7q", "7p", "6q","6p","5q",   "5p", "4q", "4p","3q", "3p", "2q", "2p", "1q","1p") )



ggplot(DepMap.MutualExclusivity.PerType, aes(x=CancerType, y=Chrm_arm, fill = log2OddsRatio_Gain))+
  geom_tile()+
  xlab("Chromosome arm")+
  ylab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Gain") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CoOccurance.PerCancerType_Gain_lim5.pdf
# 10x10



ggplot(DepMap.MutualExclusivity.PerType, aes(x=CancerType, y=Chrm_arm, fill = log2OddsRatio_Loss))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,  limits=c(-5, 5),
                       name="Co-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CoOccurance.PerCancerType_Loss.pdf
# 10x10



# volcano plot significance vs difference: 
DepMap.MutualExclusivity.PerType$Type_chrm<-paste(DepMap.MutualExclusivity.PerType$CancerType, DepMap.MutualExclusivity.PerType$Chrm_arm)


## Plot ratio and p-value
DepMap.MutualExclusivity.PerType$Type_chrm<-paste(DepMap.MutualExclusivity.PerType$CancerType, DepMap.MutualExclusivity.PerType$Chrm_arm)

# Loss: 
ggplot(DepMap.MutualExclusivity.PerType, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>2 & LossvsNeutralGain_P< 0.001, 
                             as.character(Type_chrm),'')),hjust= 1,vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Type_Loss.pdf
# 5x5

# Gain: 
ggplot(DepMap.MutualExclusivity.PerType, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>2 & GainvsNeutralLoss_P< 0.001, 
                             as.character(Type_chrm),'')),hjust= 1,vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.DepMap.CoOccur.odssRatioPvalue_Type_Gain.pdf
# 5x5


#  write.csv(DepMap.MutualExclusivity.PerType, "DepMap.MutualExclusivity.PerType.csv")



#### Percent Colorectal / APC-mut: Ts13 #####
#### TCGA ####
head(TCGA_Aneuploidy)
unique(TCGA_Sample$CANCER_TYPE)

TCGA_Aneuploidy2<- merge(TCGA_Aneuploidy, TCGA_Sample[,c(2,4)], by.x="Sample", by.y="SAMPLE_ID")

# TCGA_Aneuploid.Type<- c("PanCancer", as.numeric(colMeans(TCGA_Aneuploidy2[,14:52], na.rm=TRUE )) )
TCGA_Aneuploid.Type<- data.frame()
for (i in 1:length(unique(TCGA_Aneuploidy2$CANCER_TYPE) )){
  TCGAType<- unique(TCGA_Aneuploidy2$CANCER_TYPE)[i]
  TCGA_Aneuploid.Type<- rbind(TCGA_Aneuploid.Type, c(as.character(TCGAType), colMeans(subset(TCGA_Aneuploidy2, CANCER_TYPE == TCGAType )[,14:52], na.rm=TRUE ))  )
  
}
TCGA_Aneuploid.Type
TCGA_Aneuploid.Type<- as.data.frame(TCGA_Aneuploid.Type)
colnames(TCGA_Aneuploid.Type)<- c("Type",
                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
TCGA_Aneuploid.Type[, 2:40] <- sapply(TCGA_Aneuploid.Type[, 2:40], as.character)
TCGA_Aneuploid.Type[, 2:40] <- sapply(TCGA_Aneuploid.Type[, 2:40], as.numeric)
#TCGA_Aneuploid.Type$Type<- factor(TCGA_Aneuploid.Type$Type, levels = c("PanCancer",  "PRAD", "THYM", "THCA", "LAML", "LGG", "DLBC", "PCPG", "UVM",
#                                                                       "CHOL", "KIRC", "MESO", 
#                                                                       "UCEC", "PAAD", "STAD", "BLCA", "CESC", "BRCA", "LIHC", "LUAD", 
#                                                                       "SARC", "SKCM", "GBM", "KIRP", "READ", "COAD", 
#                                                                       "ESCA", "HNSC", "LUSC", "OV", "UCS", 
#                                                                       "TGCT", 
#                                                                       "KICH", "ACC") )
                                  
                                  
                                  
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
# plot.ChrmCNV_CancerType2_TCGA.pdf
# 6x8

# write.csv( table(TCGA_Aneuploidy2$CANCER_TYPE), "TCGA.Num.CANCERTYPE.csv")


# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(TCGA_Aneuploid.Type)<- TCGA_Aneuploid.Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(TCGA_Aneuploid.Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_TCGA.pdf
# 10x10


#### TCGA Total aneuploidy ####
head(TCGA_Aneuploidy)
unique(TCGA_Sample$CANCER_TYPE)

TCGA_Aneuploidy2<- merge(TCGA_Aneuploidy, TCGA_Sample[,c(2,4)], by.x="Sample", by.y="SAMPLE_ID")

TCGA_TotalAneuploid.Type<- data.frame()
for (i in 1:length(unique(TCGA_Aneuploidy2$CANCER_TYPE) )){
  TCGAType<- unique(TCGA_Aneuploidy2$CANCER_TYPE)[i]
  TCGA_TotalAneuploid.Type<- rbind(TCGA_TotalAneuploid.Type, 
                                   c(as.character(TCGAType), 
                                     colMeans(abs(subset(TCGA_Aneuploidy2, CANCER_TYPE == TCGAType )[,14:52]), na.rm=TRUE ))  )
  
}
TCGA_TotalAneuploid.Type
TCGA_TotalAneuploid.Type<- as.data.frame(TCGA_TotalAneuploid.Type)

TCGA_TotalAneuploid.Type[, 2:40] <- sapply(TCGA_TotalAneuploid.Type[, 2:40], as.character)
TCGA_TotalAneuploid.Type[, 2:40] <- sapply(TCGA_TotalAneuploid.Type[, 2:40], as.numeric)
TCGA_TotalAneuploid.Type$MeanAneuploid<- rowSums(TCGA_TotalAneuploid.Type[, 2:40])
colnames(TCGA_TotalAneuploid.Type)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean Aneuploidy")

TCGA_TotalAneuploid.Type<- TCGA_TotalAneuploid.Type[order(TCGA_TotalAneuploid.Type$`Mean Aneuploidy`),]
TCGA_TotalAneuploid.Type$Type<- factor(TCGA_TotalAneuploid.Type$Type, 
                             levels = c(TCGA_TotalAneuploid.Type$Type))

ggplot(TCGA_TotalAneuploid.Type, aes(x= Type, y=`Mean Aneuploidy`))+
  geom_bar(stat="identity")+
  ylab("Average aneuploid arms")+
  xlab("Type") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TotalAneuploidy_CancerType_TCGA.pdf
# 5x5

#write.csv( TCGA_TotalAneuploid.Type, "TCGA.totalAneuploidy.Type.csv")



#### TCGA   Cancer Type  Co-Occurrence ######

# For each mutation get Cancer Type and non-Type data
#   get chromosome gain vs neutral/loss data
#   get chromosome loss vs neutral/gain data
# Do fisher exact test per chromosome arm on mutant vs no mutant
# Put it into a dataset

CancerType<- unique(TCGA_Sample$CANCER_TYPE)

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA" )

TCGA.MutualExclusivity.PerCancerType<- data.frame(CancerType= as.character(), 
                                              Chrm_arm = as.character(), 
                                              Dataset = as.character(),
                                              
                                              NoGain.NotType = numeric(), 
                                              Gain.Type	= numeric(), 
                                              NoGain.Type = numeric(), 
                                              Gain.NotType = numeric(), 
                                              GainvsNeutralLoss_P = numeric(), 
                                              GainvsNeutralLoss_OddsRatio = numeric(),
                                              
                                              NoLoss.NotType = numeric(), 
                                              Loss.Type	= numeric(), 
                                              NoLoss.Type = numeric(), 
                                              Loss.NotType = numeric(), 
                                              LossvsNeutralGain_P = numeric(), 
                                              LossvsNeutralGain_OddsRatio = numeric() )   

for (Type in CancerType) {  #Per mutation 
  Mut_Tumors<- subset(TCGA_Sample, CANCER_TYPE == Type)$SAMPLE_ID
  NoMut_Tumors<- subset(TCGA_Sample, ! SAMPLE_ID %in% Mut_Tumors)$SAMPLE_ID
  
  
  
  for (i in 14:52){ # Per chromosome arm ***
    NoGain.NoMutx <- length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & !TCGA_Aneuploidy[i] == 1)$Sample)
    Gain.NoMutx <- length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & TCGA_Aneuploidy[i] == 1 )$Sample)
    Gain.Mutx	<- length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & TCGA_Aneuploidy[i] == 1 )$Sample)
    NoGain.Mutx <- length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & !TCGA_Aneuploidy[i] == 1 )$Sample)
    GainvsNeutralLoss_test <- fisher.test(data.frame( NoMut = c(NoGain.NoMutx, Gain.NoMutx), Mutation = c(NoGain.Mutx, Gain.Mutx) ))
    
    NoLoss.NoMutx = length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & !TCGA_Aneuploidy[i] == -1)$Sample)
    Loss.NoMutx	= length(subset(TCGA_Aneuploidy, Sample %in% NoMut_Tumors & TCGA_Aneuploidy[i] == -1)$Sample)
    NoLoss.Mutx = length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & !TCGA_Aneuploidy[i] == -1)$Sample)
    Loss.Mutx = length(subset(TCGA_Aneuploidy, Sample %in% Mut_Tumors & TCGA_Aneuploidy[i] == -1)$Sample)
    LossvsNeutralGain_test <- fisher.test(data.frame( NoMut = c(NoLoss.NoMutx, Loss.NoMutx), Mutation = c(NoLoss.Mutx, Loss.Mutx)))
    
    TCGA.MutualExclusivity.PerCancerType<- rbind(TCGA.MutualExclusivity.PerCancerType, 
                                             data.frame(CancerType= Type, 
                                                        Chrm_arm = colnames(TCGA_Aneuploidy)[i],
                                                        Dataset = "TCGA-aneuploidy",
                                                        
                                                        NoGain.NotType = NoGain.NoMutx,
                                                        Gain.NotType = Gain.NoMutx, 
                                                        NoGain.Type = NoGain.Mutx,  
                                                        Gain.Type	= Gain.Mutx, 
                                                        GainvsNeutralLoss_P = GainvsNeutralLoss_test$p.value, 
                                                        GainvsNeutralLoss_OddsRatio = GainvsNeutralLoss_test$estimate,
                                                        
                                                        NoLoss.NotType = NoLoss.NoMutx, 
                                                        Loss.NotType = Loss.NoMutx, 
                                                        NoLoss.Type = NoLoss.Mutx, 
                                                        Loss.Type	= Loss.Mutx,
                                                        LossvsNeutralGain_P = LossvsNeutralGain_test$p.value, 
                                                        LossvsNeutralGain_OddsRatio = LossvsNeutralGain_test$estimate ) )
    
  }
}


head(TCGA.MutualExclusivity.PerCancerType)
TCGA.MutualExclusivity.PerCancerType$log2OddsRatio_Gain<- log2(TCGA.MutualExclusivity.PerCancerType$GainvsNeutralLoss_OddsRatio)
TCGA.MutualExclusivity.PerCancerType$log2OddsRatio_Loss<- log2(TCGA.MutualExclusivity.PerCancerType$LossvsNeutralGain_OddsRatio)
TCGA.MutualExclusivity.PerCancerType$Chrm_arm<- sub('.', '', TCGA.MutualExclusivity.PerCancerType$Chrm_arm) # turn arm label from "x1q" into "1q"
TCGA.MutualExclusivity.PerCancerType$Chrm_arm<- factor(TCGA.MutualExclusivity.PerCancerType$Chrm_arm, 
                                                       levels = c("22q","21q","20q", "20p", "19q", "19p", "18q", "18p", "17q", "17p", "16q", "16p", 
                                                                  "15q", "14q", "13q","12q", "12p", "11q","11p",  "10q", "10p","9q",  "9p", "8q","8p",
                                                                  "7q", "7p", "6q","6p","5q",   "5p", "4q", "4p","3q", "3p", "2q", "2p", "1q","1p") )


#ggplot(TCGA.MutualExclusivity.PerCancerType, aes(x=CancerType, y=Chrm_arm, fill = log2OddsRatio_Gain))+
#  geom_tile()+
#  xlab("Chromosome arm")+
#  ylab("Cancer Type") +
#  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
#                       name="Co-occurance\nArm Gain\nTCGA") +
#  scale_x_discrete(guide = guide_axis(angle = 45)) +
#  theme_classic()
# plot.TCGA.CoOccurance.PerCancerType_Gain.pdf
# 10x10


#ggplot(TCGA.MutualExclusivity.PerCancerType, aes(x=CancerType, y=Chrm_arm, fill = log2OddsRatio_Loss))+
#  geom_tile()+
#  ylab("Chromosome arm")+
#  xlab("Gene Mutation") +
#  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
#                       name="Co-occurance\nArm Loss") +
#  scale_x_discrete(guide = guide_axis(angle = 45)) +
#  theme_classic()
# plot.TCGA.CoOccurance.PerCancerType_Loss.pdf
# 10x10


## Plot ratio and p-value
TCGA.MutualExclusivity.PerCancerType$Type_chrm<-paste(TCGA.MutualExclusivity.PerCancerType$CancerType, TCGA.MutualExclusivity.PerCancerType$Chrm_arm)

# Loss: 
ggplot(TCGA.MutualExclusivity.PerCancerType, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>2.5 & LossvsNeutralGain_P< 1E-35, 
                             as.character(Type_chrm),'')),hjust=1,vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Type_Loss_labelleft.pdf
# 5x5


# Gain: 
ggplot(TCGA.MutualExclusivity.PerCancerType, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>2.5 & GainvsNeutralLoss_P< 1E-35, 
                             as.character(Type_chrm),'')),hjust=1,vjust= -0.5) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.TCGA.CoOccur.odssRatioPvalue_Type_Gain_labelleft.pdf
# 5x5

#  write.csv(TCGA.MutualExclusivity.PerCancerType, "TCGA.CoOccurence.PerCancerType.csv")


#### TCGA   Cancer type  Co-Occurrence: plot with passenger/not a passenger labels #####

## Manually went through Cancer co-occrence and labeled which samples were pan-cancer arm trends, which were significant (P< 0.0005 and OddsRatio >2.25)
# of samples that were significant and not pan-cancer arm trends, I labeled samples as "Passengers" or "Not a Passenger" manually. 

TCGA.OddsRatio.Passanger.Gain<- read_xlsx("TCGA.CoOccurence.PerCancerType_IsPassenger.xlsx", sheet="Gain")

# Gain: 
ggplot(TCGA.OddsRatio.Passanger.Gain, aes(y= -log2(GainvsNeutralLoss_P), 
                                          x=log2(as.numeric(GainvsNeutralLoss_OddsRatio)), 
                                          color = `SplitvWholedata: IsPassenger?`))+
  geom_point()+
  geom_text(aes(label=ifelse(`SplitvWholedata: IsPassenger?` %in%  c("Not a Passenger", "Unknown"), 
                             as.character(`Type_ChrmArm`),'')),hjust=1,vjust= -0.5) + 
  scale_color_manual(values=c("Purple", "Black", "Grey60", "Red4", "Purple", "Black"))+
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.TCGA.oddsRatioPvalue_Type_Gain_PassengerLabels.pdf
# 5x6


TCGA.OddsRatio.Passanger.Loss<- read_xlsx("TCGA.CoOccurence.PerCancerType_IsPassenger.xlsx", sheet="Loss")

# Loss: 
ggplot(TCGA.OddsRatio.Passanger.Loss, aes(y= -log2(LossvsNeutralGain_P), 
                                          x=log2(as.numeric(LossvsNeutralGain_OddsRatio)), 
                                          color = `SplitvWholedata: IsPassenger?`))+
  geom_point()+
  geom_text(aes(label=ifelse(`SplitvWholedata: IsPassenger?` %in%  c("Not a Passenger", "Unknown"), 
                             as.character(Type_ChrmArm),'')),hjust=1,vjust= -0.5) + 
  scale_color_manual(values=c("Purple","Black", "Grey60", "Red4", "Purple"))+
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.TCGA.oddsRatioPvalue_Type_Loss_PassengerLabels.pdf
# 5x6


#  write.csv(TCGA.MutualExclusivity.PerCancerType, "TCGA.CoOccurence.PerCancerType.csv")


#### Percent Colorectal / APC-mut: Ts13 #####
#### MSK ####
head(MSK_Aneuploidy)

MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_Info, by.x="SAMPLE_ID", by.y= "Sample ID")

#MSK_Aneuploid.Type<- c("PanCancer", as.numeric(colMeans(MSK_Aneuploid[,3:41], na.rm=TRUE )) )
MSK_Aneuploid.Type<- data.frame()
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
# 7x8

# write.csv( table(MSK_Aneuploid$`Cancer Type`), "MSK.Num.CancerType.csv")


## NOW LOOK MORE DETAILED CANCER TYPES:
MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_Info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_Aneuploid.TypeDetail<- data.frame()
for (i in 1:length(unique(MSK_Aneuploid$`Cancer Type Detailed`) )){
  MetType<- unique(MSK_Aneuploid$`Cancer Type Detailed`)[i]
  MSK_Aneuploid.TypeDetail<- rbind(MSK_Aneuploid.TypeDetail, c(as.character(MetType), 
                                                   colMeans(subset(MSK_Aneuploid, 
                                                                   `Cancer Type Detailed` == MetType )[,3:41], na.rm=TRUE ))  )
  
}
MSK_Aneuploid.TypeDetail
MSK_Aneuploid.TypeDetail<- as.data.frame(MSK_Aneuploid.TypeDetail)
colnames(MSK_Aneuploid.TypeDetail)<- c("Type",
                                 "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                 "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                 "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q")
MSK_Aneuploid.TypeDetail[, 2:40] <- sapply(MSK_Aneuploid.TypeDetail[, 2:40], as.character)
MSK_Aneuploid.TypeDetail[, 2:40] <- sapply(MSK_Aneuploid.TypeDetail[, 2:40], as.numeric)


MSK_Aneuploid.TypeDetail_melt<- melt(MSK_Aneuploid.TypeDetail) 
MSK_Aneuploid.TypeDetail_melt$variable <- factor(MSK_Aneuploid.TypeDetail_melt$variable, level = unique(rev(MSK_Aneuploid.TypeDetail_melt$variable)))

ggplot(MSK_Aneuploid.TypeDetail_melt, aes(x= Type, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("MSK Cancer Type Detailed") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_CancerTypeDetailed_MSK.pdf
# 7x8

#write.csv( table(MSK_Aneuploid$`Cancer Type Detailed`), "MSK.Num.CancerType.csv")



# Make heatmap looking at how cancer types are related based on aneuploidy
rownames(MSK_Aneuploid.Type)<- MSK_Aneuploid.Type$Type
col<- colorRampPalette(c("blue", "white", "red"))(20)
heatmap(x = as.matrix(MSK_Aneuploid.Type[,c(2:40)]), col = col)
# plot.heatmap.Aneuploid_CancerType_MSK.pdf
# 10x10


# These have the most chrm 6 arm separation
# Hepatobiliary cancer   # bile duct, gallbladder or liver
# Melanoma #Skin
# Mesothelioma #lung
# cervical 
# pancreatic


#### MSK ####
head(MSK_Aneuploidy)

MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_Info, by.x="SAMPLE_ID", by.y= "Sample ID")

MSK_TotalAneuploid.Type<- data.frame()
for (i in 1:length(unique(MSK_Aneuploid$`Cancer Type`) )){
  MetType<- unique(MSK_Aneuploid$`Cancer Type`)[i]
  MSK_TotalAneuploid.Type<- rbind(MSK_TotalAneuploid.Type, c(as.character(MetType), 
                                                   colMeans(abs(subset(MSK_Aneuploid, 
                                                                   `Cancer Type` == MetType )[,3:41]), na.rm=TRUE ))  )
  
}
MSK_TotalAneuploid.Type
MSK_TotalAneuploid.Type<- as.data.frame(MSK_TotalAneuploid.Type)

MSK_TotalAneuploid.Type[, 2:40] <- sapply(MSK_TotalAneuploid.Type[, 2:40], as.character)
MSK_TotalAneuploid.Type[, 2:40] <- sapply(MSK_TotalAneuploid.Type[, 2:40], as.numeric)
MSK_TotalAneuploid.Type$MeanAneuploid<- rowSums(MSK_TotalAneuploid.Type[, 2:40])
colnames(MSK_TotalAneuploid.Type)<- c("Type", "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                       "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                       "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean Aneuploidy")

MSK_TotalAneuploid.Type<- MSK_TotalAneuploid.Type[order(MSK_TotalAneuploid.Type$`Mean Aneuploidy`),]
MSK_TotalAneuploid.Type$Type<- factor(MSK_TotalAneuploid.Type$Type, 
                                       levels = c(MSK_TotalAneuploid.Type$Type))

ggplot(MSK_TotalAneuploid.Type, aes(x= Type, y=`Mean Aneuploidy`))+
  geom_bar(stat="identity")+
  ylab("Average aneuploid arms")+
  xlab("Type") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TotalAneuploidy_CancerType_MSK.pdf
# 5x5

#write.csv( MSK_TotalAneuploid.Type, "MSK.totalAneuploidy.Type.csv")



#### MSK    Cancer Type Co-Occurence ######

# For each mutation get cancer type and non-type data
#   get chromosome gain vs neutral/loss data
#   get chromosome loss vs neutral/gain data
# Do fisher exact test per chromosome arm on mutant vs no mutant
# Put it into a dataset

CancerType.MSK<- unique(MSK_Info$`Cancer Type`)

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA" )

MSK.MutualExclusivity.PerCancerType<- data.frame(CancerType= as.character(), 
                                             Chrm_arm = as.character(), 
                                             Dataset = as.character(),
                                             
                                             NoGain.NotType = numeric(), 
                                             Gain.Type	= numeric(), 
                                             NoGain.Type = numeric(), 
                                             Gain.NotType = numeric(), 
                                             GainvsNeutralLoss_P = numeric(), 
                                             GainvsNeutralLoss_OddsRatio = numeric(),
                                             
                                             NoLoss.NotType = numeric(), 
                                             Loss.Type	= numeric(), 
                                             NoLoss.Type = numeric(), 
                                             Loss.NotType = numeric(), 
                                             LossvsNeutralGain_P = numeric(), 
                                             LossvsNeutralGain_OddsRatio = numeric() )   

for (Type in CancerType.MSK){  #Per mutation 
  Mut_Tumors<- subset(MSK_Info, `Cancer Type` == Type)$`Sample ID`
  NoMut_Tumors<- subset(MSK_Aneuploidy, ! SAMPLE_ID %in% Mut_Tumors)$SAMPLE_ID
  
  
  
  for (i in 3:41){ # Per chromosome arm
    NoGain.NoMutx <- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & !MSK_Aneuploidy[i] == 1)$SAMPLE_ID)
    Gain.NoMutx <- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & MSK_Aneuploidy[i] == 1 )$SAMPLE_ID)
    Gain.Mutx	<- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & MSK_Aneuploidy[i] == 1 )$SAMPLE_ID)
    NoGain.Mutx <- length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & !MSK_Aneuploidy[i] == 1 )$SAMPLE_ID)
    GainvsNeutralLoss_test <- fisher.test(data.frame( NotType = c(NoGain.NoMutx, Gain.NoMutx), CancerType = c(NoGain.Mutx, Gain.Mutx) ))
    
    NoLoss.NoMutx = length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & !MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
    Loss.NoMutx	= length(subset(MSK_Aneuploidy, SAMPLE_ID %in% NoMut_Tumors & MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
    NoLoss.Mutx = length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & !MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
    Loss.Mutx = length(subset(MSK_Aneuploidy, SAMPLE_ID %in% Mut_Tumors & MSK_Aneuploidy[i] == -1)$SAMPLE_ID)
    LossvsNeutralGain_test <- fisher.test(data.frame( NotType = c(NoLoss.NoMutx, Loss.NoMutx), CancerType = c(NoLoss.Mutx, Loss.Mutx)))
    
    
    MSK.MutualExclusivity.PerCancerType<- rbind(MSK.MutualExclusivity.PerCancerType, 
                                            data.frame(CancerType= Type,
                                                       Chrm_arm = colnames(MSK_Aneuploidy)[i],
                                                       Dataset = "msk_met_2021",
                                                       
                                                       NoGain.NotType = NoGain.NoMutx,
                                                       Gain.NotType = Gain.NoMutx, 
                                                       NoGain.Type = NoGain.Mutx,  
                                                       Gain.Type	= Gain.Mutx, 
                                                       GainvsNeutralLoss_P = GainvsNeutralLoss_test$p.value, 
                                                       GainvsNeutralLoss_OddsRatio = GainvsNeutralLoss_test$estimate,
                                                       
                                                       NoLoss.NotType = NoLoss.NoMutx, 
                                                       Loss.NotType = Loss.NoMutx, 
                                                       NoLoss.Type = NoLoss.Mutx, 
                                                       Loss.Type	= Loss.Mutx,
                                                       LossvsNeutralGain_P = LossvsNeutralGain_test$p.value, 
                                                       LossvsNeutralGain_OddsRatio = LossvsNeutralGain_test$estimate ) )
    
  }
}


head(MSK.MutualExclusivity.PerCancerType)
MSK.MutualExclusivity.PerCancerType$log2OddsRatio_Gain<- log2(MSK.MutualExclusivity.PerCancerType$GainvsNeutralLoss_OddsRatio)
MSK.MutualExclusivity.PerCancerType$log2OddsRatio_Loss<- log2(MSK.MutualExclusivity.PerCancerType$LossvsNeutralGain_OddsRatio)
MSK.MutualExclusivity.PerCancerType$Chrm_arm<- sub('.', '', MSK.MutualExclusivity.PerCancerType$Chrm_arm) # turn arm label from "x1q" into "1q"
MSK.MutualExclusivity.PerCancerType$Chrm_arm<- factor(MSK.MutualExclusivity.PerCancerType$Chrm_arm, 
                                                      levels = c("22q","21q","20q", "20p", "19q", "19p", "18q", "18p", "17q", "17p", "16q", "16p", 
                                                                 "15q", "14q", "13q","12q", "12p", "11q","11p",  "10q", "10p","9q",  "9p", "8q","8p",
                                                                 "7q", "7p", "6q","6p","5q",   "5p", "4q", "4p","3q", "3p", "2q", "2p", "1q","1p") )


ggplot(MSK.MutualExclusivity.PerCancerType, aes(x=CancerType, y=Chrm_arm, fill = log2OddsRatio_Gain))+
  geom_tile()+
  xlab("Chromosome arm")+
  ylab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,  limits=c(-5, 5),
                       name="Co-occurance\nArm Gain\nMSK") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CoOccurance.PerCancerType_Gain_lim5.pdf
# 10x10 


ggplot(MSK.MutualExclusivity.PerCancerType, aes(x=CancerType, y=Chrm_arm, fill = log2OddsRatio_Loss))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,  limits=c(-5, 5),
                       name="Co-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CoOccurance.PerCancerType_Loss_lim5.pdf
# 10x10


## Plot ratio and p-value
MSK.MutualExclusivity.PerCancerType$Type_chrm<-paste(MSK.MutualExclusivity.PerCancerType$CancerType, MSK.MutualExclusivity.PerCancerType$Chrm_arm)

# Loss: 
ggplot(MSK.MutualExclusivity.PerCancerType, aes(y= -log2(LossvsNeutralGain_P), x=log2OddsRatio_Loss))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Loss>1.5 & LossvsNeutralGain_P< 1E-35, 
                             as.character(Type_chrm),'')), hjust=1, vjust= 1) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Loss)") +
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Type_Loss_labelleft.pdf
# 5x5

# Gain: 
ggplot(MSK.MutualExclusivity.PerCancerType, aes(y= -log2(GainvsNeutralLoss_P), x=log2OddsRatio_Gain))+
  geom_point()+
  geom_text(aes(label=ifelse(log2OddsRatio_Gain>1.5 & GainvsNeutralLoss_P< 1E-35, 
                             as.character(Type_chrm),'')), hjust=1, vjust=1) + 
  ylab("-log2(P-value)") +
  xlab("log2(Odds Ratio Gain)") +
  theme_classic()
# plot.MSK.CoOccur.odssRatioPvalue_Type_Gain_labelleft.pdf
# 5x5


#  write.csv(MSK.MutualExclusivity.PerCancerType, "MSK.CoOccurance.PerCancerType.csv")




#### Percent Colorectal / APC-mut: Ts13 ####

#### Thyroid cancer Percent aneuploid #####
mean(colMeans(abs(subset(Arm_Call_Scores2, OncotreeLineage== "Thyroid Cancer")[,2:40])))
mean(colMeans(abs(subset(TCGA_Aneuploidy2, CANCER_TYPE== "Thyroid Cancer")[,14:52]), na.rm=TRUE))
mean(colMeans(abs(subset(MSK_Aneuploid, `Cancer Type`== "Thyroid Cancer")[,3:41]), na.rm=TRUE))

##### Linear regression model: Predict Arm Gain or Loss #####
chroms <- expand.grid(c("p", "q"), c(seq(1, 22, 1), "X", "Y")) %>%
  apply(1, function(row) paste0(row[[2]], row[[1]]))

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)


#### DepMap ####

CCLE_Mutations2<- CCLE_Mutations[,c(1,8,16,20)]

CCLE_Mutations2<- subset(CCLE_Mutations2, !(Variant_Classification %in% ignoreMutations))  # only look at mutations that are deleterious to protein
CCLE_Mutations2<- subset(CCLE_Mutations2, Hugo_Symbol %in% genesOfFocus)
CCLE_Mutations2<- subset(CCLE_Mutations2, DepMap_ID %in% Arm_Call_Scores$X) # only look at cells with chromosome arm data

## Make a Linear Model and look at the weight of Tissue type, primary/mutation, and top cancer mutations: 

CCLE_Mutations3 <- data.frame(
  "CellID" = CCLE_Mutations2$DepMap_ID, 
  "TP53" =0, "PIK3CA" =0, "LRP1B" =0, "KRAS" =0, "APC" =0, 
  "FAT4" =0, "KMT2D" =0, "KMT2C" =0, "BRAF" =0, "ARID1A" =0, 
  "FAT1" =0, "PTEN" =0, "ATM" =0, "ZFHX3" =0, "CREBBP" =0, 
  
  "GRIN2A" =0, "NF1" =0, "PDE4DIP" =0, "PTPRT" =0, "TRRAP" =0, 
  "ERBB4" =0, "KMT2A" =0, "RB1" =0, "BRCA2" =0, "UBR5" =0, 
  "NOTCH1" =0, "MTOR" =0, "MED12" =0, "CTNNB1" =0, "EGFR" =0
)


for (i in 1:length(CCLE_Mutations3$CellID)) {
  MutantGenes<- subset(CCLE_Mutations2, DepMap_ID == CCLE_Mutations3$CellID[i])$Hugo_Symbol

  if("TP53" %in% MutantGenes ){
    CCLE_Mutations3$TP53[i]<- 1
  }
  if("PIK3CA" %in% MutantGenes){
    CCLE_Mutations3$PIK3CA[i]<- 1
  }
  if("LRP1B" %in% MutantGenes){
    CCLE_Mutations3$LRP1B[i]<- 1
  }
  if("KRAS" %in% MutantGenes){
    CCLE_Mutations3$KRAS[i]<- 1
  }
  if("APC" %in% MutantGenes){
    CCLE_Mutations3$APC[i]<- 1
  }
  if("FAT4" %in% MutantGenes){
    CCLE_Mutations3$FAT4[i]<- 1
  }
  if("KMT2D" %in% MutantGenes){
    CCLE_Mutations3$KMT2D[i]<- 1
  }
  if("KMT2C" %in% MutantGenes){
    CCLE_Mutations3$KMT2C[i]<- 1
  }
  if("BRAF" %in% MutantGenes){
    CCLE_Mutations3$BRAF[i]<- 1
  }
  if("ARID1A" %in% MutantGenes){
    CCLE_Mutations3$ARID1A[i]<- 1
  }
  if("FAT1" %in% MutantGenes){
    CCLE_Mutations3$FAT1[i]<- 1
  }
  if("PTEN" %in% MutantGenes){
    CCLE_Mutations3$PTEN[i]<- 1
  }
  if("ATM" %in% MutantGenes){
    CCLE_Mutations3$ATM[i]<- 1
  }
  if("ZFHX3" %in% MutantGenes){
    CCLE_Mutations3$ZFHX3[i]<- 1
  }
  if("CREBBP" %in% MutantGenes){
    CCLE_Mutations3$CREBBP[i]<- 1
  }
  if("GRIN2A" %in% MutantGenes){
    CCLE_Mutations3$GRIN2A[i]<- 1
  }
  if("NF1" %in% MutantGenes){
    CCLE_Mutations3$NF1[i]<- 1
  }
  if("PDE4DIP" %in% MutantGenes){
    CCLE_Mutations3$PDE4DIP[i]<- 1
  }
  if("PTPRT" %in% MutantGenes){
    CCLE_Mutations3$PTPRT[i]<- 1
  }
  if("TRRAP" %in% MutantGenes){
    CCLE_Mutations3$TRRAP[i]<- 1
  }
  if("ERBB4" %in% MutantGenes){
    CCLE_Mutations3$ERBB4[i]<- 1
  }
  if("KMT2A" %in% MutantGenes){
    CCLE_Mutations3$KMT2A[i]<- 1
  }
  if("RB1" %in% MutantGenes){
    CCLE_Mutations3$RB1[i]<- 1
  }
  if("BRCA2" %in% MutantGenes){
    CCLE_Mutations3$BRCA2[i]<- 1
  }
  if("UBR5" %in% MutantGenes){
    CCLE_Mutations3$UBR5[i]<- 1
  }
  if("NOTCH1" %in% MutantGenes){
    CCLE_Mutations3$NOTCH1[i]<- 1
  }
  if("MTOR" %in% MutantGenes){
    CCLE_Mutations3$MTOR[i]<- 1
  }
  if("MED12" %in% MutantGenes){
    CCLE_Mutations3$MED12[i]<- 1
  }
  if("CTNNB1" %in% MutantGenes){
    CCLE_Mutations3$CTNNB1[i]<- 1
  }
  if("EGFR" %in% MutantGenes){
    CCLE_Mutations3$EGFR[i]<- 1
  }
} 


Arm_Call_Scores2<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,14,15,16,17,18)], by.x="X", by.y="ModelID")
Arm_Call_Scores2<- merge(Arm_Call_Scores2, Aneuploidy_Scores[,c(1,4)], by.x="X", by.y="DepMap_ID")
Arm_Call_ScoresMLR<- merge(Arm_Call_Scores2, unique(CCLE_Mutations3), by.x="X", by.y="CellID")
Arm_Call_ScoresMLR$Doubling<-Arm_Call_ScoresMLR$Genome.doublings !=0  # TRUE = 1+ genome doubling, FALSE = doubling  is 0. 
Arm_Call_ScoresMLR$Metastasis<-Arm_Call_ScoresMLR$PrimaryOrMetastasis =="Metastatic" # TRUE = Primary, FALSE = NA or Metastatic
# rowSums(abs(Arm_Call_ScoresMLR[,2:40])) #patient 31, ACH-000038 has no aneuploid arms. use as reference for lineage aneuploidy. so reference is set at 0
Arm_Call_ScoresMLR$OncotreeLineage[26]<- c("Reference") 
Arm_Call_ScoresMLR$OncotreeLineage<- factor(Arm_Call_ScoresMLR$OncotreeLineage, level = unique(Arm_Call_ScoresMLR$OncotreeLineage))


LinearModelPerChrm<- data.frame()

for (i in 2:40){
  linear<- lm(Arm_Call_ScoresMLR[,i] ~ relevel(OncotreeLineage, ref = "Reference")  + #Lymphoid has lowest aneuploidy level, set as reference
                
                TP53 + PIK3CA + LRP1B + KRAS + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
              
                Metastasis +  # is Metastasis
              Doubling, # Genome doubling
              
              
              data = Arm_Call_ScoresMLR)$coefficients
  LinearModelPerChrm<- rbind(LinearModelPerChrm, linear)
}
# using "Bile Duct Cancer" as the tumor type comparison factor

colnames(LinearModelPerChrm) <- c("Intercept", 
                                  "Ovary/Fallopian Tube", "Myeloid", "Bowel", 
                                  "Skin", "Lung", "Kidney", 
                                  "Breast", "Bladder/Urinary Tract", 
                                  "Lymphoid", "Pancreas", 
                                  "CNS/Brain",  "Soft Tissue", "Bone", 
                                  "Fibroblast", "Esophagus/Stomach", "Thyroid",
                                  "Peripheral Nervous System", "Pleura",  
                                  "Prostate", "Biliary Tract", "Head and Neck", 
                                  "Uterus", "Liver", "Ampulla of Vater", 
                                  
                                  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                                  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                                  
                                  "Metastasis", 
                                  "Genome.doublings"
)

LinearModelPerChrm<- rbind(LinearModelPerChrm, colMeans(LinearModelPerChrm))
rownames(LinearModelPerChrm) <- c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                  "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                  "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean")


plot.DepMap.LM<- data.frame(t(LinearModelPerChrm))
plot.DepMap.LM$Factor<- factor(rownames(plot.DepMap.LM), level= c("Intercept", 
                                                                  "Ampulla of Vater", "Biliary Tract", "Bladder/Urinary Tract", "Bone", "Bowel",  "Breast", 
                                                                  "CNS/Brain", "Esophagus/Stomach",  "Fibroblast",  "Head and Neck", "Kidney", 
                                                                  "Liver", "Lung", "Lymphoid", "Myeloid",   "Ovary/Fallopian Tube",  
                                                                  "Pancreas",  "Peripheral Nervous System", "Pleura", "Prostate",  
                                                                  "Skin", "Soft Tissue", "Thyroid", "Uterus", 
                                                                  
                                                                  "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                                  "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                                  "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                                  "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                                  "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                                  
                                                                  "Metastasis", "Genome.doublings"         
                                                                   ))


plot.DepMap.LM$Type<- c("Intercept", 
           
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           
           "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
           
           "Metastatic Status",
           "Genome Doubling"
           )

pdf("plot.DepMap.LM_perChrm.pdf", width =8, height =4)

for (i in 1:40){
  ChrmX<- colnames(plot.DepMap.LM)[i]
  plot(
ggplot(plot.DepMap.LM, aes(x=Factor, y=plot.DepMap.LM[,i], fill= Type))+
  geom_bar(stat="identity")+
  ylab(paste("DepMap linear model \ncoefficient: Chrm ", ChrmX))+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.1q.DepMap_color.pdf
)
}

dev.off()



colMeans(abs(LinearModelPerChrm))
colMeans(LinearModelPerChrm)
# ERBB2, KRAS, CTNNB1, MYC and PIK3CA largest effects



# absolute mean of Intercept, Tissue type, metastasis/Primary, and Top Mutations
WeightofFactors<- c(mean(abs(LinearModelPerChrm$Intercept[1:39])),  #Intercept
                     mean(colMeans(abs(LinearModelPerChrm[1:39, 2:25]))), #tissue type
                     mean(colMeans(abs(LinearModelPerChrm[1:39, 26:45]))), #mutation
                     mean(abs(LinearModelPerChrm$Metastasis[1:39])), #Metastatic status
                     mean(abs(LinearModelPerChrm$Genome.doublings[1:39])) #genome doubling
)
WeightofFactors
#   int       tissue     mutation    Metastasis     Genome
# 0.38913420 0.43367471 0.04923503 0.04693189 0.11067129


Mean.LM.DepMap<- data.frame(Type <- factor( c("intercept", "tissue" ,   "mutation",    "Metastasis",   "Genome Doubling"), 
                                         levels= c("intercept", "tissue" ,   "mutation",    "Metastasis",   "Genome Doubling")) , 
                         value<- c(0.05952669, 0.20558351, 0.12254265, 0.04487646, 0.11620954))

ggplot(Mean.LM.DepMap, aes(x=Type, y=value, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: DepMap mean of absolute effect")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.AbsMean.DepMap_color.pdf

write.csv(LinearModelPerChrm, "LinearModel.TissueMutation.PerChrmDepMap.csv")


ggplot(plot.DepMap.LM, aes(x=Factor, y=X1q, fill= Type))+
  geom_bar(stat="identity")+
  ylab(paste("DepMap linear model \ncoefficient: Chrm X1q"))+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()




# Heatmap of linear regression TCGA
tLinearModelPerChrm<- as.data.frame(t(LinearModelPerChrm))
tLinearModelPerChrm$Factor <- rownames(tLinearModelPerChrm)
m.tLinearModelPerChrm<- melt(tLinearModelPerChrm)
m.tLinearModelPerChrm$variable<- factor(m.tLinearModelPerChrm$variable, levels = rev(unique(m.tLinearModelPerChrm$variable)))
m.tLinearModelPerChrm$Factor<- factor(m.tLinearModelPerChrm$Factor, 
                                          levels= c("Intercept", 
                                                    "Ampulla of Vater", "Biliary Tract", "Bladder/Urinary Tract", "Bone", "Bowel",  "Breast", 
                                                    "CNS/Brain", "Esophagus/Stomach",  "Fibroblast",  "Head and Neck", "Kidney", 
                                                    "Liver", "Lung", "Lymphoid", "Myeloid",   "Ovary/Fallopian Tube",  
                                                    "Pancreas",  "Peripheral Nervous System", "Pleura", "Prostate",  
                                                    "Skin", "Soft Tissue", "Thyroid", "Uterus", 
                                                    
                                                    "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                    "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                    "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                    "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                    "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                    
                                                    "Metastasis", "Genome.doublings"         
                                          ))


ggplot(m.tLinearModelPerChrm, aes(y=variable, x=Factor, fill= value))+
  geom_tile()+  
  xlab("Multivariate linear regression factor: DepMap")+
  ylab("Chromosome arm") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1.3, 1.3),
                       name="Coefficient") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# 10x10
# plot.heatmap.MLR.coefficient.DepMap.pdf


#### DepMap FOSL1 LM #####

## Look at factors influencing FOSL1 CRISPR Score: 

Arm_Call_Scores2<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,14,15,16,17,18)], by.x="X", by.y="ModelID")
Arm_Call_Scores2<- merge(Arm_Call_Scores2, Aneuploidy_Scores[,c(1,4)], by.x="X", by.y="DepMap_ID")
Arm_Call_ScoresFOSL1<- merge(Arm_Call_Scores2, unique(CCLE_Mutations3), by.x="X", by.y="CellID")
Arm_Call_ScoresFOSL1$Doubling<- Arm_Call_ScoresFOSL1$Genome.doublings !=0 # TRUE = 1+ genome doubling, FALSE = doubling  is 0. 
Arm_Call_ScoresFOSL1$Metastasis<- Arm_Call_ScoresFOSL1$PrimaryOrMetastasis =="Metastatic" # TRUE = Primary, FALSE = NA or Metastatic
Arm_Call_ScoresFOSL1<- merge(Arm_Call_ScoresFOSL1, CRISPR_Gene_Effect[,c("X", "FOSL1..8061.")], by.x="X", by.y="X")
# rowSums(abs(Arm_Call_ScoresFOSL1[,2:40])) #patient 31, ACH-000038 has no aneuploid arms. use as reference for lineage aneuploidy. so reference is set at 0
Arm_Call_ScoresFOSL1$OncotreeLineage[48]<- c("Reference") # ACH-000038 has no aneuploid arms. use as reference for lineage aneuploidy. so reference is set at 0
Arm_Call_ScoresFOSL1$OncotreeLineage<- factor(Arm_Call_ScoresFOSL1$OncotreeLineage, level = unique(Arm_Call_ScoresFOSL1$OncotreeLineage))



DepMap.FOSL1.CRISPR<- lm(FOSL1..8061. ~ relevel(OncotreeLineage, ref = "Reference")  + #Lymphoid has lowest aneuploidy level, set as reference
                
                TP53 + PIK3CA + LRP1B + KRAS + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                
                  X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                  X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                  X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                  X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                  X21q +X22q +
                # aneuploid arms
                
                Metastasis +  # is Metastasis
                Doubling, # Genome doubling
              
              
              data = Arm_Call_ScoresFOSL1)$coefficients

DepMap.FOSL1.CRISPR<- data.frame(DepMap.FOSL1.CRISPR)
rownames(DepMap.FOSL1.CRISPR) <- c("Intercept", 
                                  "Ovary/Fallopian Tube", "Myeloid", "Bowel", 
                                  "Skin", "Lung", "Kidney", 
                                  "Breast", "Bladder/Urinary Tract", 
                                  "Lymphoid", "Pancreas", 
                                  "CNS/Brain",  "Soft Tissue", "Bone", 
                                  "Fibroblast", "Esophagus/Stomach", "Thyroid",
                                  "Peripheral Nervous System", "Pleura",  
                                  "Prostate", "Biliary Tract", "Head and Neck", 
                                  "Uterus", "Liver", "Ampulla of Vater", 
                                  
                                  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                                  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                                  
                                  "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                  "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                  "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                  "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                  "21q", "22q", 
                                  
                                  "Metastasis", 
                                  "Genome.doublings"
)



DepMap.FOSL1.CRISPR$Factor<- factor(rownames(DepMap.FOSL1.CRISPR), level= c("Intercept", 
                                                                  "Ampulla of Vater", "Biliary Tract", "Bladder/Urinary Tract", "Bone", "Bowel",  "Breast", 
                                                                  "CNS/Brain", "Esophagus/Stomach",  "Fibroblast",  "Head and Neck", "Kidney", 
                                                                  "Liver", "Lung", "Lymphoid", "Myeloid",   "Ovary/Fallopian Tube",  
                                                                  "Pancreas",  "Peripheral Nervous System", "Pleura", "Prostate",  
                                                                  "Skin", "Soft Tissue", "Thyroid", "Uterus", 
                                                                  
                                                                  "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                                  "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                                  "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                                  "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                                  "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                                  
                                                                  "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                                  "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                                  "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                                  "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                                  "21q", "22q", 
                                                                  
                                                                  "Metastasis", "Genome.doublings"         
))


DepMap.FOSL1.CRISPR$Type<- c("Intercept", 
                        
                        "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                        "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                        "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                        "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                        
                        "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                        "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                        "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                        "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                        "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                        "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                        
                        "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                        "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                        "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                        "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                        "Chrm CN", "Chrm CN", 
                        
                        "Metastatic Status",
                        "Genome Doubling"
)


    ggplot(DepMap.FOSL1.CRISPR, aes(x=Factor, y=as.numeric(DepMap.FOSL1.CRISPR), fill= Type))+
      geom_bar(stat="identity")+
      ylab(paste("DepMap linear model coefficient:\n FOSL1 CRISPR score\n <- higher dependency  |   lower dependency->"))+
      xlab("")+
      scale_x_discrete(guide = guide_axis(angle = 90)) +
      theme_classic()
    # plot.LMcoefficient.DepMap_FOSL1CRISPR.pdf

    

## FOSL1 expression ##
    # Step one: get DepMap expression data
    # DepMap_Expression 
    
    ## Look at factors influencing FOSL1 expression: 
    
    DepMap.FOSL1.Expression<- merge(Arm_Call_Scores, Cell_Info[,c(1,6,7,14,15,16,17,18)], by.x="X", by.y="ModelID")
    DepMap.FOSL1.Expression<- merge(DepMap.FOSL1.Expression, Aneuploidy_Scores[,c(1,4)], by.x="X", by.y="DepMap_ID")
    DepMap.FOSL1.Expression<- merge(DepMap.FOSL1.Expression, unique(CCLE_Mutations3), by.x="X", by.y="CellID")
    DepMap.FOSL1.Expression$Doubling<- DepMap.FOSL1.Expression$Genome.doublings !=0 # TRUE = 1+ genome doubling, FALSE = doubling  is 0. 
    DepMap.FOSL1.Expression$Metastasis<- DepMap.FOSL1.Expression$PrimaryOrMetastasis =="Metastatic" # TRUE = Primary, FALSE = NA or Metastatic
    DepMap.FOSL1.Expression<- merge(DepMap.FOSL1.Expression, DepMap_Expression[,c("X", "FOSL1..8061.")], by.x="X", by.y="X")
    # rowSums(abs(DepMap.FOSL1.Expression[,2:40])) #patient 14, ACH-000038 has no aneuploid arms. use as reference for lineage aneuploidy. so reference is set at 0
    DepMap.FOSL1.Expression$OncotreeLineage[14]<- c("Reference") # ACH-000038 has no aneuploid arms. use as reference for lineage aneuploidy. so reference is set at 0
    DepMap.FOSL1.Expression$OncotreeLineage<- factor(DepMap.FOSL1.Expression$OncotreeLineage, level = unique(DepMap.FOSL1.Expression$OncotreeLineage))
    # 645 samples
    
    
    DepMap.FOSL1.ExpLM<- lm(FOSL1..8061. ~ relevel(OncotreeLineage, ref = "Reference")  + #Lymphoid has lowest aneuploidy level, set as reference
                               
                               TP53 + PIK3CA + LRP1B + KRAS + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                               FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                               ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                               
                               X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                               X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                               X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                               X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                               X21q +X22q +
                               # aneuploid arms
                               
                               Metastasis +  # is Metastasis
                               Doubling, # Genome doubling
                             
                             
                             data = DepMap.FOSL1.Expression)$coefficients
    
    DepMap.FOSL1.ExpLM<- data.frame(DepMap.FOSL1.ExpLM)
    rownames(DepMap.FOSL1.ExpLM) <- c("Intercept", 
                                       "Ovary/Fallopian Tube", "Myeloid", "Bowel", 
                                       "Skin", "Lung", "Kidney", 
                                       "Breast", "Bladder/Urinary Tract", 
                                       "Lymphoid", "Pancreas", 
                                       "CNS/Brain",  "Soft Tissue", "Bone", 
                                       "Fibroblast", "Esophagus/Stomach", "Thyroid",
                                       "Peripheral Nervous System", "Pleura",  
                                       "Prostate", "Biliary Tract", "Head and Neck", 
                                       "Uterus", "Liver", "Ampulla of Vater", 
                                       
                                       "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                                       "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                       "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                                       
                                       "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                       "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                       "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                       "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                       "21q", "22q", 
                                       
                                       "Metastasis", 
                                       "Genome.doublings"
    )
    
    
    
    DepMap.FOSL1.ExpLM$Factor<- factor(rownames(DepMap.FOSL1.ExpLM), level= c("Intercept", 
                                                                                "Ampulla of Vater", "Biliary Tract", "Bladder/Urinary Tract", "Bone", "Bowel",  "Breast", 
                                                                                "CNS/Brain", "Esophagus/Stomach",  "Fibroblast",  "Head and Neck", "Kidney", 
                                                                                "Liver", "Lung", "Lymphoid", "Myeloid",   "Ovary/Fallopian Tube",  
                                                                                "Pancreas",  "Peripheral Nervous System", "Pleura", "Prostate",  
                                                                                "Skin", "Soft Tissue", "Thyroid", "Uterus", 
                                                                                
                                                                                "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                                                "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                                                "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                                                "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                                                "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                                                
                                                                                "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                                                "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                                                "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                                                "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                                                "21q", "22q", 
                                                                                
                                                                                "Metastasis", "Genome.doublings"         
    ))
    
    
    DepMap.FOSL1.ExpLM$Type<- c("Intercept", 
                                 
                                 "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                                 "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                                 "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                                 "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                                 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation", "Mutation", 
                                 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", 
                                 
                                 "Metastatic Status",
                                 "Genome Doubling"
    )
    
    
    ggplot(DepMap.FOSL1.ExpLM, aes(x=Factor, y=as.numeric(DepMap.FOSL1.ExpLM), fill= Type))+
      geom_bar(stat="identity")+
      ylab(paste("DepMap linear model coefficient:\n FOSL1 RNA expression"))+
      xlab("")+
      scale_x_discrete(guide = guide_axis(angle = 90)) +
      theme_classic()
    # plot.LMcoefficient.DepMap_FOSL1RNA.pdf
    # 13x4

    
       ### FOSL1 expression ####
    
# Plot FOSL1 expression per tissue type: 
ggplot(DepMap.FOSL1.Expression, aes(x= OncotreeLineage, y= FOSL1..8061.))+ 
  geom_boxplot()+
  ylab(paste("FOSL1 RNA expression"))+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  theme_classic()
## plot.DepMap.RNAPerTissue_FOSL1.pdf
# 10x4

# Plot FOSL1 CRISPR Score per tissue type: 
ggplot(Arm_Call_ScoresFOSL1, aes(x= OncotreeLineage, y= FOSL1..8061.))+ 
  geom_boxplot()+
  ylab(paste("FOSL1 CRISPR Score"))+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  theme_classic()
## plot.DepMap.CRISPRScore_FOSL1.pdf
#10x4


# Plot FOSL1 CRISPR Score for samples with/without KRAS, BRAF, MTOR, EGFR or PIK3CA mutations: 
CCLE_Mutations4<- CCLE_Mutations[,c(1,8,16,20)]
CCLE_Mutations4<- subset(CCLE_Mutations4, !(Variant_Classification %in% ignoreMutations)) # only look at mutations that are deleterious to protein
CCLE_Mutations4<- subset(CCLE_Mutations4, Hugo_Symbol %in% genesOfFocus)
## Make a Linear Model and look at the weight of Tissue type, primary/mutation, and top cancer mutations: 

CCLE_Mutations5 <- data.frame(
  "CellID" = CCLE_Mutations4$DepMap_ID, 
  "TP53" =0, "PIK3CA" =0, "LRP1B" =0, "KRAS" =0, "APC" =0, 
  "FAT4" =0, "KMT2D" =0, "KMT2C" =0, "BRAF" =0, "ARID1A" =0, 
  "FAT1" =0, "PTEN" =0, "ATM" =0, "ZFHX3" =0, "CREBBP" =0, 
  
  "GRIN2A" =0, "NF1" =0, "PDE4DIP" =0, "PTPRT" =0, "TRRAP" =0, 
  "ERBB4" =0, "KMT2A" =0, "RB1" =0, "BRCA2" =0, "UBR5" =0, 
  "NOTCH1" =0, "MTOR" =0, "MED12" =0, "CTNNB1" =0, "EGFR" =0
)

for (i in 1:length(CCLE_Mutations5$CellID)) {
  MutantGenes<- subset(CCLE_Mutations4, DepMap_ID == CCLE_Mutations5$CellID[i])$Hugo_Symbol
  
  if("TP53" %in% MutantGenes ){
    CCLE_Mutations5$TP53[i]<- 1
  }
  if("PIK3CA" %in% MutantGenes){
    CCLE_Mutations5$PIK3CA[i]<- 1
  }
  if("LRP1B" %in% MutantGenes){
    CCLE_Mutations5$LRP1B[i]<- 1
  }
  if("KRAS" %in% MutantGenes){
    CCLE_Mutations5$KRAS[i]<- 1
  }
  if("APC" %in% MutantGenes){
    CCLE_Mutations5$APC[i]<- 1
  }
  if("FAT4" %in% MutantGenes){
    CCLE_Mutations5$FAT4[i]<- 1
  }
  if("KMT2D" %in% MutantGenes){
    CCLE_Mutations5$KMT2D[i]<- 1
  }
  if("KMT2C" %in% MutantGenes){
    CCLE_Mutations5$KMT2C[i]<- 1
  }
  if("BRAF" %in% MutantGenes){
    CCLE_Mutations5$BRAF[i]<- 1
  }
  if("ARID1A" %in% MutantGenes){
    CCLE_Mutations5$ARID1A[i]<- 1
  }
  if("FAT1" %in% MutantGenes){
    CCLE_Mutations5$FAT1[i]<- 1
  }
  if("PTEN" %in% MutantGenes){
    CCLE_Mutations5$PTEN[i]<- 1
  }
  if("ATM" %in% MutantGenes){
    CCLE_Mutations5$ATM[i]<- 1
  }
  if("ZFHX3" %in% MutantGenes){
    CCLE_Mutations5$ZFHX3[i]<- 1
  }
  if("CREBBP" %in% MutantGenes){
    CCLE_Mutations5$CREBBP[i]<- 1
  }
  if("GRIN2A" %in% MutantGenes){
    CCLE_Mutations5$GRIN2A[i]<- 1
  }
  if("NF1" %in% MutantGenes){
    CCLE_Mutations5$NF1[i]<- 1
  }
  if("PDE4DIP" %in% MutantGenes){
    CCLE_Mutations5$PDE4DIP[i]<- 1
  }
  if("PTPRT" %in% MutantGenes){
    CCLE_Mutations5$PTPRT[i]<- 1
  }
  if("TRRAP" %in% MutantGenes){
    CCLE_Mutations5$TRRAP[i]<- 1
  }
  if("ERBB4" %in% MutantGenes){
    CCLE_Mutations5$ERBB4[i]<- 1
  }
  if("KMT2A" %in% MutantGenes){
    CCLE_Mutations5$KMT2A[i]<- 1
  }
  if("RB1" %in% MutantGenes){
    CCLE_Mutations5$RB1[i]<- 1
  }
  if("BRCA2" %in% MutantGenes){
    CCLE_Mutations5$BRCA2[i]<- 1
  }
  if("UBR5" %in% MutantGenes){
    CCLE_Mutations5$UBR5[i]<- 1
  }
  if("NOTCH1" %in% MutantGenes){
    CCLE_Mutations5$NOTCH1[i]<- 1
  }
  if("MTOR" %in% MutantGenes){
    CCLE_Mutations5$MTOR[i]<- 1
  }
  if("MED12" %in% MutantGenes){
    CCLE_Mutations5$MED12[i]<- 1
  }
  if("CTNNB1" %in% MutantGenes){
    CCLE_Mutations5$CTNNB1[i]<- 1
  }
  if("EGFR" %in% MutantGenes){
    CCLE_Mutations5$EGFR[i]<- 1
  }
} 


Mutations.FOSL1<- merge(unique(CCLE_Mutations5), DepMap_Expression[,c("X", "FOSL1..8061.")], by.x="CellID", by.y="X")
Mutations.FOSL1<- merge(Mutations.FOSL1, CRISPR_Gene_Effect[,c("X", "FOSL1..8061.")], by.x="CellID", by.y="X")


ggplot(Mutations.FOSL1, aes(x= factor(KRAS), y= FOSL1..8061..y))+ # FOSL1 CRISPR gene effect
  geom_boxplot()+
  ylab(paste("FOSL1 CRISPR Score"))+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  theme_classic()
## plot.DepMap.CRISPRScore_FOSL1.pdf
#10x4



#### TCGA ####

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR", "IDH1", "IDH2"
)


TCGA_Mutation2<- subset(TCGA_Mutation, !(Variant_Classification %in% ignoreMutations)) # only look at mutations that are deleterious to protein
TCGA_Mutation2<- subset(TCGA_Mutation2, Hugo_Symbol %in% genesOfFocus)


TCGA_Mutations3<- data.frame(
  "TumorID" = TCGA_Mutation2$Tumor_Sample_Barcode, 
  "TP53" =0, "PIK3CA" =0, "LRP1B" =0, "KRAS" =0, "APC" =0, 
  "FAT4" =0, "KMT2D" =0, "KMT2C" =0, "BRAF" =0, "ARID1A" =0, 
  "FAT1" =0, "PTEN" =0, "ATM" =0, "ZFHX3" =0, "CREBBP" =0, 
  "GRIN2A" =0, "NF1" =0, "PDE4DIP" =0, "PTPRT" =0, "TRRAP" =0, 
  "ERBB4" =0, "KMT2A" =0, "RB1" =0, "BRCA2" =0, "UBR5" =0, 
  "NOTCH1" =0, "MTOR" =0, "MED12" =0, "CTNNB1" =0, "EGFR" =0,
  "IDH1" =0, "IDH2" =0
)

for (i in 1:length(TCGA_Mutation2$Tumor_Sample_Barcode)) {
  MutantGenes<- unique(subset(TCGA_Mutation2, Tumor_Sample_Barcode == TCGA_Mutation2$Tumor_Sample_Barcode[i])$Hugo_Symbol)
  
  if("TP53" %in% MutantGenes ){
    TCGA_Mutations3$TP53[i]<- 1
  }
  if("PIK3CA" %in% MutantGenes){
    TCGA_Mutations3$PIK3CA[i]<- 1
  }
  if("LRP1B" %in% MutantGenes){
    TCGA_Mutations3$LRP1B[i]<- 1
  }
  if("KRAS" %in% MutantGenes){
    TCGA_Mutations3$KRAS[i]<- 1
  }
  if("APC" %in% MutantGenes){
    TCGA_Mutations3$APC[i]<- 1
  }
  if("FAT4" %in% MutantGenes){
    TCGA_Mutations3$FAT4[i]<- 1
  }
  if("KMT2D" %in% MutantGenes){
    TCGA_Mutations3$KMT2D[i]<- 1
  }
  if("KMT2C" %in% MutantGenes){
    TCGA_Mutations3$KMT2C[i]<- 1
  }
  if("BRAF" %in% MutantGenes){
    TCGA_Mutations3$BRAF[i]<- 1
  }
  if("ARID1A" %in% MutantGenes){
    TCGA_Mutations3$ARID1A[i]<- 1
  }
  if("FAT1" %in% MutantGenes){
    TCGA_Mutations3$FAT1[i]<- 1
  }
  if("PTEN" %in% MutantGenes){
    TCGA_Mutations3$PTEN[i]<- 1
  }
  if("ATM" %in% MutantGenes){
    TCGA_Mutations3$ATM[i]<- 1
  }
  if("ZFHX3" %in% MutantGenes){
    TCGA_Mutations3$ZFHX3[i]<- 1
  }
  if("CREBBP" %in% MutantGenes){
    TCGA_Mutations3$CREBBP[i]<- 1
  }
  if("GRIN2A" %in% MutantGenes){
    TCGA_Mutations3$GRIN2A[i]<- 1
  }
  if("NF1" %in% MutantGenes){
    TCGA_Mutations3$NF1[i]<- 1
  }
  if("PDE4DIP" %in% MutantGenes){
    TCGA_Mutations3$PDE4DIP[i]<- 1
  }
  if("PTPRT" %in% MutantGenes){
    TCGA_Mutations3$PTPRT[i]<- 1
  }
  if("TRRAP" %in% MutantGenes){
    TCGA_Mutations3$TRRAP[i]<- 1
  }
  if("ERBB4" %in% MutantGenes){
    TCGA_Mutations3$ERBB4[i]<- 1
  }
  if("KMT2A" %in% MutantGenes){
    TCGA_Mutations3$KMT2A[i]<- 1
  }
  if("RB1" %in% MutantGenes){
    TCGA_Mutations3$RB1[i]<- 1
  }
  if("BRCA2" %in% MutantGenes){
    TCGA_Mutations3$BRCA2[i]<- 1
  }
  if("UBR5" %in% MutantGenes){
    TCGA_Mutations3$UBR5[i]<- 1
  }
  if("NOTCH1" %in% MutantGenes){
    TCGA_Mutations3$NOTCH1[i]<- 1
  }
  if("MTOR" %in% MutantGenes){
    TCGA_Mutations3$MTOR[i]<- 1
  }
  if("MED12" %in% MutantGenes){
    TCGA_Mutations3$MED12[i]<- 1
  }
  if("CTNNB1" %in% MutantGenes){
    TCGA_Mutations3$CTNNB1[i]<- 1
  }
  if("EGFR" %in% MutantGenes){
    TCGA_Mutations3$EGFR[i]<- 1
  }
  if("IDH1" %in% MutantGenes){
    TCGA_Mutations3$IDH1[i]<- 1
  }
  if("IDH2" %in% MutantGenes){
    TCGA_Mutations3$IDH2[i]<- 1
  }
} 


TCGA_Aneuploidy2<- merge(TCGA_Aneuploidy, TCGA_Sample[,c(2,4,13)], by.x="Sample", by.y="SAMPLE_ID")

TCGA_Aneuploidy3<- merge(TCGA_Aneuploidy2, TCGA_Mutations3, by.x="Sample", by.y="TumorID")
TCGA_Aneuploidy3$Doubling<- TCGA_Aneuploidy3$Genome_doublings != 0 # 1+ is labeled "TRUE" , no doubling is "FALSE"
TCGA_Aneuploidy3$Metastatic<- TCGA_Aneuploidy3$SAMPLE_TYPE == "Metastasis"
TCGA_Aneuploidy3$Primary<- TCGA_Aneuploidy3$SAMPLE_TYPE == "Primary"

rowSums(abs(TCGA_Aneuploidy3[,14:51]), na.rm = TRUE) #find cell line no aneuploidy as tissue type reference #686, TCGA-19-1385-01, glioblastoma
#subset(TCGA_Aneuploidy3, X1p==0& X1q==0& X2p==0& X2q==0& X3p==0& X3q==0& X4p==0& X4q==0& X5p==0& X5q==0& 
#         X6p==0& X6q==0& X7p==0& X7q==0& X8p==0& X8q==0& X9p==0& X9q==0&  X10p==0& X10q==0&  X11p==0& X11q==0&  
#         X12p==0& X12q==0&  X13q==0& X14q==0&  X15q==0 )
TCGA_Aneuploidy3$CANCER_TYPE[971]<- c("Reference")

TCGA_Aneuploidy3$CANCER_TYPE <- factor(TCGA_Aneuploidy3$CANCER_TYPE, 
                                      levels= c("Reference",  "Adrenocortical Carcinoma" ,    "Bladder Cancer" ,     "Breast Cancer",                      
                                                 "Cervical Cancer"                    , "Cholangiocarcinoma"  ,                "Colorectal Cancer" ,                 
                                                 "Endometrial Cancer"                ,  "Esophagogastric Cancer",              "Glioblastoma"       ,                
                                                  "Glioma"                          ,    "Head and Neck Cancer"  ,              "Hepatobiliary Cancer",               
                                                  "Leukemia"                          ,  "Mature B-Cell Neoplasms",             "Melanoma"   ,                        
                                                  "Miscellaneous Neuroepithelial Tumor", "Non-Seminomatous Germ Cell Tumor",    "Non-Small Cell Lung Cancer" ,
                                                  "Ocular Melanoma"                ,     "Ovarian Epithelial Tumor"  ,          "Pancreatic Cancer"  ,                
                                                  "Pheochromocytoma"              ,      "Pleural Mesothelioma"     ,           "Prostate Cancer" ,                   
                                                  "Renal Clear Cell Carcinoma"   ,       "Renal Non-Clear Cell Carcinoma"  ,    "Sarcoma"    ,                        
                                                  "Seminoma"                    ,        "Thymic Epithelial Tumor",  "Thyroid Cancer" ))# Set thyroid cancer as reference because it has low aneuploidy

LinearModelPerChrmTCGA<- data.frame()

for (i in 14:52){ # Per chromosome arm
  linear<- lm(TCGA_Aneuploidy3[,i] ~ relevel(CANCER_TYPE, ref = "Reference") + #cancer types
                
                TP53 + PIK3CA + LRP1B + KRAS + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                
                Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                
                Doubling  # Genome doubling != 0 
              
              , data = TCGA_Aneuploidy3
              )$coefficients
  LinearModelPerChrmTCGA<- rbind(LinearModelPerChrmTCGA, linear)
}
# using "thyroid cancer" as the tumor type comparison factor

colnames(LinearModelPerChrmTCGA) <- c("Intercept", 
                                      "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                      "Cholangiocarcinoma", "Colorectal Cancer", 
                                      "Endometrial Cancer", "Esophagogastric Cancer", 
                                      "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                      "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                      "Miscellaneous Neuroepithelial Tumor", 
                                      "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                      "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                      "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                      "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                      "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                      
                                      "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                                      "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                      "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                                      "IDH1", "IDH2",
                                      
                                      "Metastatic", 
                                      "Genome.doublings")
LinearModelPerChrmTCGA<- rbind(LinearModelPerChrmTCGA, colMeans(LinearModelPerChrmTCGA))
rownames(LinearModelPerChrmTCGA) <- c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                  "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                  "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean")


plot.TCGA.LM<- data.frame(t(LinearModelPerChrmTCGA))
plot.TCGA.LM$Factor<- factor(rownames(plot.TCGA.LM), level= c("Intercept", 
                                                              "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                                              "Cholangiocarcinoma", "Colorectal Cancer", 
                                                              "Endometrial Cancer", "Esophagogastric Cancer", 
                                                              "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                                              "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                                              "Miscellaneous Neuroepithelial Tumor", 
                                                              "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                                              "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                                              "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                                              "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                                              "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                                              
                                                              "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                              "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                              "IDH1", "IDH2",
                                                              "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                              "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                              "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                              
                                                              "Metastatic", "Genome.doublings"         
))

plot.TCGA.LM$Type<- c("Intercept", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
           "Mutation", "Mutation", 
           
           "Metastatic Status",
           "Genome Doubling"
           )

pdf("plot.TCGA.LM_PerChrm.pdf",height=4, width=8)

for (i in 1:39){
  Chrmx<- colnames(plot.TCGA.LM)[i]
  plot(
    ggplot(plot.TCGA.LM, aes(x=Factor, y=as.numeric(plot.TCGA.LM[,i]), fill= Type)) +
  geom_bar(stat="identity") +
  ylab(paste("Linear model coefficient:\n TCGA", Chrmx)) +
  xlab("") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()

)
}

dev.off()


ggplot(plot.TCGA.LM, aes(x=Factor, y=X7p, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 7p")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.7p.TCGA_color.pdf 


ggplot(plot.TCGA.LM, aes(x=Factor, y=X21q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 21q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.21q.TCGA_color.pdf

ggplot(plot.TCGA.LM, aes(x=Factor, y=X5p, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 5p")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.5p.TCGA_color.pdf


ggplot(plot.TCGA.LM, aes(x=Factor, y=X5q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 5q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.5q.TCGA_color.pdf


ggplot(plot.TCGA.LM, aes(x=Factor, y=X13q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 13q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.13q.TCGA_color.pdf
# 4x9

ggplot(plot.TCGA.LM, aes(x=Factor, y=X18p, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 18p")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.18p.TCGA_color.pdf
# 4x9

ggplot(plot.TCGA.LM, aes(x=Factor, y=X18q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 18q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.18q.TCGA_color.pdf
# 4x9

ggplot(plot.TCGA.LM, aes(x=Factor, y=X20q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 20q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.20q.TCGA_color.pdf
# 4x9

ggplot(plot.TCGA.LM, aes(x=Factor, y=X7q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 7q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.7q.TCGA_color.pdf

ggplot(plot.TCGA.LM, aes(x=Factor, y=X7p, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 7p")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.7p.TCGA_color.pdf

ggplot(plot.TCGA.LM, aes(x=Factor, y=X12p, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 12p")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.12p.TCGA_color.pdf

ggplot(plot.TCGA.LM, aes(x=Factor, y=X1q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 1q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.1q.TCGA_color.pdf

ggplot(plot.TCGA.LM, aes(x=Factor, y=X16q, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 16q")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.16q.TCGA_color.pdf

ggplot(plot.TCGA.LM, aes(x=Factor, y=X17p, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA 17p")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.17q.TCGA_color.pdf



# absolute mean of Intercept, Tissue type, metastasis/Primary, and Top Mutations
TissueorMutationTCGA<- c(mean(abs(LinearModelPerChrmTCGA$Intercept[1:39])), 
                         mean(colMeans(abs(LinearModelPerChrmTCGA[1:39,2:31]))), 
                         mean(colMeans(abs(LinearModelPerChrmTCGA[1:39,32:51]))), 
                         mean(abs(LinearModelPerChrmTCGA$Metastatic[1:39])), 
                         mean(abs(LinearModelPerChrmTCGA$Genome.doublings[1:39]))
)
TissueorMutationTCGA
#   intercept    tissue      mutation     pri/met     genome doubling
#   0.02362270   0.16403216  0.03826962   0.08929586  0.13750839


Mean.LM.TCGA<- data.frame(Type <- factor( c("intercept", "tissue" ,   "mutation",    "metastatic",   "genome doubling"), 
                                             levels= c("intercept", "tissue" ,   "mutation",    "metastatic",   "genome doubling")) , 
                          value<- c(0.02362270, 0.16403216, 0.03826962, 0.08929586, 0.13750839))

ggplot(Mean.LM.TCGA, aes(x=Type, y=value, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA mean of absolute effect")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.AbsMean.TCGA_color.pdf


write.csv(LinearModelPerChrmTCGA, "LinearModel.TissueMutation.PerChrmTCGA.csv")

write.csv(TCGA_Aneuploidy3, "Data.TissueMutation.PerChrmTCGA.csv")



# Heatmap of linear regression TCGA
tLinearModelPerChrmTCGA<- as.data.frame(t(LinearModelPerChrmTCGA))
tLinearModelPerChrmTCGA$Factor <- rownames(tLinearModelPerChrmTCGA)
m.tLinearModelPerChrmTCGA<- melt(tLinearModelPerChrmTCGA)
m.tLinearModelPerChrmTCGA$variable<- factor(m.tLinearModelPerChrmTCGA$variable, 
                                            levels= unique(rev(m.tLinearModelPerChrmTCGA$variable)))
m.tLinearModelPerChrmTCGA$Factor<- factor(m.tLinearModelPerChrmTCGA$Factor, ordered=TRUE, 
                                         levels= unique(m.tLinearModelPerChrmTCGA$Factor))



ggplot(m.tLinearModelPerChrmTCGA, aes(y=variable, x=Factor, fill= value))+
  geom_tile()+  
  xlab("Multivariate linear regression factor: TCGA")+
  ylab("Chromosome arm") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Coefficient") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# 10x10
# plot.heatmap.MLR.coefficient.TCGA.pdf

      #### TCGA Mutation LM ####


linear.KRAS<- lm(KRAS ~ relevel(CANCER_TYPE, ref = "Reference") + #cancer types
                   
                TP53 + PIK3CA + LRP1B  + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                  
                  X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                  X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                  X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                  X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                  X21q +X22q +
                Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                
                Doubling  # Genome doubling != 0 
              
              , data = TCGA_Aneuploidy3
  )$coefficients
linear.KRAS<- data.frame(linear.KRAS)
linear.KRAS$Factor<- rownames(linear.KRAS)
linear.KRAS$Factor <- c("Intercept", 
                                      "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                      "Cholangiocarcinoma", "Colorectal Cancer", 
                                      "Endometrial Cancer", "Esophagogastric Cancer", 
                                      "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                      "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                      "Miscellaneous Neuroepithelial Tumor", # "Non-Seminomatous Germ Cell Tumor",
                                       "Non-Small Cell Lung Cancer", 
                                      "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                      "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                      "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                      "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                     
                                      "TP53", "PIK3CA", "LRP1B", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                                      "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                      "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                        
                          "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                          "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                          "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                          "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                          "21q", "22q", 
                                      "Metastatic", 
                                      "Genome.doublings")


linear.KRAS$Factor<- factor(linear.KRAS$Factor, level= c("Intercept", 
                                                              "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                                              "Cholangiocarcinoma", "Colorectal Cancer", 
                                                              "Endometrial Cancer", "Esophagogastric Cancer", 
                                                              "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                                              "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                                              "Miscellaneous Neuroepithelial Tumor", 
                                                              "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                                              "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                                              "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                                              "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                                              "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                                              
                                                              "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                              "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                              "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                              "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                              "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                         
                                                         "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                         "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                         "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                         "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                         "21q", "22q", 
                                                              "Metastatic", "Genome.doublings"         
))

linear.KRAS$Type<- c("Intercept", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                      "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                      "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                      "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                     
                     "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                     "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                     "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                     "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                     "Chrm CN", "Chrm CN", 
                      "Metastatic Status",
                      "Genome Doubling"
)

    ggplot(linear.KRAS, aes(x=Factor, y=as.numeric(linear.KRAS), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n TCGA KRAS")) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 45)) +
      theme_classic()
    #Plot.TCGA.LM.KRAS.pdf
    
    
## EGFR
linear.EGFR<- lm(EGFR ~ relevel(CANCER_TYPE, ref = "Reference") + #cancer types
                       
                       TP53 + PIK3CA + LRP1B + KRAS + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                       FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                       ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + #EGFR +
                       
                   X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                   X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                   X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                   X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                   X21q +X22q +
                       Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                       
                       Doubling  # Genome doubling != 0 
                     
                     , data = TCGA_Aneuploidy3
    )$coefficients
    linear.EGFR<- data.frame(linear.EGFR)
    linear.EGFR$Factor<- rownames(linear.EGFR)
    linear.EGFR$Factor <- c("Intercept", 
                            "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                            "Cholangiocarcinoma", "Colorectal Cancer", 
                            "Endometrial Cancer", "Esophagogastric Cancer", 
                            "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                            "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                            "Miscellaneous Neuroepithelial Tumor", # "Non-Seminomatous Germ Cell Tumor",
                             "Non-Small Cell Lung Cancer", 
                            "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                            "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                            "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                            "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                            
                            "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                            "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                            "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", #"EGFR",
                            
                            "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                            "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                            "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                            "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                            "21q", "22q", 
                            "Metastatic", 
                            "Genome.doublings")
    
    
    linear.EGFR$Factor<- factor(linear.EGFR$Factor, level= c("Intercept", 
                                                             "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                                             "Cholangiocarcinoma", "Colorectal Cancer", 
                                                             "Endometrial Cancer", "Esophagogastric Cancer", 
                                                             "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                                             "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                                             "Miscellaneous Neuroepithelial Tumor", 
                                                             "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                                             "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                                             "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                                             "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                                             "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                                             
                                                             "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                             "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                             "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                             "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                             "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                             
                                                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                             "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                             "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                             "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                             "21q", "22q", 
                                                             "Metastatic", "Genome.doublings"         
    ))
    
    linear.EGFR$Type<- c("Intercept", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", # "Tissue Type", 
                         
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", 
                         
                         "Metastatic Status",
                         "Genome Doubling"
    )
    
    
    
    ggplot(linear.EGFR, aes(x=Factor, y=as.numeric(linear.EGFR), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n TCGA EGFR")) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 45)) +
      theme_classic()
#plot.TCGA.LM.EGFR.pdf

    
## BRAF ##
linear.BRAF<- lm(BRAF ~ relevel(CANCER_TYPE, ref = "Reference") + #cancer types
                       
                       TP53 + PIK3CA + LRP1B  + KRAS + APC + FAT4 + KMT2D + KMT2C + ARID1A +
                       FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                       ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                       
                       X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                       X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                       X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                       X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                       X21q +X22q +
                       
                       Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                       
                       Doubling  # Genome doubling != 0 
                     
                     , data = TCGA_Aneuploidy3
    )$coefficients
    linear.BRAF<- data.frame(linear.BRAF)
    linear.BRAF$Factor<- rownames(linear.BRAF)
    linear.BRAF$Factor <- c("Intercept", 
                            "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                            "Cholangiocarcinoma", "Colorectal Cancer", 
                            "Endometrial Cancer", "Esophagogastric Cancer", 
                            "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                            "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                            "Miscellaneous Neuroepithelial Tumor",  # "Non-Seminomatous Germ Cell Tumor",
                             "Non-Small Cell Lung Cancer", 
                            "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                            "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                            "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                            "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                            
                            "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "ARID1A", 
                            "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                            "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                            
                            "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                            "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                            "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                            "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                            "21q", "22q", 
                            
                            "Metastatic", 
                            "Genome.doublings")
    
    
    linear.BRAF$Factor<- factor(linear.BRAF$Factor, level= c("Intercept", 
                                                             "Adrenocortical Carcinoma", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                                             "Cholangiocarcinoma", "Colorectal Cancer", 
                                                             "Endometrial Cancer", "Esophagogastric Cancer", 
                                                             "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                                             "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                                             "Miscellaneous Neuroepithelial Tumor", 
                                                             "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                                             "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                                             "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                                             "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                                             "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                                             
                                                             "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                             "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                             "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                             "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                             "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                             
                                                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                             "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                             "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                             "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                             "21q", "22q", 
                                                             
                                                             "Metastatic", "Genome.doublings"         
    ))
    
    linear.BRAF$Type<- c("Intercept", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                         "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", #"Tissue Type", 
                         
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", 
                         
                         "Metastatic Status",
                         "Genome Doubling"
    )
    
    ggplot(linear.BRAF, aes(x=Factor, y=as.numeric(linear.BRAF), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n TCGA BRAF")) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 45)) +
      theme_classic()
# plot.TCGA.LM.BRAF.pdf
    


#### TCGA Tumor type LM ####

linear.Pancreatic <- lm(CANCER_TYPE=="Pancreatic Cancer" ~ TP53 +
                                
                                PIK3CA + LRP1B  + APC + FAT4 + KMT2D + KMT2C + KRAS + BRAF + ARID1A +
                                FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                                ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                                
                                
                                X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                                X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                                X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                                X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                                X21q +X22q +
                                Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                                
                                Doubling  # Genome doubling != 0 
                              
                              , data = TCGA_Aneuploidy3
    )$coefficients
    linear.Pancreatic<- data.frame(linear.Pancreatic)
    linear.Pancreatic$Factor<- rownames(linear.Pancreatic)
    linear.Pancreatic$Factor <- c("Intercept", 
                                    
                                    "TP53", "PIK3CA", "LRP1B", "APC", "FAT4", "KMT2D", "KMT2C", "KRAS", "BRAF", "ARID1A", 
                                    "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                    "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                                    
                                    "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                    "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                    "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                    "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                    "21q", "22q", 
                                    "Metastatic", 
                                    "Genome.doublings")
    
    
    linear.Pancreatic$Factor<- factor(linear.Pancreatic$Factor, level= c("Intercept", 
                                                                             
                                                                             "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                                             "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                                             "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                                             "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                                             "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                                             
                                                                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                                             "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                                             "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                                             "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                                             "21q", "22q", 
                                                                             "Metastatic", "Genome.doublings"         
    ))
    
    linear.Pancreatic$Type<- c("Intercept", 
                                 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                                 "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                                 "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                                 "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                                 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                                 "Chrm CN", "Chrm CN", 
                                 "Metastatic Status",
                                 "Genome Doubling"
    )
    
    ggplot(linear.Pancreatic, aes(x=Factor, y=as.numeric(linear.Pancreatic), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n TCGA Pancreatic")) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 45)) +
      theme_classic()
    # Plot.TCGA.LM.Pancreatic.pdf
    # 10x4
    
    

linear.Glioma<- lm(CANCER_TYPE=="Glioma" ~ TP53 +
                       
                       PIK3CA + LRP1B  + APC + FAT4 + KMT2D + KMT2C + KRAS + BRAF + ARID1A +
                       FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                       ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                        IDH1 + IDH2 +
                       
                       X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                       X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                       X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                       X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                       X21q +X22q +
                       Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                       
                       Doubling  # Genome doubling != 0 
                     
                     , data = TCGA_Aneuploidy3
    )$coefficients
    linear.Glioma<- data.frame(linear.Glioma)
    linear.Glioma$Factor<- rownames(linear.Glioma)
    linear.Glioma$Factor <- c("Intercept", 
                            
                            "TP53", "PIK3CA", "LRP1B", "APC", "FAT4",  "KMT2D", "KMT2C", "KRAS", "BRAF", "ARID1A", 
                            "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                            "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                            "IDH1", "IDH2",
                            
                            "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                            "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                            "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                            "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                            "21q", "22q", 
                            "Metastatic", 
                            "Genome.doublings")
    
    
    linear.Glioma$Factor<- factor(linear.Glioma$Factor, level= c("Intercept", 
                                                             
                                                             "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                             "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                             "IDH1", "IDH2",
                                                             "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                             "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                             "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                             
                                                             "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                             "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                             "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                             "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                             "21q", "22q", 
                                                             "Metastatic", "Genome.doublings"         
    ))
    
    linear.Glioma$Type<- c("Intercept", 
                         
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                         "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                         "Mutation", "Mutation", 
                         
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                         "Chrm CN", "Chrm CN", 
                         "Metastatic Status",
                         "Genome Doubling"
    )
    
    ggplot(linear.Glioma, aes(x=Factor, y=as.numeric(linear.Glioma), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n TCGA Glioma")) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 90)) +
      theme_classic()
    # Plot.TCGA.LM.Glioma.pdf
    # 10x4
    
    
    
linear.Glioblastoma <- lm(CANCER_TYPE=="Glioblastoma" ~ TP53 +
                             
                             PIK3CA + LRP1B  + APC + FAT4 + KMT2D + KMT2C + KRAS + BRAF + ARID1A +
                             FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                             ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                            IDH1 + IDH2 +
                             
                             X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                             X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                             X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                             X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                             X21q +X22q +
                             Metastatic + # is Metastatic? Primary, recurrent and NA are FALSE
                             
                             Doubling  # Genome doubling != 0 
                           
                           , data = TCGA_Aneuploidy3
    )$coefficients
    linear.Glioblastoma<- data.frame(linear.Glioblastoma)
    linear.Glioblastoma$Factor<- rownames(linear.Glioblastoma)
    linear.Glioblastoma$Factor <- c("Intercept", 
                                  
                                  "TP53", "PIK3CA", "LRP1B", "APC", "FAT4", "KMT2D", "KMT2C", "KRAS", "BRAF", "ARID1A", 
                                  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                                  "IDH1", "IDH2",
                                  
                                  "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                  "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                  "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                  "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                  "21q", "22q", 
                                  "Metastatic", 
                                  "Genome.doublings")
    
    
    linear.Glioblastoma$Factor<- factor(linear.Glioblastoma$Factor, level= c("Intercept", 
                                                                         
                                                                         "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                                         "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                                         "IDH1", "IDH2",
                                                                         "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                                         "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                                         "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                                         
                                                                         "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                                         "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                                         "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                                         "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                                         "21q", "22q", 
                                                                         "Metastatic", "Genome.doublings"         
    ))
    
    linear.Glioblastoma$Type<- c("Intercept", 
                               
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                               "Mutation", "Mutation", 
                               
                               "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                               "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                               "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                               "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                               "Chrm CN", "Chrm CN", 
                               "Metastatic Status",
                               "Genome Doubling"
    )
    
    ggplot(linear.Glioblastoma, aes(x=Factor, y=as.numeric(linear.Glioblastoma), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n TCGA Glioblastoma")) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 90)) +
      theme_classic()
    # Plot.TCGA.LM.Glioblastoma.pdf
    # 10x4


    
#### MSK ####
MSK_Aneuploidy

MSK_Mutation2<- subset(MSK_Mutation, !(Variant_Classification %in% ignoreMutations)) # only look at mutations that are deleterious to protein
MSK_Mutation2<- subset(MSK_Mutation2, Hugo_Symbol %in% genesOfFocus)


MSK_Mutation3<- data.frame(
  "TumorID" = MSK_Aneuploidy$SAMPLE_ID, 
  "TP53" =0, "PIK3CA" =0, "LRP1B" =0, "KRAS" =0, "APC" =0, 
  "FAT4" =0, "KMT2D" =0, "KMT2C" =0, "BRAF" =0, "ARID1A" =0, 
  "FAT1" =0, "PTEN" =0, "ATM" =0, "ZFHX3" =0, "CREBBP" =0, 
  
  "GRIN2A" =0, "NF1" =0, "PDE4DIP" =0, "PTPRT" =0, "TRRAP" =0, 
  "ERBB4" =0, "KMT2A" =0, "RB1" =0, "BRCA2" =0, "UBR5" =0, 
  "NOTCH1" =0, "MTOR" =0, "MED12" =0, "CTNNB1" =0, "EGFR" =0
)


for (i in 1:length(MSK_Aneuploidy$SAMPLE_ID)) {
  MutantGenes<- subset(MSK_Mutation2, Tumor_Sample_Barcode == MSK_Aneuploidy$SAMPLE_ID[i])$Hugo_Symbol
  

  if("TP53" %in% MutantGenes ){
    MSK_Mutation3$TP53[i]<- 1
  }
  if("PIK3CA" %in% MutantGenes){
    MSK_Mutation3$PIK3CA[i]<- 1
  }
  if("LRP1B" %in% MutantGenes){
    MSK_Mutation3$LRP1B[i]<- 1
  }
  if("KRAS" %in% MutantGenes){
    MSK_Mutation3$KRAS[i]<- 1
  }
  if("APC" %in% MutantGenes){
    MSK_Mutation3$APC[i]<- 1
  }
  if("FAT4" %in% MutantGenes){
    MSK_Mutation3$FAT4[i]<- 1
  }
  if("KMT2D" %in% MutantGenes){
    MSK_Mutation3$KMT2D[i]<- 1
  }
  if("KMT2C" %in% MutantGenes){
    MSK_Mutation3$KMT2C[i]<- 1
  }
  if("BRAF" %in% MutantGenes){
    MSK_Mutation3$BRAF[i]<- 1
  }
  if("ARID1A" %in% MutantGenes){
    MSK_Mutation3$ARID1A[i]<- 1
  }
  if("FAT1" %in% MutantGenes){
    MSK_Mutation3$FAT1[i]<- 1
  }
  if("PTEN" %in% MutantGenes){
    MSK_Mutation3$PTEN[i]<- 1
  }
  if("ATM" %in% MutantGenes){
    MSK_Mutation3$ATM[i]<- 1
  }
  if("ZFHX3" %in% MutantGenes){
    MSK_Mutation3$ZFHX3[i]<- 1
  }
  if("CREBBP" %in% MutantGenes){
    MSK_Mutation3$CREBBP[i]<- 1
  }
  if("GRIN2A" %in% MutantGenes){
    MSK_Mutation3$GRIN2A[i]<- 1
  }
  if("NF1" %in% MutantGenes){
    MSK_Mutation3$NF1[i]<- 1
  }
  if("PDE4DIP" %in% MutantGenes){
    MSK_Mutation3$PDE4DIP[i]<- 1
  }
  if("PTPRT" %in% MutantGenes){
    MSK_Mutation3$PTPRT[i]<- 1
  }
  if("TRRAP" %in% MutantGenes){
    MSK_Mutation3$TRRAP[i]<- 1
  }
  if("ERBB4" %in% MutantGenes){
    MSK_Mutation3$ERBB4[i]<- 1
  }
  if("KMT2A" %in% MutantGenes){
    MSK_Mutation3$KMT2A[i]<- 1
  }
  if("RB1" %in% MutantGenes){
    MSK_Mutation3$RB1[i]<- 1
  }
  if("BRCA2" %in% MutantGenes){
    MSK_Mutation3$BRCA2[i]<- 1
  }
  if("UBR5" %in% MutantGenes){
    MSK_Mutation3$UBR5[i]<- 1
  }
  if("NOTCH1" %in% MutantGenes){
    MSK_Mutation3$NOTCH1[i]<- 1
  }
  if("MTOR" %in% MutantGenes){
    MSK_Mutation3$MTOR[i]<- 1
  }
  if("MED12" %in% MutantGenes){
    MSK_Mutation3$MED12[i]<- 1
  }
  if("CTNNB1" %in% MutantGenes){
    MSK_Mutation3$CTNNB1[i]<- 1
  }
  if("EGFR" %in% MutantGenes){
    MSK_Mutation3$EGFR[i]<- 1
  }
} 


MSK_Aneuploidy2<- merge(MSK_Aneuploidy, MSK_Info[,c(3, 9, 35, 47, 50, 51)], by.x="SAMPLE_ID", by.y='Sample ID')

MSK_Aneuploidy3<- merge(MSK_Aneuploidy2, MSK_Mutation3, by.x="SAMPLE_ID", by.y="TumorID")

MSK_Aneuploidy3$Pri.Pri<- MSK_Aneuploidy3$`Sample Type` == "Primary" & MSK_Aneuploidy3$`Metastatic patient` == FALSE
MSK_Aneuploidy3$Pri.Met<- MSK_Aneuploidy3$`Sample Type` == "Primary" & MSK_Aneuploidy3$`Metastatic patient` == TRUE
MSK_Aneuploidy3$Met<- MSK_Aneuploidy3$`Sample Type` == "Metastasis" & MSK_Aneuploidy3$`Metastatic patient` == TRUE

rowSums(abs(MSK_Aneuploidy3[,3:41]), na.rm=TRUE) # find tumor with no aneuploidy. tumor #15 P-0000056-T01-IM3, bladder cancer
MSK_Aneuploidy3$`Cancer Type`[15]<- c("Reference")

MSK_Aneuploidy3$`Cancer Type`<- factor(MSK_Aneuploidy3$`Cancer Type`, 
                                       levels = sort(unique(MSK_Aneuploidy3$`Cancer Type`)))


LinearModelPerChrmMSK<- data.frame()

for (i in 3:41){
  linear<- lm(MSK_Aneuploidy3[,i] ~ relevel(MSK_Aneuploidy3$`Cancer Type`, ref = "Reference") + # P-0000056-T01-IM3 set as reference, no aneuploidy
                
                TP53 + PIK3CA + LRP1B + KRAS + APC + FAT4 + KMT2D + KMT2C + BRAF + ARID1A +
                FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR + 
                
                Met
              
              , data = MSK_Aneuploidy3)$coefficients
  LinearModelPerChrmMSK<- rbind(LinearModelPerChrmMSK, linear)
}
# using "Salivary Gland Cancer" as the tumor type comparison factor

colnames(LinearModelPerChrmMSK) <- c("Intercept", 
                                      "Anal Cancer", "Appendiceal Cancer", "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                      "Colorectal Cancer", "Endometrial Cancer", "Esophagogastric Cancer", "Neuroendocrine Tumor", 
                                      "Gastrointestinal Stromal Tumor", "Germ Cell Tumor", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                      "Melanoma", "Mesothelioma", "Non-Small Cell Lung Cancer", "Ovarian Cancer", "Pancreatic Cancer", 
                                      "Prostate Cancer", "Renal Cell Carcinoma", "Salivary Gland Cancer", 
                                     "Skin Cancer, Non-Melanoma", 
                                      "Small Bowel Cancer", "Small Cell Lung Cancer", "Soft Tissue Sarcoma", "Thyroid Cancer", "Uterine Sarcoma", 
                                      
                                       "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
                                       "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                                       "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR", 
                                     
                                     "Metastatic")

LinearModelPerChrmMSK<- rbind(LinearModelPerChrmMSK, colMeans(LinearModelPerChrmMSK))
rownames(LinearModelPerChrmMSK) <- c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                      "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                      "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean")

plot.MSK.LM<- data.frame(t(LinearModelPerChrmMSK))
plot.MSK.LM$Factor<- factor(rownames(plot.MSK.LM), level= rownames(plot.MSK.LM))
plot.MSK.LM$Type<- c("Intercept", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
           "Tissue Type", "Tissue Type", "Tissue Type", 
           
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
           
           "Metastatic status")

pdf("plot.MSK.LM_PerChrm.pdf", height= 4, width = 8)

for (i in 1:39){
  chrmX<- colnames(plot.MSK.LM)[i]
  plot(
    
ggplot(plot.MSK.LM, aes(x=Factor, y=plot.MSK.LM[,i], fill= Type))+
  geom_bar(stat="identity")+
  ylab(paste("Linear model coefficient: MSK", chrmX))+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.1q.MSK_color.pdf

)
}
dev.off()

# absolute average of Intercept, Tissue type, metastasis/Primary, and Top Mutations
TissueorMutationMSK<- c(mean(abs(LinearModelPerChrmMSK$Intercept[1:39])), 
                        mean(colMeans(abs(LinearModelPerChrmMSK[1:39,2:28]))), 
                        mean(colMeans(abs(LinearModelPerChrmMSK[1:39,29:47]))), 
                        mean(abs(LinearModelPerChrmMSK$Met[1:39]))
                        )
TissueorMutationMSK
# inter         tissue        mutation    Metastatic   
# 7.765715e-14  0.08098237    0.02362408  0.02182057



Mean.LM.MSK<- data.frame(Type <- factor( c("intercept",  "tissue" ,   "mutation",  "Metastatic"), 
                                          levels= c("intercept", "tissue" ,   "mutation",    "Metastatic")) , 
                          value<- c(7.765715e-14,    0.08098237,  0.02362408,  0.02182057))

ggplot(Mean.LM.MSK, aes(x=Type, y=value, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: MSK mean of absolute effect")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.LMcoefficient.AbsMean.MSK_color.pdf


write.csv(LinearModelPerChrmMSK, "LinearModel.TissueMutation.PerChrmMSK.csv")
write.csv(MSK_Aneuploidy3, "Aneuploid.Tissue.Mutation.PerChrm_MSK.csv")


# Heatmap of linear regression MSK
tLinearModelPerChrmMSK<- as.data.frame(t(LinearModelPerChrmMSK))
tLinearModelPerChrmMSK$Factor <- rownames(tLinearModelPerChrmMSK)
m.tLinearModelPerChrmMSK<- melt(tLinearModelPerChrmMSK)
m.tLinearModelPerChrmMSK$variable<- factor(m.tLinearModelPerChrmMSK$variable, ordered=TRUE, 
                                         levels= unique(rev(m.tLinearModelPerChrmMSK$variable)))
m.tLinearModelPerChrmMSK$Factor<- factor(m.tLinearModelPerChrmMSK$Factor, ordered=TRUE, 
                                       levels= unique(m.tLinearModelPerChrmMSK$Factor))


ggplot(m.tLinearModelPerChrmMSK, aes(y=variable, x=Factor, fill= value))+
  geom_tile()+  
  xlab("Multivariate linear regression factor: MSK")+
  ylab("Chromosome arm") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-0.6, 0.6),
                       name="Coefficient") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.heatmap.MLR.coefficient.MSK.pdf



#### MSK Tumor type LM ####

linear.Pancreatic.MSK<- lm(`Cancer Type` =="Pancreatic Cancer" ~ TP53 +
                         
                         PIK3CA + LRP1B  + APC + FAT4 + KMT2D + KMT2C + KRAS + BRAF + ARID1A +
                         FAT1 + PTEN + ATM + ZFHX3 + CREBBP + GRIN2A + NF1 + PDE4DIP + PTPRT + TRRAP +
                         ERBB4 + KMT2A + RB1 + BRCA2 + UBR5 + NOTCH1 + MTOR + MED12 + CTNNB1 + EGFR +
                         
                         X1p +X1q +X2p +X2q +X3p +X3q +X4p +X4q +X5p +X5q +
                         X6p +X6q +X7p +X7q +X8p +X8q +X9p +X9q +X10p +X10q +
                         X11p +X11q +X12p +X12q +X13q +X14q +X15q +
                         X16p +X16q +X17p +X17q +X18p +X18q +X19p +X19q +X20p +X20q +
                         X21q +X22q +
                         Met  # is metastatic tumor
                         
                         
                       
                       , data = MSK_Aneuploidy3
)$coefficients
linear.Pancreatic.MSK<- data.frame(linear.Pancreatic.MSK)
linear.Pancreatic.MSK$Factor<- rownames(linear.Pancreatic.MSK)
linear.Pancreatic.MSK$Factor <- c("Intercept", 
                              
                              "TP53", "PIK3CA", "LRP1B", "APC", "FAT4", "KMT2D", "KMT2C", "KRAS", "BRAF", "ARID1A", 
                              "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
                              "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR",
                              
                              "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                              "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                              "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                              "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                              "21q", "22q", 
                              "Metastatic")


linear.Pancreatic.MSK$Factor<- factor(linear.Pancreatic.MSK$Factor, level= c("Intercept", 
                                                                     
                                                                     "APC" ,    "ARID1A",  "ATM" ,    "BRAF",    "BRCA2", "CREBBP",  
                                                                     "CTNNB1",  "EGFR",    "ERBB4",   "FAT1",    "FAT4",    "GRIN2A" ,
                                                                     "KMT2A",   "KMT2C",   "KMT2D",   "KRAS",    "LRP1B",   "MED12",   
                                                                     "MTOR",    "NF1",     "NOTCH1",  "PDE4DIP", "PIK3CA",  "PTEN" ,  
                                                                     "PTPRT" ,  "RB1" ,    "TRRAP",   "UBR5" ,   "ZFHX3",  "TP53",  
                                                                     
                                                                     "1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q",
                                                                     "6p", "6q", "7p", "7q", "8p", "8q", "9p", "9q", "10p", "10q",
                                                                     "11p", "11q", "12p", "12q", "13q", "14q", "15q",
                                                                     "16p", "16q", "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q",
                                                                     "21q", "22q", 
                                                                     "Metastatic"       
))

linear.Pancreatic.MSK$Type<- c("Intercept", 
                           
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                           "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                           
                           "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                           "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                           "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                           "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", "Chrm CN", 
                           "Chrm CN", "Chrm CN", 
                           "Metastatic Status"
)

ggplot(linear.Pancreatic.MSK, aes(x=Factor, y=as.numeric(linear.Pancreatic.MSK), fill= Type)) +
  geom_bar(stat="identity") +
  ylab(paste("Linear model coefficient:\n MSK Pancreatic Cancer")) +
  xlab("") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# Plot.MSK.LM.Pancreatic.pdf
# 10x4


##### TCGA PAIRED samples: Primary & metastatic #####
table(table(TCGA_Sample$PATIENT_ID)) # 14 patients with 2 samples. 

# which patients? 
x<- table(TCGA_Sample$PATIENT_ID)[table(TCGA_Sample$PATIENT_ID)>1]
MultiSample_Patient<- rownames(x)
# TCGA-06-0125 TCGA-06-0171 TCGA-06-0190 TCGA-06-0210 TCGA-06-0211 TCGA-06-0221 TCGA-14-1034 TCGA-D9-A1X3 TCGA-D9-A4Z6 TCGA-ER-A19T TCGA-ER-A2NF 
# TCGA-HR-A2OG TCGA-HR-A2OH TCGA-J8-A3YH 

subset(TCGA_Sample, PATIENT_ID %in% MultiSample_Patient)
MultiSample_Sample<- subset(TCGA_Sample, PATIENT_ID %in% MultiSample_Patient)$SAMPLE_ID


MultiSampleTCGA<- subset(TCGA_Aneuploidy, Sample %in% MultiSample_Sample) 

MultiSampleTCGA<- merge(MultiSampleTCGA, TCGA_Sample, by.x='Sample', by.y = 'SAMPLE_ID')


MultiSampleTCGA_melt<- melt(MultiSampleTCGA[,c(1,14:52)]) 
MultiSampleTCGA_melt$variable <- factor(MultiSampleTCGA_melt$variable, level = unique(rev(MultiSampleTCGA_melt$variable)))

ggplot(MultiSampleTCGA_melt, aes(x= Sample, y=variable, fill= value))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Cancer Type") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.ChrmCNV_TCGA_PairedSamples.pdf


write.csv(MultiSampleTCGA, "TCGA_Patient_Multisamples_data.csv")


MultiSampleTCGA[,c(1,3,6,73,81)]
ggplot(MultiSampleTCGA, aes(x= SAMPLE_TYPE, y= as.numeric(ANEUPLOIDY_SCORE)) )+
 geom_point()


## Comparing metastatic tumors: 
table(TCGA_Sample$SAMPLE_TYPE)
table(subset(TCGA_Sample, SAMPLE_TYPE=="Metastasis")$CANCER_TYPE_DETAILED)# 367 Melanoma, 1 thyroid
table(subset(TCGA_Sample, SAMPLE_TYPE=="Recurrence")$CANCER_TYPE_DETAILED)# 7 Glioblastoma, 2 Ovarian


TCGA_AnInfo<- merge(TCGA_Aneuploidy, TCGA_Sample, by.x = "Sample", by.y = "SAMPLE_ID")

TCGA_Pri_Melanoma<- subset(TCGA_AnInfo, SAMPLE_TYPE=="Primary" & CANCER_TYPE=="Melanoma") # 77 patients
TCGA_Met_Melanoma<- subset(TCGA_AnInfo, SAMPLE_TYPE=="Metastasis" & CANCER_TYPE=="Melanoma") # 357 patients
TCGA_Pri_GlioBlastoma<- subset(TCGA_AnInfo, SAMPLE_TYPE=="Primary"& CANCER_TYPE=="Glioblastoma") # 559 patients
TCGA_Recur_GlioBlastoma<- subset(TCGA_AnInfo, SAMPLE_TYPE=="Recurrence"& CANCER_TYPE=="Glioblastoma") # 7 patients



percent_GainLoss <- function(x) {
  percent_1 <- mean(x == 1, na.rm = TRUE) * 100  # Percentage of 1s
  percent_neg1 <- mean(x == -1, na.rm = TRUE) * -100  # Percentage of -1s. values in Negative
  return(c(percent_1, percent_neg1))
}

# Apply the function to each column
percentTCGA1 <- apply(TCGA_Pri_Melanoma[,14:52], 2, percent_GainLoss)
percentTCGA2 <- apply(TCGA_Met_Melanoma[,14:52], 2, percent_GainLoss)
percentTCGA3 <- apply(TCGA_Pri_GlioBlastoma[,14:52], 2, percent_GainLoss)
percentTCGA4 <- apply(TCGA_Recur_GlioBlastoma[,14:52], 2, percent_GainLoss)


# plot melanoma primary and met
# 357 metastatic patients, 77 primary
# Convert to a data frame for easier reading and merge percent per metastatic level
pGainLoss_TCGA_mel <- as.data.frame(t(percentTCGA1))
pGainLoss_TCGA_mel<- cbind(pGainLoss_TCGA_mel, as.data.frame(t(percentTCGA2)))

# add labels for columns and rows, then plot
colnames(pGainLoss_TCGA_mel) <- c("Gain_Pri_Mel", "Loss_Pri_Mel", "Gain_Met_Mel", "Loss_Met_Mel")
pGainLoss_TCGA_mel$ChrmArm<- factor(c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                          "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                          "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"), 
                                        levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                   "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                   "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))
pGainLoss_TCGA_mel<-pGainLoss_TCGA_mel[,c(1,3,2,4,5)]

pGainLoss_TCGA_mel2<-melt(pGainLoss_TCGA_mel)

ggplot(pGainLoss_TCGA_mel2, aes(x=ChrmArm, y=value, fill=variable))+
  geom_bar(position = "dodge", stat = "identity")+
  theme_classic()+
  geom_hline(yintercept=0)+
  ylab("<- Percent loss | Percent gain ->")+
  xlab("Chromosome arm")
# Plot.TCGA.Aneuploidy.PerChrm.PriMet_Melanoma.pdf
# 11x4

## Difference in percent gain/loss, average: 
mean(pGainLoss_TCGA_mel$Gain_Met_Mel - pGainLoss_TCGA_mel$Gain_Pri_Mel) #2.00% increase in chrm aneuploidy from primary to met patient
mean(pGainLoss_TCGA_mel$Loss_Met_Mel - pGainLoss_TCGA_mel$Loss_Pri_Mel) #2.28% increase in chrm aneuploidy from primary to met patient 

colMeans(pGainLoss_TCGA_mel[,1:4])
#Gain_Pri_Mel Gain_Met_Mel Loss_Pri_Mel Loss_Met_Mel 
#   15.00194     16.99984    -18.54737    -20.82599 


#Now do the same with Glioblastoma primary and recurrence pan all samples
# 559 primary and 7 recurrence
# Convert to a data frame for easier reading and merge percent per metastatic level
pGainLoss_TCGA_Glio <- as.data.frame(t(percentTCGA3))
pGainLoss_TCGA_Glio<- cbind(pGainLoss_TCGA_Glio, as.data.frame(t(percentTCGA4)))

# add labels for columns and rows, then plot
colnames(pGainLoss_TCGA_Glio) <- c("Gain_Pri_Glio", "Loss_Pri_Glio", "Gain_Rec_Glio", "Loss_Rec_Glio")
pGainLoss_TCGA_Glio$ChrmArm<- factor(c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                      "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                      "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"), 
                                    levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                               "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                               "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))
pGainLoss_TCGA_Glio<-pGainLoss_TCGA_Glio[,c(1,3,2,4,5)]

pGainLoss_TCGA_Glio2<-melt(pGainLoss_TCGA_Glio)

ggplot(pGainLoss_TCGA_Glio2, aes(x=ChrmArm, y=value, fill=variable))+
  geom_bar(position = "dodge", stat = "identity")+
  theme_classic()+
  geom_hline(yintercept=0)+
  ylab("<- Percent loss | Percent gain ->")+
  xlab("Chromosome arm")
# Plot.TCGA.Aneuploidy.PerChrm.PriRec_Glio.pdf
# 11x4
# note: Recurance only has 7 samples! 

## Difference in percent gain/loss, average: 
mean(pGainLoss_TCGA_Glio$Gain_Rec_Glio - pGainLoss_TCGA_Glio$Gain_Pri_Glio) #1.28% DEcrease in chrm aneuploidy from primary to met patient
mean(pGainLoss_TCGA_Glio$Loss_Rec_Glio - pGainLoss_TCGA_Glio$Loss_Pri_Glio) #4.44% increase in chrm aneuploidy from primary to met patient 


colMeans(pGainLoss_TCGA_Glio[,1:4])
#Gain_Pri_Glio Gain_Rec_Glio Loss_Pri_Glio Loss_Rec_Glio 
#   10.99503       9.71917     -11.60210     -16.04396 




##### MSK samples:         metastatic vs primary #####
table(table(MSK_Info$`Patient ID`)) # No patients with multiple samples. 

table(MSK_Info$`Metastatic patient`)
21546/(4229+21546) # 84% metastatic patients 



# Ok, I'm going to split data based on metastatic level
# Primary = primary tumors from Non-Metastatic patients
# PriMetPat = Primary tumors from patients that have metastatic tumors
# Metastatic = Metastatic tumors from metastatic patients. 

# Then I will look at percent gain and loss per chromosome arm in each category. 

MSK_Aneuploid<- merge(MSK_Aneuploidy, MSK_Info, by.x="SAMPLE_ID", by.y= "Sample ID")
 
MSK_Aneuploid_Primary<- subset(MSK_Aneuploid, `Sample Type`=="Primary"  & `Metastatic patient`==FALSE) #3891 patients
MSK_Aneuploid_PriMetPat<- subset(MSK_Aneuploid, `Sample Type`=="Primary" & `Metastatic patient`==TRUE) # 11741 patients
MSK_Aneuploid_Metastatic<- subset(MSK_Aneuploid, `Sample Type`=="Metastasis"& `Metastatic patient`==TRUE) # 9805

#table(MSK_Aneuploid_Primary$`Cancer Type`)
#table(MSK_Aneuploid_PriMetPat$`Cancer Type`)
#table(MSK_Aneuploid_Metastatic$`Cancer Type`)
#  All three categories have Many cancer types. 
# there may be some tumor type specific effects, but it's not only one or two tumor types. 


percent_GainLoss <- function(x) {
  percent_1 <- mean(x == 1, na.rm = TRUE) * 100  # Percentage of 1s
  percent_neg1 <- mean(x == -1, na.rm = TRUE) * -100  # Percentage of -1s. values in Negative
  return(c(percent_1, percent_neg1))
}

# Apply the function to each column
percentages1 <- apply(MSK_Aneuploid_Primary[,3:41], 2, percent_GainLoss)
percentages2 <- apply(MSK_Aneuploid_PriMetPat[,3:41], 2, percent_GainLoss)
percentages3 <- apply(MSK_Aneuploid_Metastatic[,3:41], 2, percent_GainLoss)

# Convert to a data frame for easier reading and merge percent per metastatic level
percent_GainLoss_byMet <- as.data.frame(t(percentages1))
percent_GainLoss_byMet<- cbind(percent_GainLoss_byMet, as.data.frame(t(percentages2)))
percent_GainLoss_byMet<- cbind(percent_GainLoss_byMet, as.data.frame(t(percentages3)))
percent_GainLoss_byMet<- rbind(percent_GainLoss_byMet, colMeans(percent_GainLoss_byMet[,1:6]))
colnames(percent_GainLoss_byMet) <- c("Gain_Primary", "Loss_Primary", "Gain_PriMetPat", "Loss_PriMetPat","Gain_Metastasis", "Loss_Metastasis")
percent_GainLoss_byMet$ChrmArm<- factor(c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                          "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                          "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean"), 
                                     levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean"))
percent_GainLoss_byMet<-percent_GainLoss_byMet[,c(1,3,5,2,4,6,7)]

percent_GainLoss_byMet2<-melt(percent_GainLoss_byMet)


ggplot(percent_GainLoss_byMet2, aes(x=ChrmArm, y=value, fill=variable))+
  geom_bar(position = "dodge", stat = "identity")+
  theme_classic()+
  geom_hline(yintercept=0)+
  scale_fill_manual(values=c("indianred1", "indianred3", "indianred4", "skyblue1", "skyblue3", "skyblue4"))+ 
  ylab("<- Percent loss | Percent gain ->")+
  xlab("Chromosome arm")
# Plot.MSK.PercentAneuploidy.PerChrm.PriPri.PriMet.Met_color2.pdf
# 11x4


ggplot(percent_GainLoss_byMet2, aes(x=ChrmArm, y=abs(value), fill=variable))+
  geom_bar(position = "dodge", stat = "identity")+
  theme_classic()+
  geom_hline(yintercept=0)+
  scale_fill_manual(values=c("indianred1", "indianred3", "Red1", "skyblue1", "skyblue3", "Blue1"))+ 
  ylab("Percent gain or loss (%)")+
  xlab("Chromosome arm")
# Plot.MSK.PercentAneuploidy.PerChrm.PriPri.PriMet.Met_Abs3.pdf
# 11x4


# Plot Mean only: 
ggplot(subset(percent_GainLoss_byMet2, ChrmArm== "Mean") , aes(x=ChrmArm, y=abs(value), fill=variable))+
  geom_bar(position = "dodge", stat = "identity")+
  theme_classic()+
  geom_hline(yintercept=0)+
  scale_fill_manual(values=c("indianred1", "indianred3", "Red1", "skyblue1", "skyblue3", "Blue1"))+ 
  ylab("Percent gain or loss (%)")+
  xlab("Chromosome arm")
# Plot.MSK.PercentAneuploidy.PriPri.PriMet.Met_MeanOnly.pdf
# 5x4



# now make a flipped version on y axis: 
percent_GainLoss_byMet2$ChrmArm<- factor(c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                          "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                          "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q", "Mean"), 
                                        levels = c( "Mean",  "22q",  "21q","20q", "20p","19q","19p","18q","18p",  "17q","17p","16q", 
                                                    "16p", "15q","14q", "13q","12q", "12p", "11q", "11p", "10q","10p", "9q", "9p",
                                                    "8q", "8p", "7q", "7p","6q","6p", "5q", "5p","4q","4p","3q","3p","2q","2p","1q", "1p"))


ggplot(percent_GainLoss_byMet2, aes(x=ChrmArm, y=abs(value), fill=variable))+
  geom_bar(position = "dodge", stat = "identity")+
  theme_classic()+
  coord_flip() +
  geom_hline(yintercept=0)+
  scale_fill_manual(values=c("indianred1", "indianred3", "Red1", "skyblue1", "skyblue3", "Blue1"))+ 
  ylab("Percent gain or loss (%)")+
  xlab("Chromosome arm")
# Plot.MSK.PercentAneuploidy.PerChrm.PriPri.PriMet.Met_Abs_FlipY.pdf
# 11x4


# Chromosome gain = Red, "indianred2"
# Chromosome loss = Blue, "skyblue2"

colMeans(percent_GainLoss_byMet[,1:6])

## Difference in percent gain, per chromosome: 
percent_GainLoss_byMet$Gain_PriMetPat - percent_GainLoss_byMet$Gain_Primary 
percent_GainLoss_byMet$Gain_Metastasis - percent_GainLoss_byMet$Gain_PriMetPat
percent_GainLoss_byMet$Gain_Metastasis - percent_GainLoss_byMet$Gain_Primary

## Difference in percent gain, average: 
mean(percent_GainLoss_byMet$Gain_PriMetPat - percent_GainLoss_byMet$Gain_Primary) #2.20% increase in chrm aneuploidy from primary to primary in met patient
mean(percent_GainLoss_byMet$Gain_Metastasis - percent_GainLoss_byMet$Gain_PriMetPat) #1.76% increase in chrm aneuploidy from  primary in met patient to metastatic patient
mean(percent_GainLoss_byMet$Gain_Metastasis - percent_GainLoss_byMet$Gain_Primary) # 3.96% increase in chrm aneuploidy from primary to metastatic patient


## Difference in percent loss, per chromosome: 
percent_GainLoss_byMet$Loss_PriMetPat - percent_GainLoss_byMet$Loss_Primary 
percent_GainLoss_byMet$Loss_Metastasis - percent_GainLoss_byMet$Loss_PriMetPat
percent_GainLoss_byMet$Loss_Metastasis - percent_GainLoss_byMet$Loss_Primary

## Difference in percent gain, average: 
mean(percent_GainLoss_byMet$Loss_PriMetPat - percent_GainLoss_byMet$Loss_Primary) #2.28% increase in chrm aneuploidy from primary to primary in met patient
mean(percent_GainLoss_byMet$Loss_Metastasis - percent_GainLoss_byMet$Loss_PriMetPat) #0.71% increase in chrm aneuploidy from  primary in met patient to metastatic patient
mean(percent_GainLoss_byMet$Loss_Metastasis - percent_GainLoss_byMet$Loss_Primary) # 2.98% increase in chrm aneuploidy from primary to metastatic patient


# Percent gain or loss per chromosome tends to increase from Primary samples to primary tumor in patients with metastasis, to metastatic tumor samples. 
# With primary tumor to primary tumor in metastatic patient showing a greater increase in aneuploidy than primary tumor in metastatic patient to metastatic tumor. 

mean(MSK_Aneuploid_Primary$`Fraction Genome Altered`) #12.76
mean(MSK_Aneuploid_PriMetPat$`Fraction Genome Altered`) #17.32
mean(MSK_Aneuploid_Metastatic$`Fraction Genome Altered`) #24.73



##### Chromosome gain/loss co-occurring with other chromosomes ####
#### DepMap Chrm-Chrm Co-Occurrence ######

DepMap.MutualExclusivity.ChrmChrm<- data.frame(Chrm_arm1= as.character(), 
                                               Chrm_arm2 = as.character(), 
                                               Dataset = as.character(),
                                              
                                              NoGain.NoGain = numeric(), 
                                              Gain.Gain	= numeric(), 
                                              NoGain.Gain = numeric(), 
                                              Gain.NoGain = numeric(), 
                                              CoGain_P = numeric(), 
                                              CoGain_OddsRatio = numeric(),
                                              
                                              NoLoss.NoLoss = numeric(), 
                                              Loss.Loss	= numeric(), 
                                              NoLoss.Loss = numeric(), 
                                              Loss.NoLoss = numeric(), 
                                              CoLoss_P = numeric(), 
                                              CoLoss_OddsRatio = numeric() )   

for (Chromosome in 2:40 ){  #Per chromosome arm 1 
  for (i in 2:40){ # Per chromosome arm 2
    NoGain.NoGainx <- length(subset(Arm_Call_Scores, !Arm_Call_Scores[Chromosome]== 1 & !Arm_Call_Scores[i]==1)$X) 
    Gain.NoGainx <- length(subset(Arm_Call_Scores, Arm_Call_Scores[Chromosome]== 1 & !Arm_Call_Scores[i]==1)$X) 
    Gain.Gainx	<- length(subset(Arm_Call_Scores, Arm_Call_Scores[Chromosome]== 1 & Arm_Call_Scores[i]==1)$X) 
    NoGain.Gainx <- length(subset(Arm_Call_Scores, !Arm_Call_Scores[Chromosome]== 1 & Arm_Call_Scores[i]==1)$X) 
    CoGain_test <- fisher.test(data.frame( Same = c(Gain.Gainx, Gain.NoGainx), Different = c(NoGain.Gainx, NoGain.NoGainx) ))
    
    NoLoss.NoLossx = length(subset(Arm_Call_Scores, !Arm_Call_Scores[Chromosome]== -1 & !Arm_Call_Scores[i]==-1)$X) 
    Loss.NoLossx	= length(subset(Arm_Call_Scores, Arm_Call_Scores[Chromosome]== -1 & !Arm_Call_Scores[i]==-1)$X) 
    NoLoss.Lossx = length(subset(Arm_Call_Scores, !Arm_Call_Scores[Chromosome]== -1 & Arm_Call_Scores[i]==-1)$X) 
    Loss.Lossx = length(subset(Arm_Call_Scores, Arm_Call_Scores[Chromosome]== -1 & Arm_Call_Scores[i]==-1)$X) 
    CoLoss_test <- fisher.test(data.frame( Same = c(Loss.Lossx, Loss.NoLossx), Different = c(NoLoss.Lossx, NoLoss.NoLossx)))
    
    DepMap.MutualExclusivity.ChrmChrm<- rbind(DepMap.MutualExclusivity.ChrmChrm, 
                                             data.frame(Chrm_arm1= colnames(Arm_Call_Scores)[Chromosome], 
                                                        Chrm_arm2 = colnames(Arm_Call_Scores)[i],
                                                        Dataset = "DepMap",
                                                        
                                                        NoGain.NoGain = NoGain.NoGainx,
                                                        Gain.NoGain = Gain.NoGainx, 
                                                        NoGain.Gain = NoGain.Gainx,  
                                                        Gain.Gain	= Gain.Gainx, 
                                                        CoGain_P = CoGain_test$p.value, 
                                                        CoGain_OddsRatio = CoGain_test$estimate,
                                                        
                                                        NoLoss.NoLoss = NoLoss.NoLossx, 
                                                        Loss.NoLoss = Loss.NoLossx, 
                                                        NoLoss.Type = NoLoss.Lossx, 
                                                        Loss.Type	= Loss.Lossx,
                                                        CoLoss_P = CoLoss_test$p.value, 
                                                        CoLoss_OddsRatio = CoLoss_test$estimate ) )
    
  }
}


head(DepMap.MutualExclusivity.ChrmChrm)
DepMap.MutualExclusivity.ChrmChrm$CoGain_OddsRatio<- log2(DepMap.MutualExclusivity.ChrmChrm$CoGain_OddsRatio)
DepMap.MutualExclusivity.ChrmChrm$CoLoss_OddsRatio<- log2(DepMap.MutualExclusivity.ChrmChrm$CoLoss_OddsRatio)

DepMap.MutualExclusivity.ChrmChrm$Chrm_arm1<- sub('.', '', DepMap.MutualExclusivity.ChrmChrm$Chrm_arm1) # turn arm label from "x1q" into "1q"
DepMap.MutualExclusivity.ChrmChrm$Chrm_arm1<- factor(DepMap.MutualExclusivity.ChrmChrm$Chrm_arm1, 
                                                     levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                                "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                                "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))
DepMap.MutualExclusivity.ChrmChrm$Chrm_arm2<- sub('.', '', DepMap.MutualExclusivity.ChrmChrm$Chrm_arm2) # turn arm label from "x1q" into "1q"
DepMap.MutualExclusivity.ChrmChrm$Chrm_arm2<- factor(DepMap.MutualExclusivity.ChrmChrm$Chrm_arm2, 
                                                     levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                                "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                                "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))

ggplot(DepMap.MutualExclusivity.ChrmChrm, aes(y=Chrm_arm1, x=Chrm_arm2, fill = CoGain_OddsRatio))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Chromosome arm") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-5, 5),
                       name="Co-occurance\nArm Gain") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CoOccurance.ChrmChrm_Gain_lim5.pdf
# 11x10


ggplot(DepMap.MutualExclusivity.ChrmChrm, aes(y=Chrm_arm1, x=Chrm_arm2, fill = CoLoss_OddsRatio))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Chromosome arm") +
  scale_fill_gradient2(low="Red", mid="white", high="Blue", midpoint=0,  limits=c(-5, 5),
                       name="Co-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.DepMap.CoOccurance.ChrmChrm_Loss_lim5.pdf
# 11x10

# write.csv(DepMap.MutualExclusivity.ChrmChrm, "DepMap.MutualExclusivity.ChrmChrm.csv")




#### TCGA   Chrm-Chrm Co-Occurrence ######

TCGA.MutualExclusivity.ChrmChrm<- data.frame(Chrm_arm1= as.character(), 
                                               Chrm_arm2 = as.character(), 
                                               Dataset = as.character(),
                                               
                                               NoGain.NoGain = numeric(), 
                                               Gain.Gain	= numeric(), 
                                               NoGain.Gain = numeric(), 
                                               Gain.NoGain = numeric(), 
                                               CoGain_P = numeric(), 
                                               CoGain_OddsRatio = numeric(),
                                               
                                               NoLoss.NoLoss = numeric(), 
                                               Loss.Loss	= numeric(), 
                                               NoLoss.Loss = numeric(), 
                                               Loss.NoLoss = numeric(), 
                                               CoLoss_P = numeric(), 
                                               CoLoss_OddsRatio = numeric() )   

for (Chromosome in 14:52 ){  #Per chromosome arm 1 
  for (i in 14:52){ # Per chromosome arm 2
    NoGain.NoGainx <- length(subset(TCGA_Aneuploidy, !TCGA_Aneuploidy[Chromosome]== 1 & !TCGA_Aneuploidy[i]==1)$Sample) 
    Gain.NoGainx <- length(subset(TCGA_Aneuploidy, TCGA_Aneuploidy[Chromosome]== 1 & !TCGA_Aneuploidy[i]==1)$Sample) 
    Gain.Gainx	<- length(subset(TCGA_Aneuploidy, TCGA_Aneuploidy[Chromosome]== 1 & TCGA_Aneuploidy[i]==1)$Sample) 
    NoGain.Gainx <- length(subset(TCGA_Aneuploidy, !TCGA_Aneuploidy[Chromosome]== 1 & TCGA_Aneuploidy[i]==1)$Sample) 
    CoGain_test <- fisher.test(data.frame( Same = c(Gain.Gainx, Gain.NoGainx), Different = c(NoGain.Gainx, NoGain.NoGainx) ))
    
    NoLoss.NoLossx = length(subset(TCGA_Aneuploidy, !TCGA_Aneuploidy[Chromosome]== -1 & !TCGA_Aneuploidy[i]==-1)$Sample) 
    Loss.NoLossx	= length(subset(TCGA_Aneuploidy, TCGA_Aneuploidy[Chromosome]== -1 & !TCGA_Aneuploidy[i]==-1)$Sample) 
    NoLoss.Lossx = length(subset(TCGA_Aneuploidy, !TCGA_Aneuploidy[Chromosome]== -1 & TCGA_Aneuploidy[i]==-1)$Sample) 
    Loss.Lossx = length(subset(TCGA_Aneuploidy, TCGA_Aneuploidy[Chromosome]== -1 & TCGA_Aneuploidy[i]==-1)$Sample) 
    CoLoss_test <- fisher.test(data.frame( Same = c(Loss.Lossx, Loss.NoLossx), Different = c(NoLoss.Lossx, NoLoss.NoLossx)))
    
    TCGA.MutualExclusivity.ChrmChrm<- rbind(TCGA.MutualExclusivity.ChrmChrm, 
                                              data.frame(Chrm_arm1= colnames(TCGA_Aneuploidy)[Chromosome], 
                                                         Chrm_arm2 = colnames(TCGA_Aneuploidy)[i],
                                                         Dataset = "TCGA",
                                                         
                                                         NoGain.NoGain = NoGain.NoGainx,
                                                         Gain.NoGain = Gain.NoGainx, 
                                                         NoGain.Gain = NoGain.Gainx,  
                                                         Gain.Gain	= Gain.Gainx, 
                                                         CoGain_P = CoGain_test$p.value, 
                                                         CoGain_OddsRatio = CoGain_test$estimate,
                                                         
                                                         NoLoss.NoLoss = NoLoss.NoLossx, 
                                                         Loss.NoLoss = Loss.NoLossx, 
                                                         NoLoss.Type = NoLoss.Lossx, 
                                                         Loss.Type	= Loss.Lossx,
                                                         CoLoss_P = CoLoss_test$p.value, 
                                                         CoLoss_OddsRatio = CoLoss_test$estimate ) )
    
  }
}


head(TCGA.MutualExclusivity.ChrmChrm)
TCGA.MutualExclusivity.ChrmChrm$CoGain_OddsRatio<- log2(TCGA.MutualExclusivity.ChrmChrm$CoGain_OddsRatio)
TCGA.MutualExclusivity.ChrmChrm$CoLoss_OddsRatio<- log2(TCGA.MutualExclusivity.ChrmChrm$CoLoss_OddsRatio)

TCGA.MutualExclusivity.ChrmChrm$Chrm_arm1<- sub('.', '', TCGA.MutualExclusivity.ChrmChrm$Chrm_arm1) # turn arm label from "x1q" into "1q"
TCGA.MutualExclusivity.ChrmChrm$Chrm_arm1<- factor(TCGA.MutualExclusivity.ChrmChrm$Chrm_arm1, 
                                                   levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                              "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                              "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))

TCGA.MutualExclusivity.ChrmChrm$Chrm_arm2<- sub('.', '', TCGA.MutualExclusivity.ChrmChrm$Chrm_arm2) # turn arm label from "x1q" into "1q"
TCGA.MutualExclusivity.ChrmChrm$Chrm_arm2<- factor(TCGA.MutualExclusivity.ChrmChrm$Chrm_arm2, 
                                                   levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                              "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                              "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))



ggplot(TCGA.MutualExclusivity.ChrmChrm, aes(y=Chrm_arm1, x=Chrm_arm2, fill = CoGain_OddsRatio))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Chromosome arm") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,   limits=c(-4, 8),
                       name="TCGA\nCo-occurance\nArm Gain") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TCGA.CoOccurance.ChrmChrm_Gain_lim5.pdf
# 10x10




ggplot(TCGA.MutualExclusivity.ChrmChrm, aes(y=Chrm_arm1, x=Chrm_arm2, fill = CoLoss_OddsRatio))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Chromosome arm") +
  scale_fill_gradient2(low="Red", mid="white", high="Blue", midpoint=0,  limits=c(-4, 8),
                       name="TCGA\nCo-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.TCGA.CoOccurance.ChrmChrm_Loss_lim5.pdf
# 11x10


# write.csv(TCGA.MutualExclusivity.ChrmChrm, "TCGA.MutualExclusivity.ChrmChrm.csv")




#### MSK    Chrm-Chrm Co-Occurrence ######

MSK.MutualExclusivity.ChrmChrm<- data.frame(Chrm_arm1= as.character(), 
                                               Chrm_arm2 = as.character(), 
                                               Dataset = as.character(),
                                               
                                               NoGain.NoGain = numeric(), 
                                               Gain.Gain	= numeric(), 
                                               NoGain.Gain = numeric(), 
                                               Gain.NoGain = numeric(), 
                                               CoGain_P = numeric(), 
                                               CoGain_OddsRatio = numeric(),
                                               
                                               NoLoss.NoLoss = numeric(), 
                                               Loss.Loss	= numeric(), 
                                               NoLoss.Loss = numeric(), 
                                               Loss.NoLoss = numeric(), 
                                               CoLoss_P = numeric(), 
                                               CoLoss_OddsRatio = numeric() )   

for (Chromosome in 3:41 ){  #Per chromosome arm 1 
  for (i in 3:41){ # Per chromosome arm 2
    NoGain.NoGainx <- length(subset(MSK_Aneuploidy, !MSK_Aneuploidy[Chromosome]== 1 & !MSK_Aneuploidy[i]==1)$SAMPLE_ID) 
    Gain.NoGainx <- length(subset(MSK_Aneuploidy, MSK_Aneuploidy[Chromosome]== 1 & !MSK_Aneuploidy[i]==1)$SAMPLE_ID) 
    Gain.Gainx	<- length(subset(MSK_Aneuploidy, MSK_Aneuploidy[Chromosome]== 1 & MSK_Aneuploidy[i]==1)$SAMPLE_ID) 
    NoGain.Gainx <- length(subset(MSK_Aneuploidy, !MSK_Aneuploidy[Chromosome]== 1 & MSK_Aneuploidy[i]==1)$SAMPLE_ID) 
    CoGain_test <- fisher.test(data.frame( Chrm1 = c(Gain.Gainx, Gain.NoGainx), Chrm1NoGain = c(NoGain.Gainx, NoGain.NoGainx) ))
    
    NoLoss.NoLossx = length(subset(MSK_Aneuploidy, !MSK_Aneuploidy[Chromosome]== -1 & !MSK_Aneuploidy[i]==-1)$SAMPLE_ID) 
    Loss.NoLossx	= length(subset(MSK_Aneuploidy, MSK_Aneuploidy[Chromosome]== -1 & !MSK_Aneuploidy[i]==-1)$SAMPLE_ID) 
    NoLoss.Lossx = length(subset(MSK_Aneuploidy, !MSK_Aneuploidy[Chromosome]== -1 & MSK_Aneuploidy[i]==-1)$SAMPLE_ID) 
    Loss.Lossx = length(subset(MSK_Aneuploidy, MSK_Aneuploidy[Chromosome]== -1 & MSK_Aneuploidy[i]==-1)$SAMPLE_ID) 
    CoLoss_test <- fisher.test(data.frame( Chrm1 = c(Loss.Lossx, Loss.NoLossx), Chrm1NoLoss = c(NoLoss.Lossx, NoLoss.NoLossx)))
    
    MSK.MutualExclusivity.ChrmChrm<- rbind(MSK.MutualExclusivity.ChrmChrm, 
                                              data.frame(Chrm_arm1= colnames(MSK_Aneuploidy)[Chromosome], 
                                                         Chrm_arm2 = colnames(MSK_Aneuploidy)[i],
                                                         Dataset = "MSK",
                                                         
                                                         NoGain.NoGain = NoGain.NoGainx,
                                                         Gain.NoGain = Gain.NoGainx, 
                                                         NoGain.Gain = NoGain.Gainx,  
                                                         Gain.Gain	= Gain.Gainx, 
                                                         CoGain_P = CoGain_test$p.value, 
                                                         CoGain_OddsRatio = CoGain_test$estimate,
                                                         
                                                         NoLoss.NoLoss = NoLoss.NoLossx, 
                                                         Loss.NoLoss = Loss.NoLossx, 
                                                         NoLoss.Type = NoLoss.Lossx, 
                                                         Loss.Type	= Loss.Lossx,
                                                         CoLoss_P = CoLoss_test$p.value, 
                                                         CoLoss_OddsRatio = CoLoss_test$estimate ) )
    
  }
}


head(MSK.MutualExclusivity.ChrmChrm)
MSK.MutualExclusivity.ChrmChrm$CoGain_OddsRatio<- log2(MSK.MutualExclusivity.ChrmChrm$CoGain_OddsRatio)
MSK.MutualExclusivity.ChrmChrm$CoLoss_OddsRatio<- log2(MSK.MutualExclusivity.ChrmChrm$CoLoss_OddsRatio)

MSK.MutualExclusivity.ChrmChrm$Chrm_arm1<- sub('.', '', MSK.MutualExclusivity.ChrmChrm$Chrm_arm1) # turn arm label from "x1q" into "1q"
MSK.MutualExclusivity.ChrmChrm$Chrm_arm1<- factor(MSK.MutualExclusivity.ChrmChrm$Chrm_arm1, 
                                                  levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))

MSK.MutualExclusivity.ChrmChrm$Chrm_arm2<- sub('.', '', MSK.MutualExclusivity.ChrmChrm$Chrm_arm2) # turn arm label from "x1q" into "1q"
MSK.MutualExclusivity.ChrmChrm$Chrm_arm2<- factor(MSK.MutualExclusivity.ChrmChrm$Chrm_arm2, 
                                                  levels = c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q",  "5p", "5q",  "6p", "6q", "7p", "7q", 
                                                             "8p", "8q",  "9p", "9q",   "10p", "10q", "11p", "11q", "12p", "12q",  "13q", "14q", "15q", 
                                                             "16p", "16q",  "17p", "17q", "18p", "18q", "19p", "19q", "20p", "20q", "21q", "22q"))


ggplot(MSK.MutualExclusivity.ChrmChrm, aes(y=Chrm_arm1, x=Chrm_arm2, fill = CoGain_OddsRatio))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Chromosome arm") +
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0,  limits=c(-4, 9),
                       name="MSK\nCo-occurance\nArm Gain") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CoOccurance.ChrmChrm_Gain_lim5.pdf
# 10x10


ggplot(MSK.MutualExclusivity.ChrmChrm, aes(y=Chrm_arm1, x=Chrm_arm2, fill = CoLoss_OddsRatio))+
  geom_tile()+
  ylab("Chromosome arm")+
  xlab("Chromosome arm") +
  scale_fill_gradient2(low="Red", mid="white", high="Blue", midpoint=0,  limits=c(-4, 9),
                       name="MSK\nCo-occurance\nArm Loss") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.MSK.CoOccurance.ChrmChrm_Loss_lim5.pdf
# 11x10


#write.csv(MSK.MutualExclusivity.ChrmChrm, "MSK.MutualExclusivity.ChrmChrm.csv")



##### Chromosome p-q arm splitting: Whole chromosome aneuploidy vs p-q split  #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between DepMap and TCGA

# DepMap chromosome arm data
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
  Chrm19 = paste0(Arm_Call_Scores$X19p, Arm_Call_Scores$X19q),
  Chrm20 = paste0(Arm_Call_Scores$X20p, Arm_Call_Scores$X20q)
)

Arm.split.DepMap<- data.frame( 
  Type = c("Split.DepMap", "CoAneuploid.DepMap", "Not.Aneuploid"), 
  Chrm1 = c(length(which(MergeChrmDepMap$Chrm1 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm1 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm1 %in% c("00"))) ), 
  Chrm2 = c(length(which(MergeChrmDepMap$Chrm2 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm2 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm2 %in% c("00"))) ), 
  Chrm3 = c(length(which(MergeChrmDepMap$Chrm3 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm3 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm3 %in% c("00"))) ), 
  Chrm4 = c(length(which(MergeChrmDepMap$Chrm4 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm4 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm4 %in% c("00"))) ), 
  Chrm5 = c(length(which(MergeChrmDepMap$Chrm5 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm5 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm5 %in% c("00"))) ), 
  Chrm6 = c(length(which(MergeChrmDepMap$Chrm6 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm6 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm6 %in% c("00"))) ), 
  Chrm7 = c(length(which(MergeChrmDepMap$Chrm7 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm7 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm7 %in% c("00"))) ), 
  Chrm8 = c(length(which(MergeChrmDepMap$Chrm8 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm8 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm8 %in% c("00"))) ), 
  Chrm9 = c(length(which(MergeChrmDepMap$Chrm9 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm9 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm9 %in% c("00"))) ), 
  Chrm10 = c(length(which(MergeChrmDepMap$Chrm10 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm10 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm10 %in% c("00"))) ), 
  Chrm11 = c(length(which(MergeChrmDepMap$Chrm11 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm11 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm11 %in% c("00"))) ), 
  Chrm12 = c(length(which(MergeChrmDepMap$Chrm12 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm12 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm12 %in% c("00"))) ), 
  Chrm16 = c(length(which(MergeChrmDepMap$Chrm16 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm16 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm16 %in% c("00"))) ), 
  Chrm17 = c(length(which(MergeChrmDepMap$Chrm17 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm17 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm17 %in% c("00"))) ), 
  Chrm18 = c(length(which(MergeChrmDepMap$Chrm18 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm18 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm18 %in% c("00"))) ), 
  Chrm19 = c(length(which(MergeChrmDepMap$Chrm19 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm19 %in% c("-1-1", "11"))), 
            length(which(MergeChrmDepMap$Chrm19 %in% c("00"))) ), 
  Chrm20 = c(length(which(MergeChrmDepMap$Chrm20 %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
             length(which(MergeChrmDepMap$Chrm20 %in% c("-1-1", "11"))), 
             length(which(MergeChrmDepMap$Chrm20 %in% c("00"))) )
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
  Chrm19 = paste0(TCGA_Aneuploidy$X19p, TCGA_Aneuploidy$X19q),
  Chrm20 = paste0(TCGA_Aneuploidy$X20p, TCGA_Aneuploidy$X20q)
  
)

Arm.split.TCGA<- data.frame( 
  Type = c("Split.TCGA", "CoAneuploid.TCGA", "Not.Aneuploid"), 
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
  Type = c("Split.MSK", "CoAneuploid.MSK", "Not.Aneuploid"), 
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




# Compare DepMap to TCGA arm arm separation rates: 
Arm.Split.Merge<- rbind(Arm.split.TCGA, Arm.split.DepMap)


# Now make ChiSquare.Chrm where we have chromosome, percent of aneuploid chromosomes that are split (arms have different ploidy)
# per dataset, and the chi-squared test to see if rate of chromosome arm separation is significantly different
# Chi squared test p-value is bonferroni corrected. 
# In this test I am only looking at cells that have an aneupoid chromosome 1 or chrm 1 arm. 
ChiSquare.Chrm<- data.frame(Chrm = c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20), 
                            DepMap.Split = NA, # number of split chromosomes divided by number of coAneuploid
                            MSK.Split = NA, 
                            TCGA.Split = NA, 
                            ChiSquared.TCGA.P = NA, 
                            ChiSquared.MSK.P = NA)  
for (i in 2:18){
  ChiTest<- chisq.test(data.frame(Arm.split.TCGA[1:2,i], Arm.split.DepMap[1:2,i])) 
  ChiTest2 <- chisq.test(data.frame(Arm.split.MSK[1:2,i], Arm.split.DepMap[1:2,i])) 
  ChiSquare.Chrm$MSK.Split[i-1]<- 100*(Arm.split.MSK[1,i]/sum(Arm.split.MSK[1:2,i]))
  ChiSquare.Chrm$TCGA.Split[i-1]<- 100*(Arm.split.TCGA[1,i]/sum(Arm.split.TCGA[1:2,i]))
  ChiSquare.Chrm$DepMap.Split[i-1]<- 100*(Arm.split.DepMap[1,i]/sum(Arm.split.DepMap[1:2,i]))
  ChiSquare.Chrm$ChiSquared.TCGA.P[i-1]<- ChiTest$p.value*17 
  ChiSquare.Chrm$ChiSquared.MSK.P[i-1]<- ChiTest2$p.value*17 # Bonferroni correction to chi squared test
}

ChiSquare.Chrm
ChiSquare.Chrm$DepMap.More.armseparationTCGA<- ChiSquare.Chrm$DepMap.Split > ChiSquare.Chrm$TCGA.Split
ChiSquare.Chrm$DepMap.More.armseparationMSK<- ChiSquare.Chrm$DepMap.Split > ChiSquare.Chrm$MSK.Split

# Where Chrm = chromosome number, looking only at autosomal chromosomes with substantial p and q arms. 
# DepMap.Split percent of chromosomes in DepMap that have different p and q chromosome arm numbers 
# TCGA.Split percent of chromosomes in TCGA that have different p and q chromosome arm numbers
# ChiSquared.P chi-squared p-value testing difference in number of chromosomes split vs cis-aneuploid. Bonferroni corrected.

# Depmap & TCGA
ChiSquare.Chrm[,c(1,2,4,5,7)]
#Chrm DepMap.Split TCGA.Split ChiSquared.TCGA.P DepMap.More.arm separationTCGA
#1     1     79.14894   81.59449      3.903641e+00            FALSE
#2     2     64.77612   37.77633      4.024002e-18                      TRUE
#3     3     80.75472   64.66249      1.259059e-11                      TRUE
#4     4     42.30019   31.32716      3.089717e-05                      TRUE
#5     5     76.57480   60.96552      3.976207e-10                      TRUE
#6     6     62.82051   56.27284      1.707770e-01            TRUE
#7     7     54.43686   28.52674      2.566878e-33                      TRUE
#8     8     73.25770   67.66998      1.110722e-01            TRUE
#9     9     57.81818   41.89189      8.242081e-11                      TRUE
#10   10     54.20000   33.42786      1.645107e-17                      TRUE
#11   11     67.57322   42.86353      2.536780e-21                      TRUE
#12   12     66.74419   42.81831      2.555455e-18                      TRUE
#13   16     57.52809   53.90495      2.842484e+00            TRUE
#14   17     77.49077   59.24440      2.013100e-14                      TRUE
#15   18     53.00172   33.50110      6.466014e-18                      TRUE
#16   19     64.46809   46.06470      1.441705e-11                      TRUE
#17   20     51.87970   29.76850      3.890100e-22                      TRUE

# For 12 of the 17 autosomal chromosomes with two chromosome arms, 
# DepMap (cell line) data has a significantly greater rate of chromosome arm separation than TCGA (tumor tissue).  
# Chi squared p-value is Bonferroni corrected. The other 4 chromosomes are not significant. 
# the only chromosome where Depmap is less likely to split it's chromosome is 1q. 
# Knowing that 1q is selected for in TP53-WT tumors, we split the data by TP53 mutation status and found... (see next section) 


# Depmap Vs MSK
ChiSquare.Chrm[,c(1,2,3,6,8)]
#    Chrm DepMap.Split MSK.Split  ChiSquared.MSK.P        DepMap.More.arm separationMSK
#1     1     79.14894  88.41867     1.041784e-07                    FALSE ***
#2     2     64.77612  58.61958     5.776830e-01              TRUE
#3     3     80.75472  72.76822     1.585611e-03                     TRUE
#4     4     42.30019  44.46733     6.281922e+00             FALSE
#5     5     76.57480  73.23420     1.910726e+00              TRUE
#6     6     62.82051  74.67050     4.645302e-07                    FALSE ***
#7     7     54.43686  47.50583     2.575974e-02             TRUE
#8     8     73.25770  75.34202     4.521974e+00            FALSE
#9     9     57.81818  40.89075     3.242467e-13                     TRUE
#10   10     54.20000  49.78920     1.134261e+00            TRUE
#11   11     67.57322  58.32944     1.989962e-03                     TRUE
#12   12     66.74419  64.76390     7.488140e+00              TRUE
#13   16     57.52809  55.80655     8.684956e+00              TRUE
#14   17     77.49077  72.93401     4.095109e-01              TRUE
#15   18     53.00172  22.78003     2.191169e-57                     TRUE
#16   19     64.46809  51.16965     8.192193e-07                     TRUE
#17   20     51.87970  33.02426     3.641221e-17                     TRUE

# MSK Chromosome 1 and chrm 6 are more likely to be split than DepMap


ChiSquare.Chrm.Melt<-melt(ChiSquare.Chrm[,c(1,2,4)], id.vars="Chrm")
ggplot(ChiSquare.Chrm.Melt, aes(x=as.factor(Chrm), y=value, fill= variable))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=25)+
  geom_hline(yintercept=50)+
  geom_hline(yintercept=75)+
  geom_hline(yintercept=100)+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("#F8766D", "#619CFF"))+
  xlab("Chromosome")+
  ylab("Aneuploid chromosome\narm arm separation (%)")+
  theme_classic()
# plot.Freq.ChrmSplit.DepMap.TCGA.pdf
# 6x4

ChiSquare.Chrm.Melt<-melt(ChiSquare.Chrm[,1:3], id.vars="Chrm")
ggplot(ChiSquare.Chrm.Melt, aes(x=as.factor(Chrm), y=value, fill= variable))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=25)+
  geom_hline(yintercept=50)+
  geom_hline(yintercept=75)+
  geom_hline(yintercept=100)+
  scale_fill_manual(values=c("#F8766D", "#00BA38"))+
  geom_col(position = "dodge")+
  xlab("Chromosome")+
  ylab("Aneuploid chromosome\narm arm separation (%)")+
  theme_classic()
# plot.Freq.ChrmSplit.DepMap.MSK.pdf
# 6x4



Chrm.D.M.T.Melt<-melt(ChiSquare.Chrm[,c(1,2,3,4)], id.vars="Chrm")
ggplot(Chrm.D.M.T.Melt, aes(x=as.factor(Chrm), y=value, fill= variable))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=25)+
  geom_hline(yintercept=50)+
  geom_hline(yintercept=75)+
  geom_hline(yintercept=100)+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("#F8766D","#00BA38", "#619CFF"))+
  xlab("Chromosome")+
  ylab("Aneuploid chromosome\narm arm separation (%)")+
  theme_classic()
# plot.Freq.ChrmSplit.DepMap.TCGA_color2.pdf
# 8x4




# TCGA only: 
Chrm.T.Melt<-melt(ChiSquare.Chrm[,c(1,4)], id.vars="Chrm")
ggplot(Chrm.T.Melt, aes(x=as.factor(Chrm), y=value, fill= variable))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=25)+
  geom_hline(yintercept=50)+
  geom_hline(yintercept=75)+
  geom_hline(yintercept=100)+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("grey30"))+
  xlab("Chromosome")+
  ylab("Aneuploid chromosome\narm arm separation (%)")+
  theme_classic()
# plot.Freq.ChrmSplit.perArm.TCGA.pdf
# 8x4


# Looking at chromosomes that have at least one aneuploid arm: 
#Depmap arm arm separation: 
sum(Arm.split.DepMap[1, 2:18]) #split aneuploid
sum(Arm.split.DepMap[2, 2:18]) # all aneuploid chromosomes
5451/(5451+3106)    #63.7%       14.7 percent points more arm separation than TCGA, 4.8 percent points more split than MSK

#MSK arm arm separation: 
sum(Arm.split.MSK[1, 2:18]) # split aneuploid
sum(Arm.split.MSK[2, 2:18]) # whole chrm aneuploid
56932/(56932+41437) #57.9% 


#TCGA arm arm separation: 
sum(Arm.split.TCGA[1, 2:18]) #split aneuploid
sum(Arm.split.TCGA[2, 2:18]) # whole chrm aneuploid
22753/(22753+24253) #48.4% 



SplitChrm_All<- data.frame(Dataset= c("DepMap", "MSK", "TCGA"), 
                           Split = c(100*5451/(5451+3106), 100*56932/(56932+41437), 100*22753/(22753+24253)))

ggplot(SplitChrm_All, aes(x=as.factor(Dataset), y=Split, fill= Dataset))+
  geom_hline(yintercept=0)+
  geom_hline(yintercept=20)+
  geom_hline(yintercept=40)+
  geom_hline(yintercept=60)+
  geom_col(position = "dodge")+
  scale_fill_manual(values=c("#F8766D","#00BA38", "#619CFF"))+
  xlab("Dataset")+
  ylab("Aneuploid chromosome\narm separation (%)")+
  theme_classic()
# plot.ChrmSplit.DepMap.TCGA.MSK_color2.pdf
# 5x4



# is difference in percent chromosome arm separation significant? 
# chi-squared test: 

# Is percent split different between DepMap and TCGA?
x<- chisq.test(data.frame(
  Split = c(sum(Arm.split.DepMap[1, 2:18]), sum(Arm.split.TCGA[1, 2:18])),  # number that are split
  Whole.Aneuploid = c(sum(Arm.split.DepMap[2, 2:18]), sum(Arm.split.TCGA[2, 2:18])) )) # number that are not split
x$p.value # 2.7e-149

# Is percent split different between DepMap and TCGA? TP53 WT
x<- chisq.test(data.frame(
  Split = c(sum(Arm.split.DepMap.TP53WT[1, 2:18]), sum(Arm.split.TCGA.TP53WT[1, 2:18])),  # number that are split
  Whole.Aneuploid = c(sum(Arm.split.DepMap.TP53WT[2, 2:18]), sum(Arm.split.TCGA.TP53WT[2, 2:18])) )) # number that are not split
x$p.value  # 4.9e-53

# Is percent split different between DepMap and TCGA? TP53 Mut
x<- chisq.test(data.frame(
  Split = c(sum(Arm.split.DepMap.TP53Mut[1, 2:18]), sum(Arm.split.TCGA.TP53Mut[1, 2:18])),  # number that are split
  Whole.Aneuploid = c(sum(Arm.split.DepMap.TP53Mut[2, 2:18]), sum(Arm.split.TCGA.TP53Mut[2, 2:18])) )) # number that are not split
x$p.value  # 4.9e-49



# Is percent split different between DepMap and MSK?
x<- chisq.test(data.frame(
  Split = c(sum(Arm.split.DepMap[1, 2:18]), sum(Arm.split.MSK[1, 2:18])),  # number that are split
  Whole.Aneuploid = c(sum(Arm.split.DepMap[2, 2:18]), sum(Arm.split.MSK[2, 2:18])) )) # number that are not split
x$p.value  #1.1e-25

# Is percent split different between DepMap and MSK? TP53 WT
x<- chisq.test(data.frame(
  Split = c(sum(Arm.split.DepMap.TP53WT[1, 2:18]), sum(Arm.split.MSK.TP53WT[1, 2:18])),  # number that are split
  Whole.Aneuploid = c(sum(Arm.split.DepMap.TP53WT[2, 2:18]), sum(Arm.split.MSK.TP53WT[2, 2:18])) )) # number that are not split
x$p.value # 2.8e-09

# Is percent split different between DepMap and MSK? TP53 MUT
x<- chisq.test(data.frame(
  Split = c(sum(Arm.split.DepMap.TP53Mut[1, 2:18]), sum(Arm.split.MSK.TP53Mut[1, 2:18])),  # number that are split
  Whole.Aneuploid = c(sum(Arm.split.DepMap.TP53Mut[2, 2:18]), sum(Arm.split.MSK.TP53Mut[2, 2:18])) )) # number that are not split
x$p.value # 1.1e-10



# Does Chrm arm separation correlate with chromosome size? 
# chromosome sized from NIH Human Genome Assembly GRCh38.p14
# https://www.ncbi.nlm.nih.gov/grc/human/data
# size in millions fo basepairs
ChiSquare.Chrm$ChrmLength<- c(248.956422, 242.193529, 198.295559, 190.214555, 181.538259, 170.805979, 
                              159.345973, 145.138636, 138.394717, 133.797422, 135.086622, 133.275309, 
                              90.338345, 83.257441, 80.373285, 58.617616, 64.444167)

cor.test(ChiSquare.Chrm$DepMap.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson') # p-value = 0.2337, r= 0.305
cor.test(ChiSquare.Chrm$MSK.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson')   # p-value = 0.028, r= 0.541
cor.test(ChiSquare.Chrm$TCGA.Split, ChiSquare.Chrm$ChrmLength, method = 'pearson')  # p-value = 0.1722, r= 0.347
# No. splitting does not correlate with chromosome size



#### Linear Regression: Splitting Count #####

### Percent splitting for TCGA 


## TCGA data
MergeChrmTCGA_PercentSplit<- data.frame(
  Sample = TCGA_Aneuploidy$Sample, 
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
  Chrm19 = paste0(TCGA_Aneuploidy$X19p, TCGA_Aneuploidy$X19q),
  Chrm20 = paste0(TCGA_Aneuploidy$X20p, TCGA_Aneuploidy$X20q)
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
MergeChrmTCGA_PercentSplit2$PercentofAneu<-NA 
MergeChrmTCGA_PercentSplit2$PercentofAll<-NA 

for (i in 1:length(MergeChrmTCGA_PercentSplit2$Sample)){
  MergeChrmTCGA_PercentSplit2$NumNeutral[i] <- sum(MergeChrmTCGA_PercentSplit2[i,2:18] == "Neutral") # Neutral
  MergeChrmTCGA_PercentSplit2$NumWhole[i] <- sum(MergeChrmTCGA_PercentSplit2[i,2:18] == "Whole") # whole chrm 
  MergeChrmTCGA_PercentSplit2$NumSplit[i] <- sum(MergeChrmTCGA_PercentSplit2[i,2:18] == "Split") #  split chromosome
  MergeChrmTCGA_PercentSplit2$PercentofAneu[i] <-  MergeChrmTCGA_PercentSplit2$NumSplit[i]/ (MergeChrmTCGA_PercentSplit2$NumWhole[i] + MergeChrmTCGA_PercentSplit2$NumSplit[i]) 
  MergeChrmTCGA_PercentSplit2$PercentofAll[i] <-  MergeChrmTCGA_PercentSplit2$NumSplit[i]/ (MergeChrmTCGA_PercentSplit2$NumWhole[i] + MergeChrmTCGA_PercentSplit2$NumSplit[i] + MergeChrmTCGA_PercentSplit2$NumNeutral[i]) 
}


# Merge Percent splitting with data about the sample

# now do linear regression
# Per chromosome
# and make an average across chromosomes


ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

genesOfFocus <- c(
  "APC", "ARID1A", "ATM", "BRAF", "BRCA2", "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", "FAT4", "GRIN2A", 
  "KMT2A", "KMT2C", "KMT2D", "KRAS", "LRP1B", "MED12", "MTOR", "NF1", "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", 
  "PTPRT", "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53"
)

TCGA_Mutation2<- subset(TCGA_Mutation, !(Variant_Classification %in% ignoreMutations)) # only look at mutations that are deleterious to protein
TCGA_Mutation2<- subset(TCGA_Mutation2, Hugo_Symbol %in% genesOfFocus)

TCGA_Mutations3<- data.frame(
  "TumorID" = TCGA_Mutation2$Tumor_Sample_Barcode, 
  "TP53" =0, "PIK3CA" =0, "LRP1B" =0, "KRAS" =0, "APC" =0, 
  "FAT4" =0, "KMT2D" =0, "KMT2C" =0, "BRAF" =0, "ARID1A" =0, 
  "FAT1" =0, "PTEN" =0, "ATM" =0, "ZFHX3" =0, "CREBBP" =0, 
  
  "GRIN2A" =0, "NF1" =0, "PDE4DIP" =0, "PTPRT" =0, "TRRAP" =0, 
  "ERBB4" =0, "KMT2A" =0, "RB1" =0, "BRCA2" =0, "UBR5" =0, 
  "NOTCH1" =0, "MTOR" =0, "MED12" =0, "CTNNB1" =0, "EGFR" =0
)


for (i in 1:length(TCGA_Mutation2$Tumor_Sample_Barcode)) {
  MutantGenes<- unique(subset(TCGA_Mutation2, Tumor_Sample_Barcode == TCGA_Mutation2$Tumor_Sample_Barcode[i])$Hugo_Symbol)
  
  if("TP53" %in% MutantGenes ){
    TCGA_Mutations3$TP53[i]<- 1
  }
  if("PIK3CA" %in% MutantGenes){
    TCGA_Mutations3$PIK3CA[i]<- 1
  }
  if("LRP1B" %in% MutantGenes){
    TCGA_Mutations3$LRP1B[i]<- 1
  }
  if("KRAS" %in% MutantGenes){
    TCGA_Mutations3$KRAS[i]<- 1
  }
  if("APC" %in% MutantGenes){
    TCGA_Mutations3$APC[i]<- 1
  }
  if("FAT4" %in% MutantGenes){
    TCGA_Mutations3$FAT4[i]<- 1
  }
  if("KMT2D" %in% MutantGenes){
    TCGA_Mutations3$KMT2D[i]<- 1
  }
  if("KMT2C" %in% MutantGenes){
    TCGA_Mutations3$KMT2C[i]<- 1
  }
  if("BRAF" %in% MutantGenes){
    TCGA_Mutations3$BRAF[i]<- 1
  }
  if("ARID1A" %in% MutantGenes){
    TCGA_Mutations3$ARID1A[i]<- 1
  }
  if("FAT1" %in% MutantGenes){
    TCGA_Mutations3$FAT1[i]<- 1
  }
  if("PTEN" %in% MutantGenes){
    TCGA_Mutations3$PTEN[i]<- 1
  }
  if("ATM" %in% MutantGenes){
    TCGA_Mutations3$ATM[i]<- 1
  }
  if("ZFHX3" %in% MutantGenes){
    TCGA_Mutations3$ZFHX3[i]<- 1
  }
  if("CREBBP" %in% MutantGenes){
    TCGA_Mutations3$CREBBP[i]<- 1
  }
  if("GRIN2A" %in% MutantGenes){
    TCGA_Mutations3$GRIN2A[i]<- 1
  }
  if("NF1" %in% MutantGenes){
    TCGA_Mutations3$NF1[i]<- 1
  }
  if("PDE4DIP" %in% MutantGenes){
    TCGA_Mutations3$PDE4DIP[i]<- 1
  }
  if("PTPRT" %in% MutantGenes){
    TCGA_Mutations3$PTPRT[i]<- 1
  }
  if("TRRAP" %in% MutantGenes){
    TCGA_Mutations3$TRRAP[i]<- 1
  }
  if("ERBB4" %in% MutantGenes){
    TCGA_Mutations3$ERBB4[i]<- 1
  }
  if("KMT2A" %in% MutantGenes){
    TCGA_Mutations3$KMT2A[i]<- 1
  }
  if("RB1" %in% MutantGenes){
    TCGA_Mutations3$RB1[i]<- 1
  }
  if("BRCA2" %in% MutantGenes){
    TCGA_Mutations3$BRCA2[i]<- 1
  }
  if("UBR5" %in% MutantGenes){
    TCGA_Mutations3$UBR5[i]<- 1
  }
  if("NOTCH1" %in% MutantGenes){
    TCGA_Mutations3$NOTCH1[i]<- 1
  }
  if("MTOR" %in% MutantGenes){
    TCGA_Mutations3$MTOR[i]<- 1
  }
  if("MED12" %in% MutantGenes){
    TCGA_Mutations3$MED12[i]<- 1
  }
  if("CTNNB1" %in% MutantGenes){
    TCGA_Mutations3$CTNNB1[i]<- 1
  }
  if("EGFR" %in% MutantGenes){
    TCGA_Mutations3$EGFR[i]<- 1
  }
} 


TCGA_LM.Split<- merge(MergeChrmTCGA_PercentSplit2, TCGA_Sample[,c(2,4,13)], by.x="Sample", by.y="SAMPLE_ID")
TCGA_LM.Split<- merge(TCGA_LM.Split, TCGA_Aneuploidy[,c(1,3,6)], by.x="Sample", by.y="Sample")


TCGA_LM.Split2<- merge(TCGA_LM.Split, TCGA_Mutations3, by.x="Sample", by.y="TumorID")
TCGA_LM.Split2$Doubling<- TCGA_LM.Split2$Genome_doublings != 0 # 1+ is labeled "TRUE" , no doubling is "FALSE"
TCGA_LM.Split2$Metastatic<- TCGA_LM.Split2$SAMPLE_TYPE == "Metastasis"
TCGA_LM.Split2$Primary<- TCGA_LM.Split2$SAMPLE_TYPE == "Primary"


# subset(TCGA_LM.Split2, AneuploidyScore.AS. == 0)
TCGA_LM.Split2$CANCER_TYPE[971]<- c("Reference") #TCGA-19-1385-01 Glioblastoma sample with no aneuploidy

TCGA_LM.Split2$CANCER_TYPE <- factor(TCGA_LM.Split2$CANCER_TYPE, 
                                       levels= c("Reference",  "Adrenocortical Carcinoma" ,    "Bladder Cancer" ,     "Breast Cancer",                      
                                                 "Cervical Cancer"                    , "Cholangiocarcinoma"  ,                "Colorectal Cancer" ,                 
                                                 "Endometrial Cancer"                ,  "Esophagogastric Cancer",              "Glioblastoma"       ,                
                                                 "Glioma"                          ,    "Head and Neck Cancer"  ,              "Hepatobiliary Cancer",               
                                                 "Leukemia"                          ,  "Mature B-Cell Neoplasms",             "Melanoma"   ,                        
                                                 "Miscellaneous Neuroepithelial Tumor", "Non-Seminomatous Germ Cell Tumor",    "Non-Small Cell Lung Cancer" ,
                                                 "Ocular Melanoma"                ,     "Ovarian Epithelial Tumor"  ,          "Pancreatic Cancer"  ,                
                                                 "Pheochromocytoma"              ,      "Pleural Mesothelioma"     ,           "Prostate Cancer" ,                   
                                                 "Renal Clear Cell Carcinoma"   ,       "Renal Non-Clear Cell Carcinoma"  ,    "Sarcoma"    ,                        
                                                 "Seminoma"                    ,        "Thymic Epithelial Tumor",  "Thyroid Cancer" ))# Set thyroid cancer as reference because it has low aneuploidy

LinearModelPerChrmTCGA_Split<- data.frame()

for (i in c(2:18)){ # Per chromosome arm
  linear<- lm(TCGA_LM.Split2[,i]=="Split" ~ relevel(CANCER_TYPE, ref = "Reference") + #cancer types
                
                APC + ARID1A + ATM + BRAF + BRCA2 + CREBBP + CTNNB1 + EGFR + ERBB4 + FAT1 + 
                FAT4 + GRIN2A + KMT2A + KMT2C + KMT2D + KRAS + LRP1B + MED12 + MTOR + NF1 + 
                NOTCH1 + PIK3CA + PDE4DIP + PTEN + PTPRT + RB1 + TRRAP + UBR5 + ZFHX3 + TP53 +
                
                # Metastatic + # Don't look at Metastasis in TCGA, too few metastatic samples. most from 1 cancer type
                
                Doubling  # Genome doubling != 0 
              
              , data = TCGA_LM.Split2, 
              na.action = na.exclude 
  )$coefficients
  LinearModelPerChrmTCGA_Split<- rbind(LinearModelPerChrmTCGA_Split, linear)
}
# using "reference" as the tumor type comparison factor

colnames(LinearModelPerChrmTCGA_Split) <- c("Intercept", "Adrenocortical Carcinoma", 
                                       "Bladder Cancer", "Breast Cancer", "Cervical Cancer", 
                                      "Cholangiocarcinoma", "Colorectal Cancer", 
                                      "Endometrial Cancer", "Esophagogastric Cancer", 
                                      "Glioblastoma", "Glioma", "Head and Neck Cancer", "Hepatobiliary Cancer", 
                                      "Leukemia", "Mature B-Cell Neoplasms", "Melanoma",
                                      "Miscellaneous Neuroepithelial Tumor", 
                                      "Non-Seminomatous Germ Cell Tumor", "Non-Small Cell Lung Cancer", 
                                      "Ocular Melanoma", "Ovarian Epithelial Tumor", "Pancreatic Cancer",
                                      "Pheochromocytoma","Pleural Mesothelioma","Prostate Cancer", 
                                      "Renal Clear Cell Carcinoma",  "Renal Non-Clear Cell Carcinoma", "Sarcoma",
                                      "Seminoma","Thymic Epithelial Tumor", "Thyroid Cancer", 
                                      
                                      "APC", "ARID1A", "ATM", "BRAF", "BRCA2", 
                                      "CREBBP", "CTNNB1", "EGFR", "ERBB4", "FAT1", 
                                      "FAT4", "GRIN2A", "KMT2A", "KMT2C", "KMT2D", 
                                      "KRAS", "LRP1B", "MED12", "MTOR", "NF1", 
                                      "NOTCH1", "PIK3CA", "PDE4DIP", "PTEN", "PTPRT", 
                                      "RB1", "TRRAP", "UBR5", "ZFHX3", "TP53", 
                                      
                                      # "Metastatic", 
                                      "Genome.doublings")

LinearModelPerChrmTCGA_Split<- rbind(LinearModelPerChrmTCGA_Split, colMeans(LinearModelPerChrmTCGA_Split))
rownames(LinearModelPerChrmTCGA_Split) <- c("Chrm1", "Chrm2", "Chrm3", "Chrm4", "Chrm5", "Chrm6", 
                                            "Chrm7", "Chrm8",  "Chrm9", "Chrm10",  "Chrm11", "Chrm12", 
                                      "Chrm16",  "Chrm17", "Chrm18", "Chrm19", "Chrm20", "Mean")


plot.TCGA.LMSplit<- data.frame(t(LinearModelPerChrmTCGA_Split))
plot.TCGA.LMSplit$Factor<- factor(rownames(plot.TCGA.LMSplit), 
                             level= rownames(plot.TCGA.LMSplit))
plot.TCGA.LMSplit$Type<- c("Intercept", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", "Tissue Type", 
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation",  
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                      "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                      "Mutation",  "Mutation",  "Mutation",  "Mutation",  "Mutation", 
                      "Mutation",  "Mutation", "Mutation",  "Mutation", "Mutation", 
                      
                      # "Metastatic Status",
                      "Genome Doubling"
)

pdf("plot.TCGA.Split.LM_PerChrm_noMetastatic.pdf",height=4, width=8)

for (i in 1:18){
  Chrmx<- colnames(plot.TCGA.LMSplit)[i]
  plot(
    ggplot(plot.TCGA.LMSplit, aes(x=Factor, y=as.numeric(plot.TCGA.LMSplit[,i]), fill= Type)) +
      geom_bar(stat="identity") +
      ylab(paste("Linear model coefficient:\n Splitting (TCGA)", Chrmx)) +
      xlab("") +
      scale_x_discrete(guide = guide_axis(angle = 45)) +
      theme_classic()
    
  )
}

dev.off()

#Plot a specific chromosomes: 
ggplot(plot.TCGA.LMSplit, aes(x=Factor, y=Chrm10, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA p-q split Count: Chrm10")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.Split.LMcoefficient.SplitChrm16.TCGA_color.pdf
# 8x4


# Plot the average (absolute) effect of each factor: 
plot.TCGA.LMSplitMean<- plot.TCGA.LMSplit
plot.TCGA.LMSplitMean$AbsMean<- rowMeans(abs(plot.TCGA.LMSplitMean[,1:17]))

ggplot(plot.TCGA.LMSplitMean, aes(x=Factor, y=AbsMean, fill= Type))+
  geom_bar(stat="identity")+
  ylab("Linear model coefficient: TCGA p-q split Count: Absolute Mean")+
  xlab("")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  theme_classic()
# plot.Split.LMcoefficient.AbsMean.TCGA_color.pdf
# 8x4



#### Calculate q gain vs p gain: #####

GainLoss.p.q.DepMap<- data.frame()

for (i in 1:17){
    x = c(length(which(MergeChrmDepMap[,i] %in% c( "10","1-1"))), 
              length(which(MergeChrmDepMap[,i] %in% c( "-11","01"))), 
              length(which(MergeChrmDepMap[,i] %in% c("-10", "-11"))), 
              length(which(MergeChrmDepMap[,i] %in% c("0-1","1-1"))), 
              length(which(MergeChrmDepMap[,i] %in% c("-1-1", "11"))), 
              length(which(MergeChrmDepMap[,i] %in% c("00"))), 
          
          length(which(MergeChrmDepMap[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
    GainLoss.p.q.DepMap<- rbind(GainLoss.p.q.DepMap, x)
  }
rownames(GainLoss.p.q.DepMap)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.DepMap)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "CoAneuploid.DepMap", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.DepMap$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))

# gain p or q: 
ggplot(GainLoss.p.q.DepMap, aes(x=Gain.p/All.Aneuploid, y=Gain.q/All.Aneuploid, 
                                label = rownames(GainLoss.p.q.DepMap)))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.DepMap)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,0.65)+
  ylim(0,0.65)+
  ggtitle("DepMap Arm specifc gain")+
  theme_classic()
# Gain: 8q, 1q, 3q, 
#Gain: 5p
#4x4 plot.DepMap.ArmSpecifcGain.pdf



# gain p or q: 
ggplot(GainLoss.p.q.DepMap, aes(x=Gain.p/All.Aneuploid, y=Gain.q/All.Aneuploid, 
                                label = rownames(GainLoss.p.q.DepMap)))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.DepMap)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,0.65)+
  ylim(0,0.65)+
  ggtitle("DepMap Arm specifc gain")+
  theme_classic()
# Gain: 8q, 1q, 3q, 
#Gain: 5p
#4x4 plot.DepMap.ArmSpecifcGain.pdf


#Loss p or q
ggplot(GainLoss.p.q.DepMap, aes(x=Loss.p/All.Aneuploid, y=Loss.q/All.Aneuploid, 
                                label = rownames(GainLoss.p.q.DepMap)))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.DepMap)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,.65)+
  ylim(0,0.65)+
  ggtitle("DepMap Arm specifc loss")+
  theme_classic()
# Loss; 3p, 17p* and 8p, 9p*, 19p*, 1p,  
# Loss: 5q, 18q*, 6q*
# 4x4 plot.DepMap.ArmSpecificLoss.pdf


# now for TCGA
GainLoss.p.q.TGCA<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA[,i] %in% c("-1-1", "11"))), 
        length(which(MergeChrmTCGA[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA<- rbind(GainLoss.p.q.TGCA, x)
}
rownames(GainLoss.p.q.TGCA)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "CoAneuploid.DepMap", "Not.Aneuploid", "All.Aneuploid")



ggplot(GainLoss.p.q.TGCA, aes(x=Gain.p/All.Aneuploid, y=Gain.q/All.Aneuploid, 
                              label = rownames(GainLoss.p.q.TGCA) ))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.TGCA)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,0.65)+
  ylim(0,0.65)+
  ggtitle("TCGA Arm specifc gain")+
  theme_classic()
# Gain: 5p, 
# Gain: 1q,3q,8q

#4x4 plot.TCGA.ArmSpecificGain.pdf


#Loss p or q
ggplot(GainLoss.p.q.TGCA, aes(x=Loss.p/All.Aneuploid, y=Loss.q/All.Aneuploid, 
                                label = rownames(GainLoss.p.q.TGCA)))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.TGCA)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,.65)+
  ylim(0,0.65)+
  ggtitle("TCGA Arm specifc loss")+
  theme_classic()
# Loss: 5q, 16q*, 6q*,   
#Loss: 1p, 3p, 17p*, 8p
# 16q, 6q and 17p specifically lost
# 1,8,3 and 5 split

#4x4 plot.TCGA.ArmSpecificLoss.pdf


# now for MSK
GainLoss.p.q.MSK<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmMSK[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmMSK[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmMSK[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c("-1-1", "11"))), 
        length(which(MergeChrmMSK[,i] %in% c("00"))), 
        
        length(which(MergeChrmMSK[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.MSK<- rbind(GainLoss.p.q.MSK, x)
}
rownames(GainLoss.p.q.MSK)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.MSK)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "CoAneuploid.DepMap", "Not.Aneuploid", "All.Aneuploid")


# gain p / q
ggplot(GainLoss.p.q.MSK, aes(x=Gain.p/All.Aneuploid, y=Gain.q/All.Aneuploid, 
                              label = rownames(GainLoss.p.q.MSK) ))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.MSK)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,0.65)+
  ylim(0,0.65)+
  ggtitle("MSK Arm specifc gain")+
  theme_classic()
# Gain: 1q, 3q, 8q
# gain  5p, 6p, 7p*, 12p*
#4x4 plot.MSK.ArmSpecificGain.pdf


#Loss p or q
ggplot(GainLoss.p.q.MSK, aes(x=Loss.p/All.Aneuploid, y=Loss.q/All.Aneuploid, 
                              label = rownames(GainLoss.p.q.MSK)))+
  geom_point()+
  geom_text(aes(label = rownames(GainLoss.p.q.MSK)), 
            vjust = -1,     # Adjust vertical position of text
            hjust = 0.5,    # Center horizontally
            size = 3.5)+     # Adjust text size
  xlim(0,.65)+
  ylim(0,0.65)+
  ggtitle("MSK Arm specifc loss")+
  theme_classic()
# Loss: 17p* and 8p, 3p, 1p,   
# loss: 6q and 16q* and 5q
# 4x4 plot.MSK.ArmSpecificLoss.pdf



## try plotting as a bar graph? 
# too many colors and chromosomes. hard to read.
#GainLoss.p.q.DepMap2<- data.frame()

#for (i in 1:17){
#  x = c(length(which(MergeChrmDepMap[,i] %in% c( "10"))), 
#        length(which(MergeChrmDepMap[,i] %in% c( "0-1"))), 
#        length(which(MergeChrmDepMap[,i] %in% c( "1-1"))), 
#        length(which(MergeChrmDepMap[,i] %in% c( "-10"))), 
##        length(which(MergeChrmDepMap[,i] %in% c( "01"))), 
#        length(which(MergeChrmDepMap[,i] %in% c( "-11"))), 
##        length(which(MergeChrmDepMap[,i] %in% c("11"))), 
#        length(which(MergeChrmDepMap[,i] %in% c("-1-1"))), 
#        length(which(MergeChrmDepMap[,i] %in% c("00")))
#        ) 
#  GainLoss.p.q.DepMap2<- rbind(GainLoss.p.q.DepMap2, x)
#}
#GainLoss.p.q.DepMap2$Chrm<- factor(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20), level= c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))
#colnames(GainLoss.p.q.DepMap2)<- c("Gain P", "Loss Q",  "Gain P, Loss Q",  "Loss P", "Gain Q", "Loss P, Gain Q",
#                                  "Gain", "Loss", "Not.Aneuploid", "Chrm")
#GainLoss.p.q.DepMap3<- melt(GainLoss.p.q.DepMap2[,c(1:8,10)])

#ggplot(GainLoss.p.q.DepMap3, aes(x=Chrm, y=value, fill= variable ))+
#  geom_bar(position="fill", stat="identity")+
#  ggtitle("DepMap Arm specifc gain")+
#  theme_classic()



#### Calculate percent whole gain/loss & split gain/loss per dataset: ####

# I want to see percent of chromosomes that are whole vs. split vs. one armed gain and loss per dataset. 

# DepMap
#  count gains and losses (per 2-sided arm) as either whole or arm level gains or losses
DepMap.WholeSplit.GainLoss<- data.frame( 
  Type = c("p-q Split Gain", "p-q Split Loss", "Whole Chrm Gain", "Whole Chrm Loss","Gain Telocentric","Loss Telocentric", "Not Aneuploid"), 
  
  Chrm1 = c(length(which(MergeChrmDepMap$Chrm1 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm1 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm1 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm1 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm1 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm1 %in% c("01", "0-1", "10", "-10"))) ),
  Chrm2 = c(length(which(MergeChrmDepMap$Chrm2 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm2 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm2 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm2 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm2 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm2 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm3 = c(length(which(MergeChrmDepMap$Chrm3 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm3 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm3 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm3 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm3 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm3 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm4 = c(length(which(MergeChrmDepMap$Chrm4 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm4 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm4 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm4 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm4 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm4 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm5 = c(length(which(MergeChrmDepMap$Chrm5 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm5 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm5 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm5 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm5 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm5 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm6 = c(length(which(MergeChrmDepMap$Chrm6 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm6 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm6 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm6 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm6 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm6 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm7 = c(length(which(MergeChrmDepMap$Chrm7 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm7 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm7 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm7 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm7 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm7 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm8 = c(length(which(MergeChrmDepMap$Chrm8 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm8 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm8 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm8 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm8 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm8 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm9 = c(length(which(MergeChrmDepMap$Chrm9 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm9 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm9 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm9 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm9 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm9 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm10 = c(length(which(MergeChrmDepMap$Chrm10 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm10 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm10 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm10 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm10 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm10 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm11 = c(length(which(MergeChrmDepMap$Chrm11 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm11 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm11 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm11 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm11 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm11 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm12 = c(length(which(MergeChrmDepMap$Chrm12 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm12 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm12 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm12 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm12 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm12 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm13 = c(0,0,0,0,
             length(which(Arm_Call_Scores$X13q %in% c("1"))), 
             length(which(Arm_Call_Scores$X13q %in% c("-1"))), 
             length(which(Arm_Call_Scores$X13q %in% c("0"))) ), 
  Chrm14 = c(0,0,0,0,
             length(which(Arm_Call_Scores$X14q %in% c("1"))), 
             length(which(Arm_Call_Scores$X14q %in% c("-1"))), 
             length(which(Arm_Call_Scores$X14q %in% c("0"))) ), 
  Chrm15 = c(0,0,0,0,
             length(which(Arm_Call_Scores$X15q %in% c("1"))), 
             length(which(Arm_Call_Scores$X15q %in% c("-1"))), 
             length(which(Arm_Call_Scores$X15q %in% c("0"))) ), 
  Chrm16 = c(length(which(MergeChrmDepMap$Chrm16 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm16 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm16 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm16 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm16 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm16 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm17 = c(length(which(MergeChrmDepMap$Chrm17 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm17 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm17 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm17 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm17 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm17 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm18 = c(length(which(MergeChrmDepMap$Chrm18 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm18 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm18 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm18 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm18 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm18 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm19 = c(length(which(MergeChrmDepMap$Chrm19 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm19 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm19 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm19 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm19 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm19 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm20 = c(length(which(MergeChrmDepMap$Chrm20 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmDepMap$Chrm20 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmDepMap$Chrm20 %in% c("11")))*2, 
            length(which(MergeChrmDepMap$Chrm20 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmDepMap$Chrm20 %in% c("00")))*2 +  length(which(MergeChrmDepMap$Chrm20 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm21 = c(0,0,0,0,
             length(which(Arm_Call_Scores$X21q %in% c("1"))), 
             length(which(Arm_Call_Scores$X21q %in% c("-1"))), 
             length(which(Arm_Call_Scores$X21q %in% c("0"))) ), 
  Chrm22 = c(0,0,0,0,
             length(which(Arm_Call_Scores$X22q %in% c("1"))), 
             length(which(Arm_Call_Scores$X22q %in% c("-1"))), 
             length(which(Arm_Call_Scores$X22q %in% c("0"))) ) 
)

DepMap.WholeSplit.GainLoss$Type

rowSums(DepMap.WholeSplit.GainLoss[,2:23])
# 2625  3902  2304  3908   489  1420 24235



# MSK
#  count gains and losses (per 2-sided arm) as either whole or arm level gains or losses
MSK.WholeSplit.GainLoss<- data.frame( 
  Type = c("p-q Split Gain", "p-q Split Loss", "Whole Chrm Gain", "Whole Chrm Loss","Gain Telocentric","Loss Telocentric", "Not Aneuploid"), 
  
  Chrm1 = c(length(which(MergeChrmMSK$Chrm1 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm1 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm1 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm1 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm1 %in% c("01", "0-1", "10", "-10"))) ),
  
  Chrm2 = c(length(which(MergeChrmMSK$Chrm2 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm2 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm2 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm2 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm2 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm3 = c(length(which(MergeChrmMSK$Chrm3 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm3 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm3 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm3 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm3 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm4 = c(length(which(MergeChrmMSK$Chrm4 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm4 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm4 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm4 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm4 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm5 = c(length(which(MergeChrmMSK$Chrm5 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm5 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm5 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm5 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm5 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm6 = c(length(which(MergeChrmMSK$Chrm6 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm6 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm6 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm6 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm6 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm7 = c(length(which(MergeChrmMSK$Chrm7 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm7 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm7 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm7 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm7 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm8 = c(length(which(MergeChrmMSK$Chrm8 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm8 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm8 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm8 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm8 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm9 = c(length(which(MergeChrmMSK$Chrm9 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmMSK$Chrm9 %in% c("11")))*2, 
            length(which(MergeChrmMSK$Chrm9 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmMSK$Chrm9 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm9 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm10 = c(length(which(MergeChrmMSK$Chrm10 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm10 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm10 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm10 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm10 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm11 = c(length(which(MergeChrmMSK$Chrm11 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm11 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm11 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm11 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm11 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm12 = c(length(which(MergeChrmMSK$Chrm12 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm12 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm12 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm12 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm12 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm13 = c(0,0,0,0,
             length(which(MSK_Aneuploidy$X13q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X13q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X13q %in% c("0"))) ), 
  
  Chrm14 = c(0,0,0,0,
             length(which(MSK_Aneuploidy$X14q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X14q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X14q %in% c("0"))) ), 
  
  Chrm15 = c(0,0,0,0,
             length(which(MSK_Aneuploidy$X15q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X15q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X15q %in% c("0"))) ), 
  
  Chrm16 = c(length(which(MergeChrmMSK$Chrm16 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm16 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm16 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm16 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm16 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm17 = c(length(which(MergeChrmMSK$Chrm17 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm17 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm17 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm17 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm17 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm18 = c(length(which(MergeChrmMSK$Chrm18 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm18 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm18 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm18 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm18 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm19 = c(length(which(MergeChrmMSK$Chrm19 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm19 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm19 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm19 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm19 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm20 = c(length(which(MergeChrmMSK$Chrm20 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmMSK$Chrm20 %in% c("11")))*2, 
             length(which(MergeChrmMSK$Chrm20 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmMSK$Chrm20 %in% c("00")))*2 +  length(which(MergeChrmMSK$Chrm20 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm21 = c(0,0,0,0,
             length(which(MSK_Aneuploidy$X21q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X21q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X21q %in% c("0"))) ), 
  Chrm22 = c(0,0,0,0,
             length(which(MSK_Aneuploidy$X22q %in% c("1"))), 
             length(which(MSK_Aneuploidy$X22q %in% c("-1"))), 
             length(which(MSK_Aneuploidy$X22q %in% c("0"))) ) 
)

MSK.WholeSplit.GainLoss$Type

rowSums(MSK.WholeSplit.GainLoss[,2:23])
# 30731  31574  39552  43322   8102  16929 835015




# TCGA
#  count gains and losses (per 2-sided arm) as either whole or arm level gains or losses
TCGA.WholeSplit.GainLoss<- data.frame( 
  Type = c("p-q Split Gain", "p-q Split Loss", "Whole Chrm Gain", "Whole Chrm Loss","Gain Telocentric","Loss Telocentric", "Not Aneuploid"), 
  
  Chrm1 = c(length(which(MergeChrmTCGA$Chrm1 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm1 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm1 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm1 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm1 %in% c("01", "0-1", "10", "-10"))) ),
  
  Chrm2 = c(length(which(MergeChrmTCGA$Chrm2 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm2 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm2 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm2 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm2 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm3 = c(length(which(MergeChrmTCGA$Chrm3 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm3 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm3 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm3 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm3 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm4 = c(length(which(MergeChrmTCGA$Chrm4 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm4 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm4 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm4 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm4 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm5 = c(length(which(MergeChrmTCGA$Chrm5 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm5 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm5 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm5 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm5 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm6 = c(length(which(MergeChrmTCGA$Chrm6 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm6 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm6 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm6 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm6 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm7 = c(length(which(MergeChrmTCGA$Chrm7 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm7 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm7 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm7 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm7 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm8 = c(length(which(MergeChrmTCGA$Chrm8 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm8 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm8 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm8 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm8 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm9 = c(length(which(MergeChrmTCGA$Chrm9 %in% c("10", "1-1", "01", "-11"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("-10", "-11", "0-1", "1-1"))), 
            length(which(MergeChrmTCGA$Chrm9 %in% c("11")))*2, 
            length(which(MergeChrmTCGA$Chrm9 %in% c("-1-1")))*2, #count both arms
            0,0,
            length(which(MergeChrmTCGA$Chrm9 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm9 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm10 = c(length(which(MergeChrmTCGA$Chrm10 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm10 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm10 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm10 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm10 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm11 = c(length(which(MergeChrmTCGA$Chrm11 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm11 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm11 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm11 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm11 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm12 = c(length(which(MergeChrmTCGA$Chrm12 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm12 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm12 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm12 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm12 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm13 = c(0,0,0,0,
             length(which(TCGA_Aneuploidy$X13q %in% c("1"))), 
             length(which(TCGA_Aneuploidy$X13q %in% c("-1"))), 
             length(which(TCGA_Aneuploidy$X13q %in% c("0"))) ), 
  
  Chrm14 = c(0,0,0,0,
             length(which(TCGA_Aneuploidy$X14q %in% c("1"))), 
             length(which(TCGA_Aneuploidy$X14q %in% c("-1"))), 
             length(which(TCGA_Aneuploidy$X14q %in% c("0"))) ), 
  
  Chrm15 = c(0,0,0,0,
             length(which(TCGA_Aneuploidy$X15q %in% c("1"))), 
             length(which(TCGA_Aneuploidy$X15q %in% c("-1"))), 
             length(which(TCGA_Aneuploidy$X15q %in% c("0"))) ), 
  
  Chrm16 = c(length(which(MergeChrmTCGA$Chrm16 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm16 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm16 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm16 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm16 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm17 = c(length(which(MergeChrmTCGA$Chrm17 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm17 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm17 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm17 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm17 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm18 = c(length(which(MergeChrmTCGA$Chrm18 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm18 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm18 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm18 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm18 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm19 = c(length(which(MergeChrmTCGA$Chrm19 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm19 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm19 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm19 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm19 %in% c("01", "0-1", "10", "-10"))) ), 
  
  Chrm20 = c(length(which(MergeChrmTCGA$Chrm20 %in% c("10", "1-1", "01", "-11"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("-10", "-11", "0-1", "1-1"))), 
             length(which(MergeChrmTCGA$Chrm20 %in% c("11")))*2, 
             length(which(MergeChrmTCGA$Chrm20 %in% c("-1-1")))*2, #count both arms
             0,0,
             length(which(MergeChrmTCGA$Chrm20 %in% c("00")))*2 +  length(which(MergeChrmTCGA$Chrm20 %in% c("01", "0-1", "10", "-10"))) ), 
  Chrm21 = c(0,0,0,0,
             length(which(TCGA_Aneuploidy$X21q %in% c("1"))), 
             length(which(TCGA_Aneuploidy$X21q %in% c("-1"))), 
             length(which(TCGA_Aneuploidy$X21q %in% c("0"))) ), 
  Chrm22 = c(0,0,0,0,
             length(which(TCGA_Aneuploidy$X22q %in% c("1"))), 
             length(which(TCGA_Aneuploidy$X22q %in% c("-1"))), 
             length(which(TCGA_Aneuploidy$X22q %in% c("0"))) ) 
)

TCGA.WholeSplit.GainLoss$Type

rowSums(TCGA.WholeSplit.GainLoss[,2:23])
# 12719  17048  22262  26244   3510   9942 242771


## Now plot data as bargraph
## calculate percent aneuploid per type across chromosomes

Count.AneuploidyType<- data.frame(Type= TCGA.WholeSplit.GainLoss$Type[1:6], 
                                  DepMap = 100*rowSums(DepMap.WholeSplit.GainLoss[1:6,2:23])/sum(DepMap.WholeSplit.GainLoss[,2:23]), 
                                  MSK = 100*rowSums(MSK.WholeSplit.GainLoss[1:6,2:23])/sum(MSK.WholeSplit.GainLoss[,2:23]), 
                                  TCGA= 100*rowSums(TCGA.WholeSplit.GainLoss[1:6,2:23])/sum(TCGA.WholeSplit.GainLoss[,2:23]))
mCount.AneuploidyType<- melt(Count.AneuploidyType)
mCount.AneuploidyType$Type<- factor(mCount.AneuploidyType$Type, levels = c("Whole Chrm Gain",  "p-q Split Gain", "Gain Telocentric",
                                                                           "Whole Chrm Loss",  "p-q Split Loss",  "Loss Telocentric"))


ggplot(mCount.AneuploidyType, aes(x=variable, y= value, fill= Type))+
  geom_col(position="dodge")+
  scale_fill_manual(values= c("gray0", "gray20", "gray40", "gray55", "gray70", "gray80") )+
  ylab("Percent of chromosome arms (%)")+ 
  theme_classic()
# plot.Percent.whole.split.telocentric.PerDataset.pdf

#Percent aneuploid: 
sum(mCount.AneuploidyType$value[1:6]) #DepMap= 37.7
sum(mCount.AneuploidyType$value[1:2]) #DepMap= 16.7
sum(mCount.AneuploidyType$value[7:12]) #MSK= 16.9
sum(mCount.AneuploidyType$value[7:8]) #MSK= 6.1
sum(mCount.AneuploidyType$value[13:18]) #TCGA= 27.4
sum(mCount.AneuploidyType$value[13:14]) #TCGA= 8.9



DepMap.WholeSplit.GainLoss$Type # [1] "p-q Split Gain"   "p-q Split Loss"   "Whole Chrm Gain"  "Whole Chrm Loss"  "Gain Telocentric" "Loss Telocentric" "Not Aneuploid"  
rowSums(DepMap.WholeSplit.GainLoss[1:6,2:23])
rowSums(MSK.WholeSplit.GainLoss[1:6,2:23])
rowSums(TCGA.WholeSplit.GainLoss[1:6,2:23])



#### Plot p gain vs whole chrm vs q gain: #####

GainLoss.p.q.DepMap<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmDepMap[,i] %in% c("10","1-1"))), 
        length(which(MergeChrmDepMap[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmDepMap[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmDepMap[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmDepMap[,i] %in% c( "11"))), 
        length(which(MergeChrmDepMap[,i] %in% c("-1-1"))), 
        length(which(MergeChrmDepMap[,i] %in% c("00"))), 
        
        length(which(MergeChrmDepMap[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.DepMap<- rbind(GainLoss.p.q.DepMap, x)
}
rownames(GainLoss.p.q.DepMap)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.DepMap)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.DepMap$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))

# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.DepMap$Split.MeanP<-(GainLoss.p.q.DepMap$Gain.p - GainLoss.p.q.DepMap$Loss.p)/(GainLoss.p.q.DepMap$Gain.p + GainLoss.p.q.DepMap$Loss.p)
GainLoss.p.q.DepMap$Split.MeanQ<-(GainLoss.p.q.DepMap$Gain.q - GainLoss.p.q.DepMap$Loss.q)/(GainLoss.p.q.DepMap$Gain.q + GainLoss.p.q.DepMap$Loss.q)
GainLoss.p.q.DepMap$Whole.Mean<-(GainLoss.p.q.DepMap$Gain - GainLoss.p.q.DepMap$Loss)/(GainLoss.p.q.DepMap$Gain + GainLoss.p.q.DepMap$Loss)

intermediate<- GainLoss.p.q.DepMap[c(9,10,12,11)]
intermediate$Chrm<- factor(intermediate$Chrm, levels= intermediate$Chrm)

intermediate_melt<- melt(intermediate)
intermediate_melt$Chrm<- factor(intermediate_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


intermediate_meltp<- subset(intermediate_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate_meltp$Chrm<- paste0(intermediate_meltp$Chrm, "p")
intermediate_meltp$variable<- str_replace(intermediate_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate_meltq<-subset(intermediate_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate_meltq$Chrm<- paste0(intermediate_meltq$Chrm, "q")
intermediate_meltq$variable<- str_replace(intermediate_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate_melt2<-rbind(intermediate_meltp, intermediate_meltq)
intermediate_melt2$Chrm<- factor(intermediate_melt2$Chrm, 
                                    levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                              "16q","16p","12q","12p","11q","11p","10q","10p",
                                              "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                              "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediate_melt2, aes(y=Chrm, x=variable, 
                                  fill= value))+
  geom_tile()+
  ggtitle("DepMap arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#5x5 plot.DepMap.Split.Whole.pdf



# now for TCGA
GainLoss.p.q.TGCA<- data.frame()

for (i in 1:17){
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
rownames(GainLoss.p.q.TGCA)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA$Split.MeanP<-(GainLoss.p.q.TGCA$Gain.p - GainLoss.p.q.TGCA$Loss.p)/(GainLoss.p.q.TGCA$Gain.p + GainLoss.p.q.TGCA$Loss.p)
GainLoss.p.q.TGCA$Split.MeanQ<-(GainLoss.p.q.TGCA$Gain.q - GainLoss.p.q.TGCA$Loss.q)/(GainLoss.p.q.TGCA$Gain.q + GainLoss.p.q.TGCA$Loss.q)
GainLoss.p.q.TGCA$Whole.Mean<-(GainLoss.p.q.TGCA$Gain - GainLoss.p.q.TGCA$Loss)/(GainLoss.p.q.TGCA$Gain + GainLoss.p.q.TGCA$Loss)

intermediate2<- GainLoss.p.q.TGCA[c(9,10,12,11)]
intermediate2$Chrm<- factor(intermediate2$Chrm, levels= intermediate2$Chrm)

intermediate2_melt<- melt(intermediate2)
intermediate2_melt$Chrm<- factor(intermediate2_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


ggplot(intermediate2_melt, aes(y=Chrm, x=variable, 
                              fill= value))+
  geom_tile()+
  ggtitle("TCGA Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#4x4 plot.TCGA.Splitp.Whole.Splitq.pdf


intermediate2_meltp<- subset(intermediate2_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2_meltp$Chrm<- paste0(intermediate2_meltp$Chrm, "p")
intermediate2_meltp$variable<- str_replace(intermediate2_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2_meltq<-subset(intermediate2_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2_meltq$Chrm<- paste0(intermediate2_meltq$Chrm, "q")
intermediate2_meltq$variable<- str_replace(intermediate2_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate2_melt2<-rbind(intermediate2_meltp, intermediate2_meltq)
intermediate2_melt2$Chrm<- factor(intermediate2_melt2$Chrm, 
                                 levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                           "16q","16p","12q","12p","11q","11p","10q","10p",
                                           "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                           "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediate2_melt2, aes(y=Chrm, x=variable, 
                               fill= value))+
  geom_tile()+
  ggtitle("TCGA arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#5x5 plot.TCGA.Split.Whole.pdf



# TCGA scatter plot showing aneuploid arm gain/loss frequency in whole or separated chromosomes
ggplot(GainLoss.p.q.TGCA, aes(y=Whole.Mean, x=Split.MeanP))+
  geom_point()+ # 
  geom_point(data = GainLoss.p.q.TGCA, aes(y=Whole.Mean, x=Split.MeanQ))+ # 
  geom_text(aes(label= paste0(Chrm,"q")),hjust=0, vjust=0)+ 
  geom_text(aes(y= Whole.Mean, x=Split.MeanQ, label= paste0(Chrm,"p") ),hjust=0, vjust=0)+ 
  ggtitle("Whole vs seperated arm aneuploidy")+
  lims(y=c(-1,1), x=c(-1,1))+
  theme_classic()
#5x5 plot.scatter.TCGA.Split.Whole.pdf


# now for MSK
GainLoss.p.q.MSK<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmMSK[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmMSK[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmMSK[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c("11"))), 
        length(which(MergeChrmMSK[,i] %in% c("-1-1"))), 
        length(which(MergeChrmMSK[,i] %in% c("00"))), 
        
        length(which(MergeChrmMSK[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.MSK<- rbind(GainLoss.p.q.MSK, x)
}
rownames(GainLoss.p.q.MSK)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.MSK)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.MSK$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.MSK$Split.MeanP<-(GainLoss.p.q.MSK$Gain.p - GainLoss.p.q.MSK$Loss.p)/(GainLoss.p.q.MSK$Gain.p + GainLoss.p.q.MSK$Loss.p)
GainLoss.p.q.MSK$Split.MeanQ<-(GainLoss.p.q.MSK$Gain.q - GainLoss.p.q.MSK$Loss.q)/(GainLoss.p.q.MSK$Gain.q + GainLoss.p.q.MSK$Loss.q)
GainLoss.p.q.MSK$Whole.Mean<-(GainLoss.p.q.MSK$Gain - GainLoss.p.q.MSK$Loss)/(GainLoss.p.q.MSK$Gain + GainLoss.p.q.MSK$Loss)

intermediate3<- GainLoss.p.q.MSK[c(9,10,12,11)]
intermediate3$Chrm<- factor(intermediate3$Chrm, levels= intermediate3$Chrm)

intermediate3_melt<- melt(intermediate3)
intermediate3_melt$Chrm<- factor(intermediate3_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )



intermediate3_meltp<- subset(intermediate3_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate3_meltp$Chrm<- paste0(intermediate3_meltp$Chrm, "p")
intermediate3_meltp$variable<- str_replace(intermediate3_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate3_meltq<-subset(intermediate3_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate3_meltq$Chrm<- paste0(intermediate3_meltq$Chrm, "q")
intermediate3_meltq$variable<- str_replace(intermediate3_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate3_melt2<-rbind(intermediate3_meltp, intermediate3_meltq)
intermediate3_melt2$Chrm<- factor(intermediate3_melt2$Chrm, 
                                  levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                            "16q","16p","12q","12p","11q","11p","10q","10p",
                                            "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                            "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediate3_melt2, aes(y=Chrm, x=variable, 
                                fill= value))+
  geom_tile()+
  ggtitle("MSK arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#5x5 plot.MSK.Split.Whole.pdf

write.csv(GainLoss.p.q.MSK, "SplitChrm_Frequency_MSK.csv")
write.csv(GainLoss.p.q.TGCA, "SplitChrm_Frequency_TCGA.csv")
write.csv(GainLoss.p.q.DepMap, "SplitChrm_Frequency_DepMap.csv")


# Plot split chromosome gain:loss ratio across datasets
GainLoss.p.q<- intermediate_melt2
GainLoss.p.q$TCGA<- intermediate2_melt2$value # TCGA gain:loss
GainLoss.p.q$MSK<-  intermediate3_melt2$value #MSK gain:loss

ggplot(subset(GainLoss.p.q, variable == "Split.Mean"), 
       aes(x=value, y=TCGA))+
  geom_point()+
  geom_text(aes(label=as.character(Chrm)), hjust=0,vjust=0)+
  labs(x="DepMap p-q split CN mean", 
       y= "TCGA p-q split CN mean")+
  ggtitle("DepMap vs TCGA  p-q split CN")+
  theme_classic()
#5x5 plot.pqSplit.MeanCN.DepMap.TCGA.pdf


ggplot(subset(GainLoss.p.q, variable == "Split.Mean"), 
       aes(x=value, y=MSK))+
  geom_point()+
  geom_text(aes(label=as.character(Chrm)), hjust=0,vjust=0)+
  labs(x="DepMap p-q split CN mean", 
       y= "MSK p-q split CN mean")+
  ggtitle("DepMap vs MSK  p-q split CN")+
  theme_classic()
#5x5 plot.pqSplit.MeanCN.DepMap.MSK.pdf


ggplot(subset(GainLoss.p.q, variable == "Split.Mean"), 
       aes(x=TCGA, y=MSK))+
  geom_point()+
  geom_text(aes(label=as.character(Chrm)), hjust=0,vjust=0)+
  labs(x="TCGA p-q split CN mean", 
       y= "MSK p-q split CN mean")+
  ggtitle("TCGA vs MSK  p-q split CN")+
  theme_classic()
#5x5 plot.pqSplit.MeanCN.TCGA.MSK.pdf



#### Plot p gain vs whole chrm vs q gain: DepMap, TCGA, MSK, per tissues #####

DepMapTissues<- rownames(table(Cell_Info$OncotreeLineage)) # get DepMap tissue types 

# set up dataframe 
GainLoss.p.q.DepMap_All<- data.frame()

pdf(paste0("/gpfs/gibbs/project/sheltzer/kms293/DepMap Chromosome Aneuploid Frequency/plot.DepMap.Split.Whole_tissues.pdf"), width=5, height=5)

for (i in 1:length(DepMapTissues)){
  Tissue<- DepMapTissues[i] # get tissue
  DepMapTissue<- subset(Cell_Info, OncotreeLineage== Tissue)$ModelID # get cell line ID that are tissue
  
  Arm_Call_Scores_TissueX<- subset(Arm_Call_Scores, X %in% DepMapTissue) # get arm call scores for tissue cells. 
  
  if (length(Arm_Call_Scores_TissueX$X) > 10 ){ #minimum 10 cells per tissue type
  
  # DepMap chromosome arm data (Per tissue)
  MergeChrmDepMap_TissueX<- data.frame(
    Chrm1 = paste0(Arm_Call_Scores_TissueX$X1p, Arm_Call_Scores_TissueX$X1q),
    Chrm2 = paste0(Arm_Call_Scores_TissueX$X2p, Arm_Call_Scores_TissueX$X2q),
    Chrm3 = paste0(Arm_Call_Scores_TissueX$X3p, Arm_Call_Scores_TissueX$X3q),
    Chrm4 = paste0(Arm_Call_Scores_TissueX$X4p, Arm_Call_Scores_TissueX$X4q),
    Chrm5 = paste0(Arm_Call_Scores_TissueX$X5p, Arm_Call_Scores_TissueX$X5q),
    Chrm6 = paste0(Arm_Call_Scores_TissueX$X6p, Arm_Call_Scores_TissueX$X6q),
    Chrm7 = paste0(Arm_Call_Scores_TissueX$X7p, Arm_Call_Scores_TissueX$X7q),
    Chrm8 = paste0(Arm_Call_Scores_TissueX$X8p, Arm_Call_Scores_TissueX$X8q),
    Chrm9 = paste0(Arm_Call_Scores_TissueX$X9p, Arm_Call_Scores_TissueX$X9q),
    Chrm10 = paste0(Arm_Call_Scores_TissueX$X10p, Arm_Call_Scores_TissueX$X10q),
    Chrm11 = paste0(Arm_Call_Scores_TissueX$X11p, Arm_Call_Scores_TissueX$X11q),
    Chrm12 = paste0(Arm_Call_Scores_TissueX$X12p, Arm_Call_Scores_TissueX$X12q),
    Chrm16 = paste0(Arm_Call_Scores_TissueX$X16p, Arm_Call_Scores_TissueX$X16q),
    Chrm17 = paste0(Arm_Call_Scores_TissueX$X17p, Arm_Call_Scores_TissueX$X17q),
    Chrm18 = paste0(Arm_Call_Scores_TissueX$X18p, Arm_Call_Scores_TissueX$X18q),
    Chrm19 = paste0(Arm_Call_Scores_TissueX$X19p, Arm_Call_Scores_TissueX$X19q),
    Chrm20 = paste0(Arm_Call_Scores_TissueX$X20p, Arm_Call_Scores_TissueX$X20q)
  )
  
  
  GainLoss.p.q.DepMap_TissueX<- data.frame()
  
  for (i in 1:17){
    x = c(length(which(MergeChrmDepMap_TissueX[,i] %in% c("10","1-1"))), 
          length(which(MergeChrmDepMap_TissueX[,i] %in% c( "-11","01"))), 
          length(which(MergeChrmDepMap_TissueX[,i] %in% c("-10", "-11"))), 
          length(which(MergeChrmDepMap_TissueX[,i] %in% c("0-1","1-1"))), 
          length(which(MergeChrmDepMap_TissueX[,i] %in% c( "11"))), 
          length(which(MergeChrmDepMap_TissueX[,i] %in% c("-1-1"))), 
          length(which(MergeChrmDepMap_TissueX[,i] %in% c("00"))), 
          
          length(which(MergeChrmDepMap_TissueX[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
    GainLoss.p.q.DepMap_TissueX<- rbind(GainLoss.p.q.DepMap_TissueX, x)
  }
  
  rownames(GainLoss.p.q.DepMap_TissueX)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
  colnames(GainLoss.p.q.DepMap_TissueX)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
  GainLoss.p.q.DepMap_TissueX$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))
  
  # Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
  GainLoss.p.q.DepMap_TissueX$Split.MeanP<-(GainLoss.p.q.DepMap_TissueX$Gain.p - GainLoss.p.q.DepMap_TissueX$Loss.p)/(GainLoss.p.q.DepMap_TissueX$Gain.p + GainLoss.p.q.DepMap_TissueX$Loss.p)
  GainLoss.p.q.DepMap_TissueX$Split.MeanQ<-(GainLoss.p.q.DepMap_TissueX$Gain.q - GainLoss.p.q.DepMap_TissueX$Loss.q)/(GainLoss.p.q.DepMap_TissueX$Gain.q + GainLoss.p.q.DepMap_TissueX$Loss.q)
  GainLoss.p.q.DepMap_TissueX$Whole.Mean<-(GainLoss.p.q.DepMap_TissueX$Gain - GainLoss.p.q.DepMap_TissueX$Loss)/(GainLoss.p.q.DepMap_TissueX$Gain + GainLoss.p.q.DepMap_TissueX$Loss)
  
  intermediatek<- GainLoss.p.q.DepMap_TissueX[c(9,10,12,11)]
  intermediatek$Chrm<- factor(intermediatek$Chrm, levels= intermediatek$Chrm)
  
  intermediate_meltk<- melt(intermediatek)
  
  intermediatek_meltp<- subset(intermediate_meltk, variable %in% c("Split.MeanP", "Whole.Mean") ) 
  intermediatek_meltp$Chrm<- paste0(intermediatek_meltp$Chrm, "p")
  intermediatek_meltp$variable<- str_replace(intermediatek_meltp$variable, "Split.MeanP", "Split.Mean")
  intermediatek_meltq<-subset(intermediate_meltk, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
  intermediatek_meltq$Chrm<- paste0(intermediatek_meltq$Chrm, "q")
  intermediatek_meltq$variable<- str_replace(intermediatek_meltq$variable, "Split.MeanQ", "Split.Mean")
  
  intermediatek_melt2<-rbind(intermediatek_meltp, intermediatek_meltq)
  intermediatek_melt2$Chrm<- factor(intermediatek_melt2$Chrm, 
                                    levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                              "16q","16p","12q","12p","11q","11p","10q","10p",
                                              "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                              "4q","4p","3q","3p","2q","2p","1q","1p") )
  
  
  # Saving in pdf format

  print(ggplot(intermediatek_melt2, aes(y=Chrm, x=variable, 
                                  fill= value))+
    geom_tile()+
    ggtitle(paste("DepMap Arm specifc gain:", Tissue)) +
    scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                         name="DepMap\nChrm. Change") +
    theme_classic()
  )
  
  # shutting off the pdf process
  
  GainLoss.p.q.DepMap_TissueX$Tissue<- Tissue
  GainLoss.p.q.DepMap_All<- rbind(GainLoss.p.q.DepMap_All, GainLoss.p.q.DepMap_TissueX) 
  
  }
}
dev.off()
write.csv(GainLoss.p.q.DepMap_All, "DepMap.GainLoss.p.q_All.csv")



# Now for TCGA All samples
TCGATissues<- rownames(table(TCGA_Sample$CANCER_TYPE)) # get TCGA tissue types 

# set up dataframe 
GainLoss.p.q.TCGA_All<- data.frame()

pdf(paste0("/gpfs/gibbs/project/sheltzer/kms293/DepMap Chromosome Aneuploid Frequency/plot.TCGA.Split.Whole_Tissues.pdf"), 
    width=5, height=5) #make PDF# 

for (i in 1:length(TCGATissues)){
  Tissue<- TCGATissues[i]
Tissue.TCGA<- subset(TCGA_Sample, CANCER_TYPE== Tissue)$SAMPLE_ID

Arm_Call_Scores_TissueX<- subset(TCGA_Aneuploidy, Sample %in% Tissue.TCGA)

if (length(Arm_Call_Scores_TissueX$Sample) > 10){ 
  
# TCGA chromosome arm data 
MergeChrmTCGA_TissueX<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_TissueX$X1p, Arm_Call_Scores_TissueX$X1q),
  Chrm2 = paste0(Arm_Call_Scores_TissueX$X2p, Arm_Call_Scores_TissueX$X2q),
  Chrm3 = paste0(Arm_Call_Scores_TissueX$X3p, Arm_Call_Scores_TissueX$X3q),
  Chrm4 = paste0(Arm_Call_Scores_TissueX$X4p, Arm_Call_Scores_TissueX$X4q),
  Chrm5 = paste0(Arm_Call_Scores_TissueX$X5p, Arm_Call_Scores_TissueX$X5q),
  Chrm6 = paste0(Arm_Call_Scores_TissueX$X6p, Arm_Call_Scores_TissueX$X6q),
  Chrm7 = paste0(Arm_Call_Scores_TissueX$X7p, Arm_Call_Scores_TissueX$X7q),
  Chrm8 = paste0(Arm_Call_Scores_TissueX$X8p, Arm_Call_Scores_TissueX$X8q),
  Chrm9 = paste0(Arm_Call_Scores_TissueX$X9p, Arm_Call_Scores_TissueX$X9q),
  Chrm10 = paste0(Arm_Call_Scores_TissueX$X10p, Arm_Call_Scores_TissueX$X10q),
  Chrm11 = paste0(Arm_Call_Scores_TissueX$X11p, Arm_Call_Scores_TissueX$X11q),
  Chrm12 = paste0(Arm_Call_Scores_TissueX$X12p, Arm_Call_Scores_TissueX$X12q),
  Chrm16 = paste0(Arm_Call_Scores_TissueX$X16p, Arm_Call_Scores_TissueX$X16q),
  Chrm17 = paste0(Arm_Call_Scores_TissueX$X17p, Arm_Call_Scores_TissueX$X17q),
  Chrm18 = paste0(Arm_Call_Scores_TissueX$X18p, Arm_Call_Scores_TissueX$X18q),
  Chrm19 = paste0(Arm_Call_Scores_TissueX$X19p, Arm_Call_Scores_TissueX$X19q),
  Chrm20 = paste0(Arm_Call_Scores_TissueX$X20p, Arm_Call_Scores_TissueX$X20q)
)


GainLoss.p.q.TGCA_TissueX<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA_TissueX[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA_TissueX[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA_TissueX[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA_TissueX[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA_TissueX[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA_TissueX[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA_TissueX[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA_TissueX[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA_TissueX<- rbind(GainLoss.p.q.TGCA_TissueX, x)
}
rownames(GainLoss.p.q.TGCA_TissueX)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA_TissueX)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA_TissueX$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA_TissueX$Split.MeanP<-(GainLoss.p.q.TGCA_TissueX$Gain.p - GainLoss.p.q.TGCA_TissueX$Loss.p)/(GainLoss.p.q.TGCA_TissueX$Gain.p + GainLoss.p.q.TGCA_TissueX$Loss.p)
GainLoss.p.q.TGCA_TissueX$Split.MeanQ<-(GainLoss.p.q.TGCA_TissueX$Gain.q - GainLoss.p.q.TGCA_TissueX$Loss.q)/(GainLoss.p.q.TGCA_TissueX$Gain.q + GainLoss.p.q.TGCA_TissueX$Loss.q)
GainLoss.p.q.TGCA_TissueX$Whole.Mean<-(GainLoss.p.q.TGCA_TissueX$Gain - GainLoss.p.q.TGCA_TissueX$Loss)/(GainLoss.p.q.TGCA_TissueX$Gain + GainLoss.p.q.TGCA_TissueX$Loss)


intermediate2k<- GainLoss.p.q.TGCA_TissueX[c(9,10,12,11)]
intermediate2k$Chrm<- factor(intermediate2k$Chrm, levels= intermediate2k$Chrm)
intermediate2k_melt<- melt(intermediate2k)

intermediate2k_meltp<- subset(intermediate2k_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2k_meltp$Chrm<- paste0(intermediate2k_meltp$Chrm, "p")
intermediate2k_meltp$variable<- str_replace(intermediate2k_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2k_meltq<-subset(intermediate2k_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2k_meltq$Chrm<- paste0(intermediate2k_meltq$Chrm, "q")
intermediate2k_meltq$variable<- str_replace(intermediate2k_meltq$variable, "Split.MeanQ", "Split.Mean")

intermediate2k_melt2<-rbind(intermediate2k_meltp, intermediate2k_meltq)
intermediate2k_melt2$Chrm<- factor(intermediate2k_melt2$Chrm, 
                                   levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                             "16q","16p","12q","12p","11q","11p","10q","10p",
                                             "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                             "4q","4p","3q","3p","2q","2p","1q","1p") )

# Saving in pdf format

print( #Add graph to PDF
ggplot(intermediate2k_melt2, aes(y=Chrm, x=variable, 
                                 fill= value))+
  geom_tile()+
  ggtitle(paste("TCGA Arm specifc gain: ", Tissue))+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="TCGA\nChrm. Change") +
  theme_classic()
 )


GainLoss.p.q.TGCA_TissueX$Tissue<- Tissue
GainLoss.p.q.TCGA_All<- rbind(GainLoss.p.q.TCGA_All, GainLoss.p.q.TGCA_TissueX) 

} 
} 
dev.off()
dev.off()

write.csv(GainLoss.p.q.TCGA_All, "TCGA.GainLoss.p.q_All.csv")

subset(GainLoss.p.q.TCGA_All, Tissue == "Pancreatic Cancer")



# now for MSK per tissue type: 

Tissue_MSK<- rownames(table(MSK_Info$`Cancer Type`))

# set up dataframe 
GainLoss.p.q.MSK_All<- data.frame()

pdf(paste0("/gpfs/gibbs/project/sheltzer/kms293/DepMap Chromosome Aneuploid Frequency/plot.MSK.Split.Whole_Tissue.pdf"), width=5, height=5) 

for (i in 1:length(Tissue_MSK)){
  Tissue<- Tissue_MSK[i]
  Tissue.MSK<- subset(MSK_Info, `Cancer Type`== Tissue)$`Sample ID`
  
  MSK_Aneuploidy_TissueX<- subset(MSK_Aneuploidy, SAMPLE_ID %in% Tissue.MSK)
  
  
  if (length(MSK_Aneuploidy_TissueX$SAMPLE_ID) > 10){ 

# TCGA chromosome arm data
MergeChrmMSK_TissueX<- data.frame(
  Chrm1 = paste0(MSK_Aneuploidy_TissueX$X1p, MSK_Aneuploidy_TissueX$X1q),
  Chrm2 = paste0(MSK_Aneuploidy_TissueX$X2p, MSK_Aneuploidy_TissueX$X2q),
  Chrm3 = paste0(MSK_Aneuploidy_TissueX$X3p, MSK_Aneuploidy_TissueX$X3q),
  Chrm4 = paste0(MSK_Aneuploidy_TissueX$X4p, MSK_Aneuploidy_TissueX$X4q),
  Chrm5 = paste0(MSK_Aneuploidy_TissueX$X5p, MSK_Aneuploidy_TissueX$X5q),
  Chrm6 = paste0(MSK_Aneuploidy_TissueX$X6p, MSK_Aneuploidy_TissueX$X6q),
  Chrm7 = paste0(MSK_Aneuploidy_TissueX$X7p, MSK_Aneuploidy_TissueX$X7q),
  Chrm8 = paste0(MSK_Aneuploidy_TissueX$X8p, MSK_Aneuploidy_TissueX$X8q),
  Chrm9 = paste0(MSK_Aneuploidy_TissueX$X9p, MSK_Aneuploidy_TissueX$X9q),
  Chrm10 = paste0(MSK_Aneuploidy_TissueX$X10p, MSK_Aneuploidy_TissueX$X10q),
  Chrm11 = paste0(MSK_Aneuploidy_TissueX$X11p, MSK_Aneuploidy_TissueX$X11q),
  Chrm12 = paste0(MSK_Aneuploidy_TissueX$X12p, MSK_Aneuploidy_TissueX$X12q),
  Chrm16 = paste0(MSK_Aneuploidy_TissueX$X16p, MSK_Aneuploidy_TissueX$X16q),
  Chrm17 = paste0(MSK_Aneuploidy_TissueX$X17p, MSK_Aneuploidy_TissueX$X17q),
  Chrm18 = paste0(MSK_Aneuploidy_TissueX$X18p, MSK_Aneuploidy_TissueX$X18q),
  Chrm19 = paste0(MSK_Aneuploidy_TissueX$X19p, MSK_Aneuploidy_TissueX$X19q),
  Chrm20 = paste0(MSK_Aneuploidy_TissueX$X20p, MSK_Aneuploidy_TissueX$X20q)
)


GainLoss.p.q.MSK.TissueX<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmMSK_TissueX[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmMSK_TissueX[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmMSK_TissueX[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmMSK_TissueX[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmMSK_TissueX[,i] %in% c("11"))), 
        length(which(MergeChrmMSK_TissueX[,i] %in% c("-1-1"))), 
        length(which(MergeChrmMSK_TissueX[,i] %in% c("00"))), 
        
        length(which(MergeChrmMSK_TissueX[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.MSK.TissueX<- rbind(GainLoss.p.q.MSK.TissueX, x)
}
rownames(GainLoss.p.q.MSK.TissueX)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.MSK.TissueX)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.MSK.TissueX$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.MSK.TissueX$Split.MeanP<-(GainLoss.p.q.MSK.TissueX$Gain.p - GainLoss.p.q.MSK.TissueX$Loss.p)/(GainLoss.p.q.MSK.TissueX$Gain.p + GainLoss.p.q.MSK.TissueX$Loss.p)
GainLoss.p.q.MSK.TissueX$Split.MeanQ<-(GainLoss.p.q.MSK.TissueX$Gain.q - GainLoss.p.q.MSK.TissueX$Loss.q)/(GainLoss.p.q.MSK.TissueX$Gain.q + GainLoss.p.q.MSK.TissueX$Loss.q)
GainLoss.p.q.MSK.TissueX$Whole.Mean<-(GainLoss.p.q.MSK.TissueX$Gain - GainLoss.p.q.MSK.TissueX$Loss)/(GainLoss.p.q.MSK.TissueX$Gain + GainLoss.p.q.MSK.TissueX$Loss)

intermediate3k<- GainLoss.p.q.MSK.TissueX[c(9,10,12,11)]
intermediate3k$Chrm<- factor(intermediate3k$Chrm, levels= intermediate3k$Chrm)

intermediate3k_melt<- melt(intermediate3k)

intermediate3k_meltp<- subset(intermediate3k_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate3k_meltp$Chrm<- paste0(intermediate3k_meltp$Chrm, "p")
intermediate3k_meltp$variable<- str_replace(intermediate3k_meltp$variable, "Split.MeanP", "Split.Mean")

intermediate3k_meltq<-subset(intermediate3k_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate3k_meltq$Chrm<- paste0(intermediate3k_meltq$Chrm, "q")
intermediate3k_meltq$variable<- str_replace(intermediate3k_meltq$variable, "Split.MeanQ", "Split.Mean")

intermediate3k_melt2<-rbind(intermediate3k_meltp, intermediate3k_meltq)
intermediate3k_melt2$Chrm<- factor(intermediate3k_melt2$Chrm, 
                                   levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                             "16q","16p","12q","12p","11q","11p","10q","10p",
                                             "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                             "4q","4p","3q","3p","2q","2p","1q","1p") )


# Saving in pdf format
print(
ggplot(intermediate3k_melt2, aes(y=Chrm, x=variable, 
                                 fill= value))+
  geom_tile()+
  ggtitle(paste("MSK Arm specifc gain: ", Tissue))+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="MSK\nChrm. Change") +
  theme_classic()
)


GainLoss.p.q.MSK.TissueX$Tissue<- Tissue
GainLoss.p.q.MSK_All<- rbind(GainLoss.p.q.MSK_All, GainLoss.p.q.MSK.TissueX) 

  } 
} 
dev.off()
dev.off()

write.csv(GainLoss.p.q.MSK_All, "MSK.GainLoss.p.q_All.csv")


#### Plot p gain vs whole chrm vs q gain: Top 20 mutations TCGA #####


ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)
genesOfFocus <- c(
  "TP53", "PIK3CA", "LRP1B", "KRAS", "APC", "FAT4", "KMT2D", "KMT2C", "BRAF", "ARID1A", 
  "FAT1", "PTEN", "ATM", "ZFHX3", "CREBBP", "GRIN2A", "NF1", "PDE4DIP", "PTPRT", "TRRAP", 
  "ERBB4", "KMT2A", "RB1", "BRCA2", "UBR5", "NOTCH1", "MTOR", "MED12", "CTNNB1", "EGFR"
)

GainLoss.p.q.TGCA_PerMutation<- data.frame() # set up dataframe
# make pdf
# now for MSK per tissue type: 

pdf(paste0("/gpfs/gibbs/project/sheltzer/kms293/DepMap Chromosome Aneuploid Frequency/plot.TCGA.Split.Whole_Mutation.pdf"), 
    width=5, height=5) 

for (i in 1:length(genesOfFocus)){

GeneX<- genesOfFocus[i]
TCGA_GeneMut<- subset(TCGA_Mutation, Hugo_Symbol == GeneX & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_GeneWT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_GeneMut])

Arm_Call_Scores_GeneWT<- subset(TCGA_Aneuploidy, Sample %in% TCGA_GeneWT)

if(length(Arm_Call_Scores_GeneWT$Sample)>10){

# TCGA chromosome arm data GeneWT
MergeChrmTCGA_GeneWT<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_GeneWT$X1p, Arm_Call_Scores_GeneWT$X1q),
  Chrm2 = paste0(Arm_Call_Scores_GeneWT$X2p, Arm_Call_Scores_GeneWT$X2q),
  Chrm3 = paste0(Arm_Call_Scores_GeneWT$X3p, Arm_Call_Scores_GeneWT$X3q),
  Chrm4 = paste0(Arm_Call_Scores_GeneWT$X4p, Arm_Call_Scores_GeneWT$X4q),
  Chrm5 = paste0(Arm_Call_Scores_GeneWT$X5p, Arm_Call_Scores_GeneWT$X5q),
  Chrm6 = paste0(Arm_Call_Scores_GeneWT$X6p, Arm_Call_Scores_GeneWT$X6q),
  Chrm7 = paste0(Arm_Call_Scores_GeneWT$X7p, Arm_Call_Scores_GeneWT$X7q),
  Chrm8 = paste0(Arm_Call_Scores_GeneWT$X8p, Arm_Call_Scores_GeneWT$X8q),
  Chrm9 = paste0(Arm_Call_Scores_GeneWT$X9p, Arm_Call_Scores_GeneWT$X9q),
  Chrm10 = paste0(Arm_Call_Scores_GeneWT$X10p, Arm_Call_Scores_GeneWT$X10q),
  Chrm11 = paste0(Arm_Call_Scores_GeneWT$X11p, Arm_Call_Scores_GeneWT$X11q),
  Chrm12 = paste0(Arm_Call_Scores_GeneWT$X12p, Arm_Call_Scores_GeneWT$X12q),
  Chrm16 = paste0(Arm_Call_Scores_GeneWT$X16p, Arm_Call_Scores_GeneWT$X16q),
  Chrm17 = paste0(Arm_Call_Scores_GeneWT$X17p, Arm_Call_Scores_GeneWT$X17q),
  Chrm18 = paste0(Arm_Call_Scores_GeneWT$X18p, Arm_Call_Scores_GeneWT$X18q),
  Chrm19 = paste0(Arm_Call_Scores_GeneWT$X19p, Arm_Call_Scores_GeneWT$X19q),
  Chrm20 = paste0(Arm_Call_Scores_GeneWT$X20p, Arm_Call_Scores_GeneWT$X20q)
)


#MergeChrmTCGA_GeneWT
GainLoss.p.q.TGCA_GeneWT<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA_GeneWT[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA_GeneWT[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA_GeneWT<- rbind(GainLoss.p.q.TGCA_GeneWT, x)
}
rownames(GainLoss.p.q.TGCA_GeneWT)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA_GeneWT)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA_GeneWT$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA_GeneWT$Split.MeanP<-(GainLoss.p.q.TGCA_GeneWT$Gain.p - GainLoss.p.q.TGCA_GeneWT$Loss.p)/
  (GainLoss.p.q.TGCA_GeneWT$Gain.p + GainLoss.p.q.TGCA_GeneWT$Loss.p)
GainLoss.p.q.TGCA_GeneWT$Split.MeanQ<-(GainLoss.p.q.TGCA_GeneWT$Gain.q - GainLoss.p.q.TGCA_GeneWT$Loss.q)/
  (GainLoss.p.q.TGCA_GeneWT$Gain.q + GainLoss.p.q.TGCA_GeneWT$Loss.q)
GainLoss.p.q.TGCA_GeneWT$Whole.Mean<-(GainLoss.p.q.TGCA_GeneWT$Gain - GainLoss.p.q.TGCA_GeneWT$Loss)/
  (GainLoss.p.q.TGCA_GeneWT$Gain + GainLoss.p.q.TGCA_GeneWT$Loss)

intermediate2GeneWT<- GainLoss.p.q.TGCA_GeneWT[c(9,10,12,11)]
intermediate2GeneWT$Chrm<- factor(intermediate2GeneWT$Chrm, levels= intermediate2GeneWT$Chrm)

intermediate2GeneWT_melt<- melt(intermediate2GeneWT)

# reformat into two rows: whole vs split: 
intermediate2GeneWT_meltp<- subset(intermediate2GeneWT_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2GeneWT_meltp$Chrm<- paste0(intermediate2GeneWT_meltp$Chrm, "p")
intermediate2GeneWT_meltp$variable<- str_replace(intermediate2GeneWT_meltp$variable, "Split.MeanP", "Split.Mean")

intermediate2GeneWT_meltq<-subset(intermediate2GeneWT_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2GeneWT_meltq$Chrm<- paste0(intermediate2GeneWT_meltq$Chrm, "q")
intermediate2GeneWT_meltq$variable<- str_replace(intermediate2GeneWT_meltq$variable, "Split.MeanQ", "Split.Mean")

intermediate2GeneWT_melt2<-rbind(intermediate2GeneWT_meltp, intermediate2GeneWT_meltq)
intermediate2GeneWT_melt2$Chrm<- factor(intermediate2GeneWT_melt2$Chrm, 
                                        levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                                  "16q","16p","12q","12p","11q","11p","10q","10p",
                                                  "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                                  "4q","4p","3q","3p","2q","2p","1q","1p") )

print(
  ggplot(intermediate2GeneWT_melt2, aes(y=Chrm, x=variable, 
                                      fill= value))+
  geom_tile()+
  ggtitle(paste("TCGA ", GeneX,"WT arm specifc gain"))+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
)
#5x5 plot.TCGA.Split.Whole_GeneWT.pdf

GainLoss.p.q.TGCA_GeneWT$Gene<- paste(GeneX, "-WT")
GainLoss.p.q.TGCA_PerMutation<- rbind(GainLoss.p.q.TGCA_PerMutation, GainLoss.p.q.TGCA_GeneWT)



## Now for Gene Mutant: 
Arm_Call_Scores_GeneMut<- subset(TCGA_Aneuploidy, Sample %in% TCGA_GeneMut)

if(length(Arm_Call_Scores_GeneMut$Sample) >10){
  
# TCGA chromosome arm data GeneMut
MergeChrmTCGA_GeneMut<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_GeneMut$X1p, Arm_Call_Scores_GeneMut$X1q),
  Chrm2 = paste0(Arm_Call_Scores_GeneMut$X2p, Arm_Call_Scores_GeneMut$X2q),
  Chrm3 = paste0(Arm_Call_Scores_GeneMut$X3p, Arm_Call_Scores_GeneMut$X3q),
  Chrm4 = paste0(Arm_Call_Scores_GeneMut$X4p, Arm_Call_Scores_GeneMut$X4q),
  Chrm5 = paste0(Arm_Call_Scores_GeneMut$X5p, Arm_Call_Scores_GeneMut$X5q),
  Chrm6 = paste0(Arm_Call_Scores_GeneMut$X6p, Arm_Call_Scores_GeneMut$X6q),
  Chrm7 = paste0(Arm_Call_Scores_GeneMut$X7p, Arm_Call_Scores_GeneMut$X7q),
  Chrm8 = paste0(Arm_Call_Scores_GeneMut$X8p, Arm_Call_Scores_GeneMut$X8q),
  Chrm9 = paste0(Arm_Call_Scores_GeneMut$X9p, Arm_Call_Scores_GeneMut$X9q),
  Chrm10 = paste0(Arm_Call_Scores_GeneMut$X10p, Arm_Call_Scores_GeneMut$X10q),
  Chrm11 = paste0(Arm_Call_Scores_GeneMut$X11p, Arm_Call_Scores_GeneMut$X11q),
  Chrm12 = paste0(Arm_Call_Scores_GeneMut$X12p, Arm_Call_Scores_GeneMut$X12q),
  Chrm16 = paste0(Arm_Call_Scores_GeneMut$X16p, Arm_Call_Scores_GeneMut$X16q),
  Chrm17 = paste0(Arm_Call_Scores_GeneMut$X17p, Arm_Call_Scores_GeneMut$X17q),
  Chrm18 = paste0(Arm_Call_Scores_GeneMut$X18p, Arm_Call_Scores_GeneMut$X18q),
  Chrm19 = paste0(Arm_Call_Scores_GeneMut$X19p, Arm_Call_Scores_GeneMut$X19q),
  Chrm20 = paste0(Arm_Call_Scores_GeneMut$X20p, Arm_Call_Scores_GeneMut$X20q)
)


#MergeChrmTCGA_GeneMut
GainLoss.p.q.TGCA_GeneMut<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA_GeneMut[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA_GeneMut[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA_GeneMut<- rbind(GainLoss.p.q.TGCA_GeneMut, x)
}
rownames(GainLoss.p.q.TGCA_GeneMut)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA_GeneMut)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA_GeneMut$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA_GeneMut$Split.MeanP<-(GainLoss.p.q.TGCA_GeneMut$Gain.p - GainLoss.p.q.TGCA_GeneMut$Loss.p)/
  (GainLoss.p.q.TGCA_GeneMut$Gain.p + GainLoss.p.q.TGCA_GeneMut$Loss.p)
GainLoss.p.q.TGCA_GeneMut$Split.MeanQ<-(GainLoss.p.q.TGCA_GeneMut$Gain.q - GainLoss.p.q.TGCA_GeneMut$Loss.q)/
  (GainLoss.p.q.TGCA_GeneMut$Gain.q + GainLoss.p.q.TGCA_GeneMut$Loss.q)
GainLoss.p.q.TGCA_GeneMut$Whole.Mean<-(GainLoss.p.q.TGCA_GeneMut$Gain - GainLoss.p.q.TGCA_GeneMut$Loss)/
  (GainLoss.p.q.TGCA_GeneMut$Gain + GainLoss.p.q.TGCA_GeneMut$Loss)

intermediate2GeneMut<- GainLoss.p.q.TGCA_GeneMut[c(9,10,12,11)]
intermediate2GeneMut$Chrm<- factor(intermediate2GeneMut$Chrm, levels= intermediate2GeneMut$Chrm)

intermediate2GeneMut_melt<- melt(intermediate2GeneMut)

# reformat into two rows: whole vs split: 
intermediate2GeneMut_meltp<- subset(intermediate2GeneMut_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2GeneMut_meltp$Chrm<- paste0(intermediate2GeneMut_meltp$Chrm, "p")
intermediate2GeneMut_meltp$variable<- str_replace(intermediate2GeneMut_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2GeneMut_meltq<-subset(intermediate2GeneMut_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2GeneMut_meltq$Chrm<- paste0(intermediate2GeneMut_meltq$Chrm, "q")
intermediate2GeneMut_meltq$variable<- str_replace(intermediate2GeneMut_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate2GeneMut_melt2<-rbind(intermediate2GeneMut_meltp, intermediate2GeneMut_meltq)
intermediate2GeneMut_melt2$Chrm<- factor(intermediate2GeneMut_melt2$Chrm, 
                                         levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                                   "16q","16p","12q","12p","11q","11p","10q","10p",
                                                   "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                                   "4q","4p","3q","3p","2q","2p","1q","1p") )

plot(
  ggplot(intermediate2GeneMut_melt2, aes(y=Chrm, x=variable, 
                                       fill= value))+
  geom_tile()+
  ggtitle("TCGA GeneMut arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
)
#5x5 plot.TCGA.Split.Whole_GeneMut.pdf


GainLoss.p.q.TGCA_GeneMut$Gene<- paste(GeneX, "-Mutant")
GainLoss.p.q.TGCA_PerMutation<- rbind(GainLoss.p.q.TGCA_PerMutation, GainLoss.p.q.TGCA_GeneMut)


    } 
  }
}
dev.off()
dev.off()


write.csv(GainLoss.p.q.TGCA_PerMutation, "TCGA.GainLoss.p.q_Mutants.csv")


subset(GainLoss.p.q.TGCA_PerMutation,Gene == "ATR -Mutant")



#### Plot survival per Low/High p-q splitting: TCGA #### 
# Calculate percent p-q splitting per samples

# For all samples, find average percent p-q split chromosomes, survival curve low vs high (all)
# Per tissue type, find average percent p-q split chromosomes, survival curve low vs high 
# for each mesocentric chromosome, survival curve split vs unsplit vs not aneuploid


# Count aneuploidy 
# count split & whole chromosomes 
count_Whole <- function(row) {  sum(row %in% c("11", "-1-1"))}
count_Split <- function(row) {  sum(row %in% c("10", "-10", "01", "0-1", "1-1", "-11")) }

MergeChrmTCGA$Aneu.WholeChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Whole)
MergeChrmTCGA$Aneu.SplitChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Split)
MergeChrmTCGA$PercentSplit<- MergeChrmTCGA$Aneu.SplitChrm/(MergeChrmTCGA$Aneu.SplitChrm + MergeChrmTCGA$Aneu.WholeChrm)


TCGA_Aneu.Split<- TCGA_Aneuploidy
TCGA_Aneu.Split<- cbind(TCGA_Aneu.Split, MergeChrmTCGA)
TCGA_Aneu.Split$SumAneu <- rowSums(abs(TCGA_Aneu.Split[,14:52]), na.rm=TRUE)

TCGA_Aneu.Split


# Does percent splitting correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= TCGA_Aneu.Split$SumAneu, y= TCGA_Aneu.Split$PercentSplit))+
  geom_point()+
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.TCGA.Split.TotanAneu.pdf

x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$PercentSplit)
x
# Cor = -0.3273004
# p-value = 3.149759e-224



# Does percent splitting increase with genome doubling? 
# no, decreases with genome doubling
TCGA_Aneu.Split$Genome_doublings <- factor(TCGA_Aneu.Split$Genome_doublings, levels= c(0,1,2))
ggplot(TCGA_Aneu.Split, aes(x= Genome_doublings, y= PercentSplit))+
  geom_boxplot()+
  theme_classic()
# plot.TCGA.Split.GenomeDoubling.pdf

x<- t.test(subset(TCGA_Aneu.Split,Genome_doublings==0)$PercentSplit, 
       subset(TCGA_Aneu.Split,Genome_doublings==1)$PercentSplit )
# 5.295384e-59
# no doubling: 0.59
# genome doubling =1: 0.47

x<- t.test(subset(TCGA_Aneu.Split,Genome_doublings==0)$PercentSplit, 
           subset(TCGA_Aneu.Split,Genome_doublings==2)$PercentSplit )
# 4.797421e-37
# no doubling: 0.59
# genome doubling =2: 0.427



# Merge data to get more info and about patients
TCGA_Patient_Aneu.Split<- merge(TCGA_Aneu.Split, TCGA_Sample[, c(1,2,4, 13)], 
                                by.x= "Sample", by.y= "SAMPLE_ID")

TCGA_Patient_Aneu.Split<- merge(y= TCGA_Patient, x= TCGA_Patient_Aneu.Split, 
                                by.y= "PATIENT_ID", by.x= "PATIENT_ID")


# Does percent splitting increase with Metastasis? 
# Metastatic cells are almost all Melanoma cancer (melanoma) 
# No difference in the limited melanoma samples

TCGA_Patient_Aneu.Split.Melanoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Melanoma")
ggplot(TCGA_Patient_Aneu.Split.Melanoma, aes(x= SAMPLE_TYPE, y= PercentSplit))+
  geom_boxplot()+
  theme_classic()
# plot.TCGA.Split.Primary.pdf

x<- t.test(subset(TCGA_Patient_Aneu.Split.Melanoma,SAMPLE_TYPE=="Primary")$PercentSplit, 
           subset(TCGA_Patient_Aneu.Split.Melanoma,SAMPLE_TYPE=="Metastasis")$PercentSplit )
x
# p= 0.2469 NS
# Melanoma primary: 0.488
# Melanoma Metastasis: 0.445



# Plot high vs low splitting cells survival curve
median(TCGA_Patient_Aneu.Split$PercentSplit, na.rm=TRUE) # 0.5
# Average of 54% of two-sided chromosomes are split. 


# TCGA  Survival High vs low p-q splitting: (NO BRAIN) 
TCGA_Patient_Aneu.Split_noBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in% c("Glioblastoma", "Glioma"))
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_noBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TCGA survival (no Brain):\n High vs low p-q split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Split25_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_noBrain)
# PercentSplit > 0.25=FALSE 1771    460  116.8   104.6   172.2.  -> median 116.8
# PercentSplit > 0.25=TRUE  6128   2103   70.1    65.5    77.1.  -> median 70.1
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_noBrain)
x$pvalue
# p-value = 3.248365e-12


# TCGA  Survival High vs low p-q splitting: (Glioblastoma) 
TCGA_Patient_Aneu.Split_Glioblastoma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioblastoma"))
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Glioblastoma) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TCGA survival (Glioblastoma):\n High vs low p-q split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Split25_Glioblastoma.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Glioblastoma)
#                             n events median 0.95LCL 0.95UCL
# PercentSplit > 0.25=FALSE 356    302   13.6    12.2    15.0
# PercentSplit > 0.25=TRUE  199    155   14.9    14.0    16.7
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Glioblastoma)
x$pvalue
# p-value = 0.001562032


# TCGA  Survival High vs low p-q splitting: (Glioma) 
TCGA_Patient_Aneu.Split_Glioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE %in% c("Glioma"))
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Glioma) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TCGA survival (Glioma):\n High vs low p-q split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.All.Split25_Glioma.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Glioma)
#                             n events median 0.95LCL 0.95UCL
# PercentSplit > 0.25=FALSE 356    302   13.6    12.2    15.0
# PercentSplit > 0.25=TRUE  199    155   14.9    14.0    16.7
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Glioma)
x$pvalue
# p-value = 2.723635e-08



# Find tissue types that have more than average % split dependency 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, 
         data = subset(TCGA_Patient_Aneu.Split, Type == "UVM"))
# GBM p-value: 8e-6    # more split: longer survival
# LGG p = 1e-8         # more split: longer survival
# LAML p = 0.0168      # LESS split: longer survival 
# LUSC p=0.01538       # more split: longer survival 
# READ p-value =0.0283 # LESS split: longer survival 


# Plot high vs low splitting cells survival curve: Per tissue type
TCGA_Patient_Aneu.Split_Tissue<- subset(TCGA_Patient_Aneu.Split, Type == "LGG")
median(TCGA_Patient_Aneu.Split_Tissue$PercentSplit, na.rm=TRUE) 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.25, data = TCGA_Patient_Aneu.Split_Tissue) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "LGG: High vs low splitting", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.Tissue_split50.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.5, data = TCGA_Patient_Aneu.Split_Tissue)
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ PercentSplit> 0.5, data = TCGA_Patient_Aneu.Split_Tissue)
x$pvalue



# Plot high vs low aneuploid cells survival curve
mean(TCGA_Patient_Aneu.Split$AneuploidyScore.AS., na.rm=TRUE) # 10.008

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ SumAneu> 5, data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.Aneuploidy5.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ SumAneu> 5, data = TCGA_Patient_Aneu.Split)
# Median survival: low aneuploid: 121 months. 
# Median survival: high aneuploid: 58 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ SumAneu> 5, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 1.368787e-49



##### Plot survival for split vs neutral vs whole aneuploid, per chromosomes (TCGA):  #####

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
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 88.9 months. 
# Median survival: p-q split: 89.1 months. 
# Median survival: Whole chrm: 101.8  months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole)
# p = NS 


# Plot high vs low splitting cells survival curve: chrm 2
TCGA_Patient_Aneu.Split$chrm2Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm9)){
  if(TCGA_Patient_Aneu.Split$Chrm2[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm2Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm2[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm2Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm2[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm2Split[i]<- "p-q split"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 2 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm2.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 90.1 months. 
# Median survival: p-q split: 52.3  months. 
# Median survival: Whole chrm:  92.4 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 0.0002320674
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm2Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvWhole)
# p = 3e-04 


# Plot high vs low splitting cells survival curve: chrm 3
TCGA_Patient_Aneu.Split$chrm3Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm3)){
  if(TCGA_Patient_Aneu.Split$Chrm3[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm3Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm3[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm3Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm3[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm3Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 3 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm3.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 103.3 months. 
# Median survival: p-q split: 62.9 months. 
# Median survival: Whole chrm: 79.6 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 3.009088e-11
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm3Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvWhole)
# p = 7e-04 


# Plot high vs low splitting cells survival curve: chrm 4
TCGA_Patient_Aneu.Split$chrm4Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm9)){
  if(TCGA_Patient_Aneu.Split$Chrm4[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm4Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm4[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm4Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm4[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm4Split[i]<- "p-q split"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 4 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm4.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 94.2 months. 
# Median survival: p-q split: 50.9  months. 
# Median survival: Whole chrm:  63.0 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 1.817866e-15
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm4Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvWhole)
# p = 0.008 



# Plot high vs low splitting cells survival curve: chrm 5
TCGA_Patient_Aneu.Split$chrm5Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm5)){
  if(TCGA_Patient_Aneu.Split$Chrm5[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm5Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm5[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm5Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm5[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm5Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm5.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 97.7 months. 
# Median survival: p-q split: 53.5 months. 
# Median survival: Whole chrm: 114.7  months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 4.463711e-16
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm5Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole)
# p = 3e-10 


# Plot high vs low splitting cells survival curve: chrm 6
TCGA_Patient_Aneu.Split$chrm6Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm6)){
  if(TCGA_Patient_Aneu.Split$Chrm6[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm6Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm6[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm6Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm6[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm6Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 6 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm6.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 100 months. 
# Median survival: p-q split: 61.3 months. 
# Median survival: Whole chrm: 69.2 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 2.494518e-08
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm6Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvWhole)
# p= NS



# Plot high vs low splitting cells survival curve: chrm 7
TCGA_Patient_Aneu.Split$chrm7Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm9)){
  if(TCGA_Patient_Aneu.Split$Chrm7[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm7Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm7[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm7Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm7[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm7Split[i]<- "p-q split"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 7 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm7.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 107.1 months. 
# Median survival: p-q split: 52.3  months. 
# Median survival: Whole chrm:  51.9 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 4.713881e-48
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm7Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole)
# p = NS


# Plot high vs low splitting cells survival curve: chrm 8
TCGA_Patient_Aneu.Split$chrm8Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm8)){
  if(TCGA_Patient_Aneu.Split$Chrm8[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm8Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm8[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm8Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm8[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm8Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 8 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm8.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 97.9 months. 
# Median survival: p-q split: 61.9 months. 
# Median survival: Whole chrm: 94.5 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 2.9227e-09
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm8Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvWhole)
# p = 5e-05


# Plot high vs low splitting cells survival curve: chrm 9
TCGA_Patient_Aneu.Split$chrm9Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm9)){
  if(TCGA_Patient_Aneu.Split$Chrm9[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm9Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm9[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm9Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm9[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm9Split[i]<- "p-q split"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 9 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm9.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 114.8 months. 
# Median survival: p-q split: 49.0  months. 
# Median survival: Whole chrm:  61.6 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 1.757488e-47
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm9Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvWhole)
# p = 0.001


# Plot high vs low splitting cells survival curve: chrm 10
TCGA_Patient_Aneu.Split$chrm10Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm10)){
  if(TCGA_Patient_Aneu.Split$Chrm10[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm10Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm10[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm10Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm10[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm10Split[i]<- "p-q split"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm10.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 107.1 months. 
# Median survival: p-q split: 57.1  months. 
# Median survival: Whole chrm:  40.5 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 1.131536e-67
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvWhole)
# p = 0.003



# Plot high vs low splitting cells survival curve: chrm 11
TCGA_Patient_Aneu.Split$chrm11Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm11)){
  if(TCGA_Patient_Aneu.Split$Chrm11[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm11Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm11[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm11Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm11[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm11Split[i]<- "p-q split"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 11 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm11.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 94.5 months. 
# Median survival: p-q split: 55.7  months. 
# Median survival: Whole chrm:  79.1 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 1.48884e-07
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm11Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvWhole)
# p = 3e-04


# Plot high vs low splitting cells survival curve: chrm 12
TCGA_Patient_Aneu.Split$chrm12Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm12)){
  if(TCGA_Patient_Aneu.Split$Chrm12[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm12Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm12[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm12Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm12[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm12Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 12 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm12.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 92.7 months. 
# Median survival: p-q split: 66.1  months. 
# Median survival: Whole chrm:  78.4 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 0.004199415
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm12Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvWhole)
# p = NS

# Plot high vs low splitting cells survival curve: chrm 16
TCGA_Patient_Aneu.Split$chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm16)){
  if(TCGA_Patient_Aneu.Split$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 90.5 months. 
# Median survival: p-q split: 81.0  months. 
# Median survival: Whole chrm:  65.6 months. 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = TCGA_Patient_Aneu.Split)
# p-value = 0.07 NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvWhole)
# p = 0.03


# Plot high vs low splitting cells survival curve: chrm 17
TCGA_Patient_Aneu.Split$chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm17)){
  if(TCGA_Patient_Aneu.Split$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm17Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 95.7 months. 
# Median survival: Whole chrm: 69.9  months. 
# Median survival: p-q split: 70.1 months. 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = TCGA_Patient_Aneu.Split)
# p-value = 4e-04 
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvWhole)
# p = NS


# Plot high vs low splitting cells survival curve: chrm 18
TCGA_Patient_Aneu.Split$chrm18Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm18)){
  if(TCGA_Patient_Aneu.Split$Chrm18[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm18Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm18[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm18Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm18[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm18Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 18 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm18.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 93.9 months. 
# Median survival: p-q split:  57.5 months. 
# Median survival: Whole chrm: 77.3 months. 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = TCGA_Patient_Aneu.Split)
# p-value = 1e-07  
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm18Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvWhole)
# p = 9e-04


# Plot high vs low splitting cells survival curve: chrm 19
TCGA_Patient_Aneu.Split$chrm19Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm19)){
  if(TCGA_Patient_Aneu.Split$Chrm19[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm19Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm19[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm19Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm19[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm19Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 19 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm19.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 104.6 months. 
# Median survival: p-q split:  57.5 months. 
# Median survival: Whole chrm: 60.7 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 1.288797e-16
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm19Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvWhole)
# p =NS


# Plot high vs low splitting cells survival curve: chrm 20
TCGA_Patient_Aneu.Split$chrm20Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm20)){
  if(TCGA_Patient_Aneu.Split$Chrm20[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm20Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm20[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm20Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm20[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm20Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 20 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm20.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 103.2 months. 
# Median survival: p-q split:  62.8 months. 
# Median survival: Whole chrm: 51.4 months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = 3.378717e-23

splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm20Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole)
# p =0.06


TCGA_Patient_Aneu.Split


# Merge all data into dataset manually because I can't find medians in loop. :/
#(i in 130:146)
#splitvWhole<- subset(TCGA_Patient_Aneu.Split, TCGA_Patient_Aneu.Split[,i] %in% c("p-q split", "Whole Chrm Aneuploid")) 
#splitvNeutral<- subset(TCGA_Patient_Aneu.Split, TCGA_Patient_Aneu.Split[,i] %in% c("p-q split", "Neutral")) 
#x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ splitvWhole[,i], data = splitvWhole)
#x$pvalue
#y<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ splitvNeutral[,i], data = splitvNeutral)
#y$pvalue
#survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ TCGA_Patient_Aneu.Split[,i], data = TCGA_Patient_Aneu.Split)

Survival.WholeSplit.Chrm<- data.frame( 
  Chromosome = as.numeric(c(1,2,3, 4,5,6, 7,8,9,10,11,12,16,17,18,19,20)), 
  Difference.pqSplit.Whole= as.numeric(c(89.1 - 101.8,  52.3- 92.4,  62.9- 79.6, 
                                         50.9 - 63.0,  53.5 - 114.7,  61.3 - 69.2, 
                                         52.3 - 51.9,  61.9 - 94.5,  49.0 - 61.6, 
                                         57.1 - 40.5,  55.7 - 79.1,  66.1 - 78.4,
                                         81.0 - 65.5,70.1 - 69.9, 57.5 - 77.3, 
                                         57.5 - 60.7,  62.8 - 51.4
                                         )), # median survival p-q split minus median survival Whole chrm
  p.value.pqSplit.Whole = as.numeric(c(0.5048416, 0.0003310103, 0.0006609025,
                                       0.007863861, 2.636046e-10, 0.2863798, 
                                       0.817175, 4.538643e-05, 0.001413309, 
                                       0.002525424, 0.0002953909, 0.1552202,
                                       0.03328695, 0.2073998, 0.0009125476,
                                       0.7473535, 0.06289884
                                      )), 
   Difference.pqSplit.Neutral= as.numeric(c(89.1- 88.9,  52.3- 90.1, 62.9- 103.3, 
                                            50.9 - 94.2, 53.5 - 97.7, 61.3 - 100.0, 
                                            52.3 - 107.1, 61.9 - 97.9, 49.0 - 114.8, 
                                            57.1 - 107.1, 55.7 - 94.5,  66.1 - 92.7,
                                            81.0 - 90.5, 70.1 - 95.7, 57.5 - 93.9, 
                                            57.5 - 104.6,  62.8 - 103.2
                                            )), # median survival p-q split minus median survival Neutral chr
       p.value.pqSplit.Neutral = as.numeric(c(0.1207453, 6.471961e-05, 2.861968e-12, 
                                              5.393702e-13, 3.087529e-15, 7.906195e-08, 
                                              2.789579e-23, 1.843887e-09, 2.74883e-40, 
                                              5.052301e-21, 2.130259e-08, 0.001998114,
                                              0.5858678, 0.0001273785, 3.055661e-08,
                                              3.939691e-11, 8.950874e-07
                                              ))
                                       )


ggplot(Survival.WholeSplit.Chrm, aes(x= Difference.pqSplit.Whole, y= -log2(p.value.pqSplit.Whole))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Whole aneuploid", 
        y = "log2(p-value)",
        title = "Difference in survival of p-q split vs Whole, per chromosome")
# 4x4
# plot.TCGA.Survival.split.Whole.pvalue_PerChrm.pdf

ggplot(Survival.WholeSplit.Chrm, aes(x= Difference.pqSplit.Neutral, y= -log2(p.value.pqSplit.Neutral))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival of p-q split vs Neutral, per chromosome")
# 4x4
# plot.TCGA.Survival.split.Neutral.pvalue_PerChrm.pdf

Survival.WholeSplit.Chrm$SigSplit.whole<- Survival.WholeSplit.Chrm$p.value.pqSplit.Whole <(0.05/length(Survival.WholeSplit.Chrm$Chromosome))
Survival.WholeSplit.Chrm$SigSplit.Neutral<- Survival.WholeSplit.Chrm$p.value.pqSplit.Neutral <(0.05/length(Survival.WholeSplit.Chrm$Chromosome))


## Chromosome 1 and 16 are not significant, the other chromosomes are. 
## Of significant chromosomes: 2, 3, 4, 5, 8, 9, 11 and 18 show that p-q split have lower survival than whole chromosome aneuploid. 

write.csv(Survival.WholeSplit.Chrm, "TCGA.Survival.WholeSplit.SplitNeutral.PerChrm.csv")




##### Plot survival for split vs neutral vs whole aneuploid, per chromosomes (TCGA): NoBrain  #####

pdf("plot.TCGA.Survival_Whole.Split.Neutral_NoBrain.pdf", width =5, height =4)

TCGA_Patient_Aneu.Split_NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )

TCGA_Patient_Aneu.Split_NoBrain$chrm1Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm2Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm3Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm4Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm5Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm6Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm7Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm8Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm9Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm10Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm11Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm12Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm16Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm17Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm18Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm19Split<- NA
TCGA_Patient_Aneu.Split_NoBrain$chrm20Split<- NA

# Label samples as Neutral, Whole or Split per chromosome 
for (i in 1:length(TCGA_Patient_Aneu.Split_NoBrain$Chrm1)){ #i is for row number, samples number
  for (w in 71:87){   # w is for column number, pick 
  if(TCGA_Patient_Aneu.Split_NoBrain[i,w]== "00") {
    TCGA_Patient_Aneu.Split_NoBrain[i,w+60]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split_NoBrain[i,w] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split_NoBrain[i,w+60]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split_NoBrain[i,w] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split_NoBrain[i,w+60]<- "p-q split"
  }
  }
}

# Chrm 1: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_noBrain.pdf

# NS between split and whole, but trend split lower survival than whole. Very few whole chrm aneuploid

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    113.8
# Median survival: p-q split (months):  86.1
# Median survival: Whole chrm (months): 129.0

splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole)
# p = 0.06
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvNeutral)
# p = 4e-05 
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = WholevNeutral)
# p = NS 


survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 2 split (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm2_noBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    112
# Median survival: p-q split (months):  52
# Median survival: Whole chrm (months): 98

splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm2Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvWhole)
# p = 4e-05
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm2Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvNeutral)
# p = 2e-10 
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm2Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = WholevNeutral)
# p = NS 


# Chrm 3
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 3 split (no Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm3_noBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    130
# Median survival: p-q split (months):  64
# Median survival: Whole chrm (months): 89
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm3Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvWhole)
# p = 2e-5
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm3Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvNeutral)
# p = <2e-16
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm3Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = WholevNeutral)
# p = 1e-4 


#Chrm 4
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 4 split (no Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm4_noBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm4Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvWhole)
# p = 0.008
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm4Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvNeutral)
# p = <2e-16  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm4Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = WholevNeutral)
# p = <2e-16  



# Chrm 5
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm5_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm5Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm5Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm5Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = WholevNeutral)
# p =  


#Chrm 6
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 6 split (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm6_NoBrain.pdf
# NS between split and whole, but trend split lower survival than whole 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm6Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm6Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm6Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = WholevNeutral)
# p =  



# Chrm 7
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 7 split (No Brain)", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm7_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm7Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm7Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm7Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = WholevNeutral)
# p =  


#Chrm 8
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 8 split (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm8_NoBrain.pdf


survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm8Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm8Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm8Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = WholevNeutral)
# p =  


# Chrm9 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 9 split (No Brain)", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm9_NoBrain.pdf

# NS between split and whole, but trend split lower survival than whole 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm9Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm9Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm9Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = WholevNeutral)
# p =  


# chrm 10
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 split (No Brain)", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm10_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm10Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm10Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = WholevNeutral)
# p =  




# Chrm 11
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 11 split (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm11_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm11Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm11Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm11Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = WholevNeutral)
# p =  


# Chrm 12
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 12 split (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm12_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm12Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm12Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm12Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = WholevNeutral)
# p =  



# Chrm 16
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = WholevNeutral)
# p =  




# Chrm 17 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 split (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = WholevNeutral)
# p =  



# Chrm 18
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 18 split (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm18_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm18Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm18Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm18Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = WholevNeutral)
# p =  


# Chrm 19
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 19 split (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm19_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm19Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm19Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm19Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = WholevNeutral)
# p =  


# Chrm 20
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 20 split (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm20_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = TCGA_Patient_Aneu.Split_NoBrain)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm20Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole)
# p = 
splitvNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm20Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvNeutral)
# p =  
WholevNeutral<- subset(TCGA_Patient_Aneu.Split_NoBrain, chrm20Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = WholevNeutral)
# p =  

dev.off()

# Merge all data into dataset manually because I can't find medians in loop. :/
Survival.WholeSplit.Chrm_NoBrain<- data.frame( 
  Chromosome = as.numeric(c(1,2,3, 4,5,6, 7,8,9,10,11,12,16,17,18,19,20)), 
  Difference.pqSplit.Whole= as.numeric(c(86.1 - 129.0,  52.3- 98.4,  63.7- 88.6, 
                                         50.9 - 63.0,  54.9 - 116.8,  65.2 - 86.3, 
                                         58.5 - 86.8,  63.9 - 102.8,  56.7 - 64.8, 
                                         57.8 - 90.7,  56.6 - 90.7,  69.1 - 85.8,
                                         
                                         82.8 - 71.8, 72.1 - 81.9, 60.0 - 81.7, 
                                         47.7 - 86.1,  65.5 - 64.0
  )), # median survival p-q split minus median survival Whole chrm
  p.value.pqSplit.Whole = as.numeric(c(0.06, 4e-05, 2e-05,
                                       0.008, 1e-12, 0.06, 
                                       5e-07, 3e-07, 0.07, 
                                       1e-04, 1e-05, 0.04,
                                       
                                       0.08, 0.03, 3e-04,
                                       4e-06, 0.7
  )), 
  Difference.pqSplit.Neutral= as.numeric(c(86.1- 113.8,  52.3- 112.1, 63.7- 129.7, 
                                           50.9- 114.0, 54.9 - 126.2, 65.2 - 121.1, 
                                           58.5 - 112.5, 63.9 - 138.8, 56.7 - 126.2, 
                                           57.8 - 112.5, 56.6 - 114.0,  69.1 - 107.4,
                                           
                                           82.8 - 109.0, 72.1 - 117.2, 60.0 - 113.8, 
                                           47.7 - 117.2,  65.5 - 117.2
  )), # median survival p-q split minus median survival Neutral chr
  p.value.pqSplit.Neutral = as.numeric(c(4e-05, 2e-10, 2e-16, 
                                         2e-16, 2e-16, 9e-14, 
                                         2e-16, 2e-16, 2e-16, 
                                         2e-16, 2e-16, 8e-08,
                                         
                                         0.03, 2e-16, 2e-16,
                                         2e-16, 7e-12
  )), 
  Difference.Whole.Neutral = as.numeric(c(129.0- 113.8,  98.4- 112.1, 88.6- 129.7, 
                                          65.3- 114.0,  116.8 - 126.2, 86.3 - 121.1, 
                                          86.8 - 112.5, 102.8 - 138.8, 64.8 - 126.2, 
                                          90.7 - 112.5, 90.7 - 114.0,  85.8 - 107.4,
                                          
                                          71.8 - 109.0, 81.9 - 117.2, 81.7 - 113.8, 
                                          86.1 - 117.2,  64.0 - 117.2
  )), 
  p.value.Whole.Neutral = as.numeric(c(0.7, 0.2, 1e-04, 
                                       2e-16, 0.1, 9e-06, 
                                       2e-04, 0.001, 2e-16, 
                                       2e-05, 0.002, 0.001,
                                       
                                       2e-05, 1e-06, 2e-07,
                                       9e-04, 2e-16
  ))
)
Survival.WholeSplit.Chrm_NoBrain$SigSplit.whole<- Survival.WholeSplit.Chrm_NoBrain$p.value.pqSplit.Whole <0.05
Survival.WholeSplit.Chrm_NoBrain$SigSplit.Neutral<- Survival.WholeSplit.Chrm_NoBrain$p.value.pqSplit.Neutral <0.05
Survival.WholeSplit.Chrm_NoBrain$SigWhole.Neutral<- Survival.WholeSplit.Chrm_NoBrain$p.value.Whole.Neutral <0.05


ggplot(Survival.WholeSplit.Chrm_NoBrain, aes(x= Difference.pqSplit.Whole, y= -log2(p.value.pqSplit.Whole), 
                                             color = SigSplit.whole)) +
  scale_color_manual(values=c("Black", "Red"))+
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Whole aneuploid", 
        y = "log2(p-value)",
        title = "Difference in survival of p-q split vs Whole, per chromosome (No Brain)")
# 4x4
# plot.TCGA.Survival.split.Whole.pvalue_PerChrm_NoBrain.pdf

ggplot(Survival.WholeSplit.Chrm_NoBrain, aes(x= Difference.pqSplit.Neutral, y= -log2(p.value.pqSplit.Neutral), 
                                             color = SigSplit.Neutral) ) +
  scale_color_manual(values=c("Red"))+
  geom_point()+
  theme_classic()+ 
  xlim(-80,0)+ 
  ylim(0, 55)+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-qSplit - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival of p-q split vs Neutral, per chromosome (No Brain)")
# 4x4
# plot.TCGA.Survival.split.Neutral.pvalue_PerChrm_NoBrain.pdf


ggplot(Survival.WholeSplit.Chrm_NoBrain, aes(x= Difference.Whole.Neutral, y= -log2(p.value.Whole.Neutral), 
                                             color = SigWhole.Neutral)) +
  scale_color_manual(values=c("Black", "Red"))+
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n Whole - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival of Whole Chrm vs Neutral, per chromosome (No Brain)")
# 4x4
# plot.TCGA.Survival.Whole.Neutral.pvalue_PerChrm_NoBrain.pdf



write.csv(Survival.WholeSplit.Chrm_NoBrain, "TCGA.Survival.WholeSplit.SplitNeutral.PerChrm_NoBrain.csv")




        ##### Plot survival for split vs neutral vs whole aneuploid, per chromosomes (TCGA): NoBrain TP53-WT  #####
pdf("plot.TCGA.Survival_Whole.Split.Neutral_NoBrain_TP53WT.pdf", width =5, height =4)

ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split_NoBrain.P53WT<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )
TCGA_Patient_Aneu.Split_NoBrain.P53WT<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, Sample %in% TCGA_TP53WT)

TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm1Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm2Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm3Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm4Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm5Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm6Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm7Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm8Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm9Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm10Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm11Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm12Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm16Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm17Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm18Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm19Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53WT$chrm20Split<- NA

# Label samples as Neutral, Whole or Split per chromosome 
for (i in 1:length(TCGA_Patient_Aneu.Split_NoBrain.P53WT$Chrm1)){ #i is for row number, samples number
  for (w in 71:87){   # w is for column number, pick 
    if(TCGA_Patient_Aneu.Split_NoBrain.P53WT[i,w]== "00") {
      TCGA_Patient_Aneu.Split_NoBrain.P53WT[i,w+60]<- "Neutral"
    }
    if(TCGA_Patient_Aneu.Split_NoBrain.P53WT[i,w] %in% c("11", "-1-1")) {
      TCGA_Patient_Aneu.Split_NoBrain.P53WT[i,w+60]<- "Whole Chrm Aneuploid"
    }
    if(TCGA_Patient_Aneu.Split_NoBrain.P53WT[i,w] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
      TCGA_Patient_Aneu.Split_NoBrain.P53WT[i,w+60]<- "p-q split"
    }
  }
}

# Chrm 1: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split TP53-WT (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1.pdf

# NS between split and whole, but trend split lower survival than whole. Very few whole chrm aneuploid
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)

splitvWhole1<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole1)
# p = 
splitvNeutral1<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvNeutral1)
# p =  
WholevNeutral1<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = WholevNeutral1)
# p =  



# CHrm 2
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 2 split (No Brain)", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm2.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 

splitvWhole2<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm2Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvWhole2)$pvalue
# p =  0.045
splitvNeutral2<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm2Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvNeutral2)
# p =  
WholevNeutral2<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm2Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = WholevNeutral2)
# p =  



# Chrm 3
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 3 split TP53-WT (no Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm3.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    130
# Median survival: p-q split (months):  64
# Median survival: Whole chrm (months): 89
splitvWhole3<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm3Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvWhole3)
# p = 2e-5
splitvNeutral3<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm3Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvNeutral3)
# p = <2e-16
WholevNeutral3<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm3Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = WholevNeutral3)
# p = 1e-4 



#Chrm 4
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 4 split TP53-WT(no Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm4.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole4<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm4Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvWhole4)
# p = 0.008
splitvNeutral4<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm4Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvNeutral4)
# p = <2e-16  
WholevNeutral4<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm4Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = WholevNeutral4)
# p = <2e-16  



# Chrm 5
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split TP53-WT (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm5.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole5<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm5Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole5)
# p = 
splitvNeutral5<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm5Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvNeutral5)
# p =  
WholevNeutral5<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm5Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = WholevNeutral5)
# p =  



#Chrm 6
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 6 split TP53-WT (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm6.pdf
# NS between split and whole, but trend split lower survival than whole 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole6<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm6Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvWhole6)
# p = 
splitvNeutral6<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm6Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvNeutral6)
# p =  
WholevNeutral6<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm6Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = WholevNeutral6)
# p =  



# Chrm 7
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 7 split TP53-WT (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm7.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole7<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm7Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole7)
# p = 
splitvNeutral7<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm7Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvNeutral7)
# p =  
WholevNeutral7<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm7Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = WholevNeutral7)
# p =  



#Chrm 8
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 8 split TP53-WT (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm8.pdf


survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole8<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm8Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvWhole8)
# p = 
splitvNeutral8<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm8Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvNeutral8)
# p =  
WholevNeutral8<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm8Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = WholevNeutral8)
# p =  



# Chrm9 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 9 split TP53-WT (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm9.pdf
# NS between split and whole, but trend split lower survival than whole 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole9<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm9Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvWhole9)
# p = 
splitvNeutral9<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm9Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvNeutral9)
# p =  
WholevNeutral9<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm9Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = WholevNeutral9)
# p =  



# chrm 10
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 split TP53-WT (No Brain)",
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm10.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole10<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvWhole10)
# p = 
splitvNeutral10<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm10Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvNeutral10)
# p =  
WholevNeutral10<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm10Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = WholevNeutral10)
# p =  




# Chrm 11
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 11 split TP53-WT (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm11.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole11<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm11Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvWhole11)
# p = 
splitvNeutral11<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm11Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvNeutral11)
# p =  
WholevNeutral11<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm11Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = WholevNeutral11)
# p =  



# Chrm 12
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 12 split TP53-WT (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm12.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole15<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm12Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvWhole15)
# p = 
splitvNeutral15<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm12Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvNeutral15)
# p =  
WholevNeutral15<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm12Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = WholevNeutral15)
# p =  



# Chrm 16
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split TP53-WT (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole16<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvWhole16)
# p = 0.9
splitvNeutral16<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvNeutral16)
# p =  1
WholevNeutral16<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = WholevNeutral16)
# p =  1




# Chrm 17 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 split TP53-WT (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole17<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvWhole17)
# p = 
splitvNeutral17<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvNeutral17)
# p =  
WholevNeutral17<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = WholevNeutral17)
# p =  



# Chrm 18
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 18 split TP53-WT (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm18.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole18<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm18Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvWhole18)
# p = 
splitvNeutral18<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm18Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvNeutral18)
# p =  
WholevNeutral18<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm18Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = WholevNeutral18)
# p =  



# Chrm 19
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 19 split TP53-WT (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm19.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole19<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm19Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvWhole19)
# p = 
splitvNeutral19<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm19Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvNeutral19)
# p =  
WholevNeutral19<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm19Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = WholevNeutral19)
# p =  



# Chrm 20
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 20 split TP53-WT (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm20.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)

splitvWhole20<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm20Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole20)
# p = 0.09
splitvNeutral20<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm20Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvNeutral20)
# p =  2e-08
WholevNeutral20<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53WT, chrm20Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = WholevNeutral20)
# p =  5e-07 

dev.off()

# Visually, TP53-WT: 
# Chrm with no difference ALL           : 16, 12, 
# Chrm with no difference whole & Split : 9 (trend toward split lower), 3 (trend toward split lower), 
# Chrm where split lower survival.      : 20, 19, 18, 17, 11, 10, 8, 7, 6, 5, 4, 2, 1



survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53WT)

Survival.WholeSplit.Trend.TP53WT<- data.frame( 
  Chromosome = as.numeric(c(1,2,3,4,5,  6,7,8,9,10,  11,12,  16,17,18,19,20)), 
  Difference.pqSplit.Whole = as.numeric(c(117-NA, 107-162, 90.9- 112.6, 68.8-130.2, 61.1-226.0, 
                                          90.8- 152.3, 88.6- 204.7, 79.5 - 127.2, 68.2- 98.4, 79.5- 117.9 , 
                                          80.5 - 226.0, 229 - 114, 
                                          107- 130, 107 - 217, 95.7 - 129.6, 61.2 - 357.4, 67.5- 95.7
                                          
  )), # median survival p-q opposite, minus whole chrm gain
  Difference.pqSplit.Neutral = as.numeric(c(117-156, 107-139, 90.9- 162.1, 68.8- 133.5, 61.1-156.5, 
                                            90.8- 168.3, 88.6 - 156.5, 79.5 - 156.5, 68.2-202.6, 79.5 - 159.6, 
                                            80.5 - 138.8, 229-130, 
                                            107- 160, 107- 160, 95.7- 146.5, 61.2 - 156.5, 67.5- 156.5
                                            
  )), # median survival one arm gain, minus whole chrm gain
  Difference.Whole.Neutral = as.numeric(c( NA-156, 162-139, 112.6- 162.1, 130.2-133.5, 226.0-156.5, 
                                           152.3- 168.3, 204.7- 156.5, 127.2- 156.5, 98.4- 202.6, 117.9-159.6, 
                                           226.0 - 138.8, 114- 130, 
                                           130- 160, 217- 160, 129.6- 146.5, 357.4- 156.5, 95.7- 156.5
                                           
  )), # median survival p-q opposite minus one arm gain 
  
  p.value.pqSplit.Whole = as.numeric(c(0.09248545, 0.4822778 , 0.6660644, 0.01973447, 0.008139649,
                                       0.00354375, 0.2053319, 0.004447932, 0.03169443, 0.05767196, 
                                       0.06814021, 0.07438471, 
                                       0.1186254, 0.1301202, 0.01630184, 0.005619494, 0.09354618
  )), 
  p.value.pqSplit.Neutral = as.numeric(c(0.01013558, 0.8550498, 0.001442244, 4.502333e-05, 2.513863e-10,
                                         1.197032e-05, 8.774171e-07, 0.0007446811, 9.04705e-17, 0.04529388, 
                                         0.1370829, 0.5227462, 
                                         0.4358087, 0.000178378, 0.01614139, 0.0002902675, 1.990965e-08
                                         
  )), 
  p.value.Whole.Neutral = as.numeric(c(0.005628306, 0.05548357, 5.14829e-05, 7.687032e-05, 4.645583e-10, 
                                       2.03045e-11, 4.227213e-07, 0.0001164468, 4.254202e-15, 0.001617578, 
                                       0.004223367, 0.6041247, 
                                       0.5380202, 0.03323047, 0.02091528, 0.0001209786, 4.574906e-07
  ))
)

survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvNeutral)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = WholevNeutral)$pvalue



ggplot(Survival.WholeSplit.Trend.TP53WT, aes(x= Difference.pqSplit.Whole, y= -log2(p.value.pqSplit.Whole))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-q Split - Whole Chrm", 
        y = "log2(p-value)",
        title = "Difference in survival TP53-WT only \n p-q  split vs Whole, per chromosome")
# 4x4
# plot.TCGA.Survival.split.Whole.TP53WT.pdf


ggplot(Survival.WholeSplit.Trend.TP53WT, aes(x= Difference.pqSplit.Neutral, y= -log2(p.value.pqSplit.Neutral))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-q Split - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival TP53-WT only \n p-q  split vs Neutral, per chromosome")
# 4x4
# plot.TCGA.Survival.split.Neutral.TP53WT.pdf


ggplot(Survival.WholeSplit.Trend.TP53WT, aes(x= Difference.Whole.Neutral, y= -log2(p.value.Whole.Neutral))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n  Whole Chrm - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival TP53-WT only \n Whole vs Neutral, per chromosome")
# 4x4
# plot.TCGA.Survival.Whole.Neutral.TP53WT.pdf



write.csv(TCGA_Patient_Aneu.Split_NoBrain.P53WT, "TCGA_Patient_Aneu.Split_NoBrain.P53WT.csv")
write.csv(Survival.WholeSplit.Trend.TP53WT, "TCGA_Patient_Aneu.Split_NoBrain.P53WT_Difference.pvalue.csv")


        ##### Plot survival for split vs neutral vs whole aneuploid, per chromosomes (TCGA): NoBrain TP53-Mut  #####

pdf("plot.TCGA.Survival_Whole.Split.Neutral_NoBrain_TP53Mut.pdf", width =5, height =4)


ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode


TCGA_Patient_Aneu.Split_NoBrain.P53Mut<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )
TCGA_Patient_Aneu.Split_NoBrain.P53Mut<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, Sample %in% TCGA_TP53Mut)

TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm1Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm2Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm3Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm4Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm5Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm6Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm7Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm8Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm9Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm10Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm11Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm12Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm16Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm17Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm18Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm19Split<- NA
TCGA_Patient_Aneu.Split_NoBrain.P53Mut$chrm20Split<- NA

# Label samples as Neutral, Whole or Split per chromosome 
for (i in 1:length(TCGA_Patient_Aneu.Split_NoBrain.P53Mut$Chrm1)){ #i is for row number, samples number
  for (w in 71:87){   # w is for column number, pick 
    if(TCGA_Patient_Aneu.Split_NoBrain.P53Mut[i,w]== "00") {
      TCGA_Patient_Aneu.Split_NoBrain.P53Mut[i,w+60]<- "Neutral"
    }
    if(TCGA_Patient_Aneu.Split_NoBrain.P53Mut[i,w] %in% c("11", "-1-1")) {
      TCGA_Patient_Aneu.Split_NoBrain.P53Mut[i,w+60]<- "Whole Chrm Aneuploid"
    }
    if(TCGA_Patient_Aneu.Split_NoBrain.P53Mut[i,w] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
      TCGA_Patient_Aneu.Split_NoBrain.P53Mut[i,w+60]<- "p-q split"
    }
  }
}


# Chrm 1: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split TP53-Mut (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1.pdf

# NS between split and neutral (whole aneuploid longer survival) 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)

splitvWhole1<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole1)
# p = 0.07
splitvNeutral1<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvNeutral1)
# p = NS 
WholevNeutral1<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = WholevNeutral1)
# p = NS 



# Chrm 2
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 2 split TP53-Mut (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm2.pdf
# Split still lower survival

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
# chrm2Split=Neutral              1461    537   58.2    51.4    64.9
#chrm2Split=p-q split             303    128   40.4    33.1    63.5
#chrm2Split=Whole Chrm Aneuploid  378    135   79.6    52.3   110.1

splitvWhole2<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm2Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvWhole2)
# p = 0.01
splitvNeutral2<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm2Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvNeutral2)
# p = 0.05
WholevNeutral2<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm2Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = WholevNeutral2)
# p = NS 



# Chrm 3
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 3 split TP53-Mut (no Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm3.pdf
# Split still lower survival

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
# Median survival: Neutral (months):    130
# Median survival: p-q split (months):  64
# Median survival: Whole chrm (months): 89
splitvWhole3<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm3Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvWhole3)
# p = 0.03
splitvNeutral3<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm3Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvNeutral3)
# p = 9e-06
WholevNeutral3<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm3Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = WholevNeutral3)
# p = NS 


#Chrm 4
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 4 split TP53-Mut (no Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm4.pdf
# Split still lower survival

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole4<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm4Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvWhole4)
# p = 0.1
splitvNeutral4<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm4Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvNeutral4)
# p = 7e-05 
WholevNeutral4<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm4Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = WholevNeutral4)
# p =0.002



# Chrm 5
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split TP53-Mut (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm5.pdf
# Split still lower survival

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole5<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm5Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole5)
# p = 0.08
splitvNeutral5<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm5Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvNeutral5)
# p =  0.2
WholevNeutral5<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm5Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = WholevNeutral5)
# p = 0.5 


#Chrm 6
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 6 split TP53-Mut (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm6.pdf
# Split still lower survival (same as whole)

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
# Median survival: Neutral (months):    
# Median survival: p-q split (months):  
# Median survival: Whole chrm (months): 
splitvWhole6<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm6Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvWhole6)
# p = 0.8
splitvNeutral6<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm6Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvNeutral6)
# p =  0.07
WholevNeutral6<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm6Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = WholevNeutral6)
# p =  0.04



# Chrm 7
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 7 split TP53-Mut (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm7.pdf
# Split still lower survival

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                    n events median 0.95LCL 0.95UCL
#chrm7Split=Neutral              1143    420   61.8    54.6    70.2
#chrm7Split=p-q split             503    210   44.8    38.0    58.7
#chrm7Split=Whole Chrm Aneuploid  638    244   53.9    44.6    66.6

splitvWhole7<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm7Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole7)
# p = NS
splitvNeutral7<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm7Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvNeutral7)
# p =  0.004
WholevNeutral7<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm7Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = WholevNeutral7)
# p =  NS


#Chrm 8
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 8 split TP53-Mut (No Brain)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm8.pdf
# NS. TP53 Mutant cells dont need 8 split. no difference from whole or neutral

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                    n events median 0.95LCL 0.95UCL
#chrm8Split=Neutral               591    209   61.3    52.1    84.5
#chrm8Split=p-q split            1287    499   54.6    48.6    64.8
#chrm8Split=Whole Chrm Aneuploid  351    126   59.1    44.9   102.8

splitvWhole8<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm8Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvWhole8)
# p = NS
splitvNeutral8<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm8Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvNeutral8)
# p =  NS
WholevNeutral8<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm8Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = WholevNeutral8)
# p =  NS


# Chrm9 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 9 split TP53-Mut (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm9.pdf
# NS between split and whole, but trend split lower survival than whole 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                   n events median 0.95LCL 0.95UCL
#chrm9Split=Neutral              892    297   70.2    61.7    88.9
#chrm9Split=p-q split            672    269   48.2    42.4    64.9
#chrm9Split=Whole Chrm Aneuploid 831    317   52.1    44.2    68.7

splitvWhole9<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm9Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvWhole9)
# p = 0.4
splitvNeutral9<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm9Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvNeutral9)
# p =  7e-04
WholevNeutral9<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm9Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = WholevNeutral9)
# p =  0.005



# chrm 10
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 split TP53-Mut (No Brain)",
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm10.pdf
# NS. no difference between split, whole and neutral. slight trend split lower survival

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                     n events median 0.95LCL 0.95UCL
#chrm10Split=Neutral              1201    447   56.5    49.4    68.6
#chrm10Split=p-q split             544    215   49.4    41.6    63.7
#chrm10Split=Whole Chrm Aneuploid  558    213   62.8    52.3   103.2

splitvWhole10<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvWhole10)
# p = NS
splitvNeutral10<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm10Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvNeutral10)
# p =  NS
WholevNeutral10<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm10Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = WholevNeutral10)
# p =  NS




# Chrm 11
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 11 split TP53-Mut (No Brain)", 
    x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm11.pdf
# Split lower survival (sig neutral, trend from whole)  

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                    n events median 0.95LCL 0.95UCL
#chrm11Split=Neutral              1210    429   62.9    54.0    75.7
#chrm11Split=p-q split             466    206   46.2    38.0    63.5
#chrm11Split=Whole Chrm Aneuploid  496    193   53.9    47.3    65.5

splitvWhole11<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm11Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvWhole11)
# p = NS
splitvNeutral11<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm11Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvNeutral11)
# p =  0.01
WholevNeutral11<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm11Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = WholevNeutral11)
# p =  NS


# Chrm 12
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 12 split TP53-Mut (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm12.pdf
# NS

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                     n events median 0.95LCL 0.95UCL
#chrm12Split=Neutral              1341    486   63.7    54.6    73.1
#chrm12Split=p-q split             499    214   51.5    43.5    62.9
#chrm12Split=Whole Chrm Aneuploid  461    174   55.5    44.8    77.3

splitvWhole12<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm12Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvWhole12)
# p = NS
splitvNeutral12<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm12Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvNeutral12)
# p =  NS
WholevNeutral12<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm12Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = WholevNeutral12)
# p =  NS



# Chrm 16
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split TP53-Mut (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16.pdf
# Whole chrm and p-q split are NS. lower survival than neutral (trend)

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                    n events median 0.95LCL 0.95UCL
#chrm16Split=Neutral              1153    419   61.8    55.1    76.2
#chrm16Split=p-q split             621    248   54.2    44.7    65.2
#chrm16Split=Whole Chrm Aneuploid  633    247   51.2    43.9    66.1

splitvWhole16<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvWhole16)
# p = 0.6
splitvNeutral16<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvNeutral16)
# p =  0.5
WholevNeutral16<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = WholevNeutral16)
# p =  0.2




# Chrm 17 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 split TP53-Mut (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17.pdf
# NS no difference in survival split & whole. slight trend (NS) from neutral

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                    n events median 0.95LCL 0.95UCL
#chrm17Split=Neutral              645    232   67.3    52.3    84.5
#chrm17Split=p-q split            944    353   56.7    51.5    66.6
#chrm17Split=Whole Chrm Aneuploid 514    209   51.9    43.8    64.9

splitvWhole17<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvWhole17)
# p = 
splitvNeutral17<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvNeutral17)
# p =  
WholevNeutral17<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = WholevNeutral17)
# p =  



# Chrm 18
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 18 split TP53-Mut (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm18.pdf
# NS

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                    n events median 0.95LCL 0.95UCL
#chrm18Split=Neutral              896    339   65.5    54.2    75.7
#chrm18Split=p-q split            658    255   54.9    44.2    67.2
#chrm18Split=Whole Chrm Aneuploid 920    327   56.3    49.8    66.6
splitvWhole18<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm18Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvWhole18)
# p = NS
splitvNeutral18<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm18Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvNeutral18)
# p =  NS
WholevNeutral18<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm18Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = WholevNeutral18)
# p =  NS


# Chrm 19
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 19 split TP53-Mut (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm19.pdf
# Split much lower survival than whole

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                     n events median 0.95LCL 0.95UCL
#chrm19Split=Neutral              1107    399   65.5    55.1    84.5
#chrm19Split=p-q split             392    172   36.7    33.1    52.6
#chrm19Split=Whole Chrm Aneuploid  421    147   60.7    55.5    79.6
splitvWhole19<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm19Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvWhole19)
# p = 0.03
splitvNeutral19<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm19Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvNeutral19)
# p =  0.002
WholevNeutral19<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm19Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = WholevNeutral19)
# p =  NS


# Chrm 20
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, 
         data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 20 split TP53-Mut (No Brain)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm20.pdf
# NS all

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)
#                                     n events median 0.95LCL 0.95UCL
#chrm20Split=Neutral              1121    428   58.7    50.9    67.9
#chrm20Split=p-q split             487    180   57.8    48.8    74.7
#chrm20Split=Whole Chrm Aneuploid  899    338   51.4    45.4    65.5
splitvWhole20<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm20Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole20)
# p = 0.3
splitvNeutral20<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm20Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvNeutral20)
# p =  0.7
WholevNeutral20<- subset(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, chrm20Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = WholevNeutral20)
# p =  0.5

# Visually, TP53-WT: 
# Chrm with no difference ALL           : 16, 12 
# Chrm with no difference whole & Split : 9 (trend toward split lower), 3 (trend toward split lower), 
# Chrm where split lower survival.      : 20, 19, 18, 17, 11, 10, 8, 7, 6, 5, 4, 2, 1

# Visually TP53-Mut: 
# Chrm with no difference ALL           : 8, 10, 12, 16, 17, 18, 20
# Chrm with no difference whole & Split : 1, 6, 9(trend), 11(trend), 
# Chrm where split lower survival.      : 2, 3, 4, 5, 7, 19

dev.off()# Turn of PDF maker

# we see that TP53 mutant cells are generally less dependent upon chrm splitting. 
# We see TP53-Mutant cells are no longer dependent upon splitting of: 20, 18, 17, 10, 8, 6 and 1
# TP53-Mutant potentially more dependent upon chrm 3 splitting? 

# chrm 12 and 16 have no aneuploid benefit in these subsets. Split or whole

# plot difference in survival and p-values: 

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split_NoBrain.P53Mut)

Survival.WholeSplit.Trend.TP53Mut<- data.frame( 
  Chromosome = as.numeric(c(1,2,3,4,5,  6,7,8,9,10,  11,12,  16,17,18,19,20)), 
  Difference.pqSplit.Whole = as.numeric(c(55.2- 97.1, 40.4 - 79.6, 48.2 - 65.0, 41.4 - 51.4, 52.4- 92.4, 
                                          47.3 - 52.3, 44.8 - 53.9, 54.6 - 59.1, 48.2-52.1, 49.4- 62.8, 
                                          46.2- 53.9, 51.5- 55.5, 
                                          54.2- 51.2, 56.7- 51.9, 54.9-56.3, 36.7- 60.7, 57.8- 51.4
                                          
  )), # median survival p-q opposite, minus whole chrm gain
  Difference.pqSplit.Neutral = as.numeric(c(55.2 - 55.2, 40.4 - 58.2, 48.2 - 71.5, 41.4 - 65.5, 52.4- 62.9, 
                                            47.3 - 67.9, 44.8 - 61.8, 54.6 - 61.3, 48.2-70.2, 49.4- 56.5, 
                                            46.2- 62.9, 51.5- 63.7, 
                                            54.2- 61.8, 56.7- 67.3, 54.9-65.5, 36.7- 65.5, 57.8- 58.7
                                            
  )), # median survival one arm gain, minus whole chrm gain
  Difference.Whole.Neutral = as.numeric(c( 97.1- 55.2, 79.6 - 58.2, 65.0- 71.5, 51.4 - 65.5, 92.4- 62.9, 
                                           52.3 - 67.9, 53.9- 61.8, 59.1 - 61.3, 52.1- 70.2, 62.8- 56.5, 
                                           53.9- 62.9, 55.5- 63.7, 
                                           51.2- 61.8, 51.9- 67.3, 56.3-65.5, 60.7- 65.5, 51.4- 58.7
                                           
  )), # median survival p-q opposite minus one arm gain 
  
  p.value.pqSplit.Whole = as.numeric(c(0.09248545, 0.4822778, 0.6660644, 0.01973447, 0.008139649, 
                                       0.00354375, 0.2053319, 0.004447932, 0.03169443, 0.05767196, 
                                       0.06814021, 0.07438471, 
                                       0.1186254, 0.1301202, 0.01630184, 0.005619494, 0.09354618
  )), 
  p.value.pqSplit.Neutral = as.numeric(c(0.01013558, 0.8550498, 0.001442244, 4.502333e-05, 2.513863e-10, 
                                         1.197032e-05, 8.774171e-07, 0.0007446811, 9.04705e-17, 0.04529388,
                                         0.1370829, 0.5227462, 
                                         0.4358087, 0.000178378, 0.01614139, 0.0002902675, 1.990965e-08
                                         
  )), 
  p.value.Whole.Neutral = as.numeric(c(0.005628306, 0.05548357, 5.14829e-05, 7.687032e-05, 4.645583e-10, 
                                       2.03045e-11, 4.227213e-07, 0.0001164468, 4.254202e-15, 0.001617578, 
                                       0.004223367, 0.6041247, 
                                       0.5380202, 0.03323047, 0.02091528, 0.0001209786, 4.574906e-07
  ))
)

survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvNeutral)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = WholevNeutral)$pvalue



ggplot(Survival.WholeSplit.Trend.TP53Mut, aes(x= Difference.pqSplit.Whole, y= -log2(p.value.pqSplit.Whole))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-q Split - Whole Chrm", 
        y = "log2(p-value)",
        title = "Difference in survival TP53-Mut only \n p-q  split vs Whole, per chromosome")
# 4x4
# plot.TCGA.Survival.split.Whole.TP53Mut.pdf


ggplot(Survival.WholeSplit.Trend.TP53Mut, aes(x= Difference.pqSplit.Neutral, y= -log2(p.value.pqSplit.Neutral))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-q Split - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival TP53-Mut only \n p-q  split vs Neutral, per chromosome")
# 4x4
# plot.TCGA.Survival.split.Neutral.TP53Mut.pdf


ggplot(Survival.WholeSplit.Trend.TP53Mut, aes(x= Difference.Whole.Neutral, y= -log2(p.value.Whole.Neutral))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n  Whole Chrm - Neutral", 
        y = "log2(p-value)",
        title = "Difference in survival TP53-Mut only \n Whole vs Neutral, per chromosome")
# 4x4
# plot.TCGA.Survival.Whole.Neutral.TP53Mut.pdf


write.csv(TCGA_Patient_Aneu.Split_NoBrain.P53Mut, "TCGA_Patient_Aneu.Split_NoBrain.P53Mut.csv")
write.csv(Survival.WholeSplit.Trend.TP53Mut, "TCGA_Patient_Aneu.Split_NoBrain.P53Mut_Difference.pvalue.csv")


        ##### Plot survival for split vs whole PAN-CANCER TREND, per chromosomes (TCGA):  
            ##### Plot survival for split vs whole PAN-CANCER TREND, GAIN (TCGA):  #####

# Plot Whole CHrm Gain and Split chromosome reflecting arm level trends  
# Plot the different versions of split chromosomes: one arm reflecting pan-cancer trend, and both arms reflecting trend. 

pdf("plot.TCGA.Survival_GainTRENDSPLIT_NoBrain.pdf", width =5, height =4)

TCGA_Patient_Split_Trend_Gain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )


# Plot high vs low splitting cells survival curve: chrm 1
TCGA_Patient_Split_Trend_Gain$chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm1)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm1[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm1Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm1Split[i]<- "p-Loss q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm1[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm1Split[i]<- "q-Gain"
  }
}

# Chrm 1 trend
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Gain",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_Gain.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Split_Trend_Gain)


splitvWhole1<- subset(TCGA_Patient_Split_Trend_Gain, chrm1Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole1)
# p =  0.9 NS
splitvsplit1<- subset(TCGA_Patient_Split_Trend_Gain, chrm1Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvsplit1)
# p =  0.004
arm1vsWhole1<- subset(TCGA_Patient_Split_Trend_Gain, chrm1Split %in% c("q-Gain", "Whole Chrm Gain")) 

#Chrm 1 Gain:  p-loss /qGain lower survival than q-gain only




# CHROMOSOME 2
TCGA_Patient_Split_Trend_Gain$chrm2Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm9)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm2[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm2Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm2[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm2Split[i]<- "p-Gain q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm2[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm2Split[i]<- "p-Gain"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 2 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm2_Gain.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = TCGA_Patient_Split_Trend_Gain)
#                              n events median 0.95LCL 0.95UCL
#chrm2Split=Neutral         5833   1520  112.1    97.7   121.1
#chrm2Split=p-Gain q-Loss     70     32   33.9    20.6      NA
#chrm2Split=Whole Chrm Gain  477    181   66.5    53.5    84.3
#chrm2Split=Whole Chrm Loss  423     98  162.1   117.2      NA

splitvWhole2<- subset(TCGA_Patient_Split_Trend_Gain, chrm2Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvWhole2)
# p = 0.04 
splitvSplit2<- subset(TCGA_Patient_Split_Trend_Gain, chrm2Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvSplit2)
# p = 0.3 NS
arm1vsWhole2<- subset(TCGA_Patient_Split_Trend_Gain, chrm2Split %in% c("p-Gain", "Whole Chrm Gain")) 

#Chrm 2: p-Gain q-Loss same as p-gain, but better than chrm gain


# CHRM 3
TCGA_Patient_Split_Trend_Gain$chrm3Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm3)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm3[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm3Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm3[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm3Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm3[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm3Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 3 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm3.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = TCGA_Patient_Split_Trend_Gain)
#                              n events median 0.95LCL 0.95UCL
#chrm3Split=Neutral         4392   1009  129.7   115.1   167.7
#hrm3Split=p-Loss q-Gain    721    301   52.6    43.4    67.2
#chrm3Split=Whole Chrm Gain  372    110   79.6    65.0   106.0
#chrm3Split=Whole Chrm Loss  520    153  112.6    72.1   176.5

splitvWhole3<- subset(TCGA_Patient_Split_Trend_Gain, chrm3Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvWhole3)
# p = 6e-06 
splitvSplit3<- subset(TCGA_Patient_Split_Trend_Gain, chrm3Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvSplit3)
# p = 0.03 
arm1vsWhole3<- subset(TCGA_Patient_Split_Trend_Gain, chrm3Split %in% c("q-Gain", "Whole Chrm Gain")) 

#Chrm 3: p-Loss q-Gain lower survival than q-Gain and whole gain



# CHRM 4
TCGA_Patient_Split_Trend_Gain$chrm4Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm9)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm4[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm4Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm4[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm4Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm4[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm4Split[i]<- "p-Gain q-Loss"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 4 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm4.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = TCGA_Patient_Split_Trend_Gain)

splitvWhole4<- subset(TCGA_Patient_Split_Trend_Gain, chrm4Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvWhole4)
# p = 3e-05   
splitvSplit4<- subset(TCGA_Patient_Split_Trend_Gain, chrm4Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvSplit4)
# p = 0.2 NS
arm1vsWhole4<- subset(TCGA_Patient_Split_Trend_Gain, chrm4Split %in% c("p-Gain", "Whole Chrm Gain")) 

#Chrm 4:  p-Gain q-Loss lower survival than whole chrm. trends lower than p-gain only (NS)



# CHRM 5
TCGA_Patient_Split_Trend_Gain$chrm5Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm5)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm5[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm5Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm5[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm5Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm5[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm5Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm5.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Split_Trend_Gain)
#                              n events median 0.95LCL 0.95UCL

splitvWhole5<- subset(TCGA_Patient_Split_Trend_Gain, chrm5Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole5)
# p = 6e-09 
splitvSplit5<- subset(TCGA_Patient_Split_Trend_Gain, chrm5Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvSplit5)
# p = 0.5  
arm1vsWhole5<- subset(TCGA_Patient_Split_Trend_Gain, chrm5Split %in% c("p-Gain", "Whole Chrm Gain")) 

#Chrm 5: p-Gain q-Loss lower survival than whole. NS with p-gain only



# CHRM 6
TCGA_Patient_Split_Trend_Gain$chrm6Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm6)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm6[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm6Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm6[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm6Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm6[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm6Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 6 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm6.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = TCGA_Patient_Split_Trend_Gain)
#                              n events median 0.95LCL 0.95UCL

splitvWhole6<- subset(TCGA_Patient_Split_Trend_Gain, chrm6Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvWhole6)
# p= NS 0.3
splitvSplit6<- subset(TCGA_Patient_Split_Trend_Gain, chrm6Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvSplit6)
# p= NS 0.5
arm1vsWhole6<- subset(TCGA_Patient_Split_Trend_Gain, chrm6Split %in% c("p-Gain", "Whole Chrm Gain")) 

#Chrm 6: NS with Whole Gain, Trend p-Gain q-Loss lower survival (NS)


# Plot high vs low splitting cells survival curve: chrm 7
TCGA_Patient_Split_Trend_Gain$chrm7Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm9)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm7[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm7Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm7[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm7Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm7[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm7Split[i]<- "p-Gain q-Neutral"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 7 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm7.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = TCGA_Patient_Split_Trend_Gain)
#                               n events median 0.95LCL 0.95UCL


splitvWhole7<- subset(TCGA_Patient_Split_Trend_Gain, chrm7Split %in% c("p-Gain q-Neutral", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole7)
# p = 0.003
splitvSplit7<- subset(TCGA_Patient_Split_Trend_Gain, chrm7Split %in% c("p-Gain q-Neutral", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvSplit7)
# p = NS 0.8
arm1vsWhole7<- subset(TCGA_Patient_Split_Trend_Gain, chrm7Split %in% c("p-Gain", "Whole Chrm Gain")) 

#Chrm 7: p-Gain q-Neutral lower survival than whole (p-Gain q-Neutral NS from p-gain only)



# Plot high vs low splitting cells survival curve: chrm 8
TCGA_Patient_Split_Trend_Gain$chrm8Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm8)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm8[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm8Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm8[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm8Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm8[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm8Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 8 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm8.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = TCGA_Patient_Split_Trend_Gain)
#                              n events median 0.95LCL 0.95UCL


splitvWhole8<- subset(TCGA_Patient_Split_Trend_Gain, chrm8Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvWhole8)
# p = 4e-06
splitvSplit8<- subset(TCGA_Patient_Split_Trend_Gain, chrm8Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvSplit8)
# p = 0.9
arm1vsWhole8<- subset(TCGA_Patient_Split_Trend_Gain, chrm8Split %in% c("q-Gain", "Whole Chrm Gain")) 

#Chrm 8: p-Loss q-Gain lower survival than whole chrm. p-Loss q-Gain same as q-gain only. 



# CHRM 9 
TCGA_Patient_Split_Trend_Gain$chrm9Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm9)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm9[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm9Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm9[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm9Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm9[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm9Split[i]<- "p-Loss q-Gain"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 9 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm9.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = TCGA_Patient_Split_Trend_Gain)
#                               n events median 0.95LCL 0.95UCL


splitvWhole9<- subset(TCGA_Patient_Split_Trend_Gain, chrm9Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvWhole9)
# p = 3e-04
splitvSplit9<- subset(TCGA_Patient_Split_Trend_Gain, chrm9Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvSplit9)
# p = 0.04
arm1vsWhole9<- subset(TCGA_Patient_Split_Trend_Gain, chrm9Split %in% c("q-Gain", "Whole Chrm Gain")) 

#Chrm 9: p-Loss q-Gain has lower survival than q-gain, both have lower survival than whole chrm gain



# Chrm 10 
TCGA_Patient_Split_Trend_Gain$chrm10Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm10)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm10[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm10Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm10[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm10Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm10[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm10Split[i]<- "p-Gain q-Loss"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm10.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = TCGA_Patient_Split_Trend_Gain)
#                                 n events median 0.95LCL 0.95UCL

splitvWhole10<- subset(TCGA_Patient_Split_Trend_Gain, chrm10Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvWhole10)
# p = 0.02
splitvSplit10<- subset(TCGA_Patient_Split_Trend_Gain, chrm10Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvSplit10)
# p = NS
arm1vsWhole10<- subset(TCGA_Patient_Split_Trend_Gain, chrm10Split %in% c("p-Gain", "Whole Chrm Gain")) 


#Chrm 10: p-Gain q-Loss lower survival than whole. p-Gain q-Loss and p-gain same survival. 


# Plot high vs low splitting cells survival curve: chrm 11
TCGA_Patient_Split_Trend_Gain$chrm11Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm11)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm11[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm11Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm11[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm11Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm11[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm11Split[i]<- "p-Loss q-Gain"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 11 split", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm11.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = TCGA_Patient_Split_Trend_Gain)
#                                n events median 0.95LCL 0.95UCL

splitvWhole11<- subset(TCGA_Patient_Split_Trend_Gain, chrm11Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvWhole11)
# p = 0.002
splitvSplit11<- subset(TCGA_Patient_Split_Trend_Gain, chrm11Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvSplit11)
# p = 0.5
arm1vsWhole11<- subset(TCGA_Patient_Split_Trend_Gain, chrm11Split %in% c("q-Gain", "Whole Chrm Gain")) 

# Chrm 11 p-Loss q-Gain lower survival than whole gain. p-Loss q-Gain same as q-gain




# Plot high vs low splitting cells survival curve: chrm 12
TCGA_Patient_Split_Trend_Gain$chrm12Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm12)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm12[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm12Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm12[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm12Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm12[i] %in% c( "1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm12Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 12 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm12.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = TCGA_Patient_Split_Trend_Gain)
#                               n events median 0.95LCL 0.95UCL

splitvWhole12<- subset(TCGA_Patient_Split_Trend_Gain, chrm12Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvWhole12)
# p = 0.01
splitvSplit12<- subset(TCGA_Patient_Split_Trend_Gain, chrm12Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvSplit12)
# p = 0.2 NS
arm1vsWhole12<- subset(TCGA_Patient_Split_Trend_Gain, chrm12Split %in% c("p-Gain", "Whole Chrm Gain")) 


# Chrm 12: p-Gain q-Loss lower survival than whole, p-Gain q-Loss same as p-gain (p-Gain q-Loss trend lower)



# CHRM 16
TCGA_Patient_Split_Trend_Gain$chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm16)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm16Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm16Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm16Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = TCGA_Patient_Split_Trend_Gain)
#                                n events median 0.95LCL 0.95UCL
#chrm16Split=Neutral         4781   1271  109.0   101.8   131.5

splitvWhole16<- subset(TCGA_Patient_Split_Trend_Gain, chrm16Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvWhole16)
# p = 0.0451
splitvSplit16<- subset(TCGA_Patient_Split_Trend_Gain, chrm16Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvSplit16)
# p = 0.7
arm1vsWhole16<- subset(TCGA_Patient_Split_Trend_Gain, chrm16Split %in% c("p-Gain", "Whole Chrm Gain")) 
# Chrm 16: WHOLE CHRM GAIN lower survival than p-Gain q-Loss & p-Gain only



# CHRM 17
TCGA_Patient_Split_Trend_Gain$chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm17)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm17[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm17Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm17[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm17Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm17Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = TCGA_Patient_Split_Trend_Gain)
#                               n events median 0.95LCL 0.95UCL

splitvWhole17<- subset(TCGA_Patient_Split_Trend_Gain, chrm17Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvWhole17)
# p = 0.005
splitvSplit17<- subset(TCGA_Patient_Split_Trend_Gain, chrm17Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvSplit17)
# p = NS 0.2
arm1vsWhole17<- subset(TCGA_Patient_Split_Trend_Gain, chrm17Split %in% c("q-Gain", "Whole Chrm Gain")) 
#Chrm 17: p-Loss q-Gain lower survival than whole chrm. q-gain same as p-Loss q-Gain, but q-gain trends to lower survival



# CHRM 18 
TCGA_Patient_Split_Trend_Gain$chrm18Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm18)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm18[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm18Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm18[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Gain$chrm18Split[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm18[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Gain$chrm18Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 18 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm18.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = TCGA_Patient_Split_Trend_Gain)
#                                n events median 0.95LCL 0.95UCL

splitvWhole18<- subset(TCGA_Patient_Split_Trend_Gain, chrm18Split %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvWhole18)
# p = 0.005
splitvSplit18<- subset(TCGA_Patient_Split_Trend_Gain, chrm18Split %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvSplit18)
# p = 0.2
arm1vsWhole18<- subset(TCGA_Patient_Split_Trend_Gain, chrm18Split %in% c("p-Gain", "Whole Chrm Gain")) 
# Chrm 18 p-Gain q-Loss lower survival than whole. p-gain NS from p-Gain q-Loss


# Plot high vs low splitting cells survival curve: chrm 19
TCGA_Patient_Split_Trend_Gain$chrm19Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm19)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm19[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm19Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm19[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm19Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm19[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm19Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 19 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm19.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Split_Trend_Gain)
#                                 n events median 0.95LCL 0.95UCL

splitvWhole19<- subset(TCGA_Patient_Split_Trend_Gain, chrm19Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvWhole19)
# p =5e-07
splitvSplit19<- subset(TCGA_Patient_Split_Trend_Gain, chrm19Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvSplit19)
# p =0.007
arm1vsWhole19<- subset(TCGA_Patient_Split_Trend_Gain, chrm19Split %in% c("q-Gain", "Whole Chrm Gain")) 
# Chrm 19: p-Loss q-Gain has lower survival than whole, q-gain has lower survival than whole, but not as low as p-Loss q-Gain



# CHRM 20
TCGA_Patient_Split_Trend_Gain$chrm20Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Gain$Chrm20)){
  if(TCGA_Patient_Split_Trend_Gain$Chrm20[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Gain$chrm20Split[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm20[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_Gain$chrm20Split[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Gain$Chrm20[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Gain$chrm20Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, 
         data = TCGA_Patient_Split_Trend_Gain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 20 split", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm20.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = TCGA_Patient_Split_Trend_Gain)
#                               n events median 0.95LCL 0.95UCL

splitvWhole20<- subset(TCGA_Patient_Split_Trend_Gain, chrm20Split %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole20)
# p = NS
splitvSplit20<- subset(TCGA_Patient_Split_Trend_Gain, chrm20Split %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvSplit20)
# p = NS
arm1vsWhole20<- subset(TCGA_Patient_Split_Trend_Gain, chrm20Split %in% c("q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = arm1vsWhole20)
# p = NS 0.9

# Chrm 20: p-Loss q-Gain same as whole chrm and same as q-gain


dev.off()



TCGA_Patient_Split_Trend_Gain

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = TCGA_Patient_Split_Trend_Gain)

Survival.WholeSplit.Trend.Chrm_Gain<- data.frame( 
  Chromosome = as.numeric(c(1,2,3,4,5,  6,7,8,9,10,  11,12,  16,17,18,19,20)), 
  Difference.SplitOpposite.Gain= as.numeric(c(83.9 - 77.3,  33.9 -66.5,  52.6-79.6, 33.1-117.2,  51.9-93.0,  
                                              63.4 -96.8,  60.2 -90.9,  58.2- 102.8,  41.4- 109.0,  59.7- 84.2, 
                                              40.4- 65.9, 51.2 - 88.2, 
                                              102.3 - 96.7, 79.6 - NA, 65.2 - 84.3, 36.1-112.4, 59.1 - 65.0
  )), # median survival p-q opposite, minus whole chrm gain
  Difference.OneArmGain.Gain= as.numeric(c(92.0 -77.3,  44.6-66.5,  58.6-79.6, 58.5-117.2,  55.7 - 93.0,  
                                           80.7 - 96.8,   36.7 -90.9,  63.9- 102.8,  60.0- 109.0,  46.2- 84.2, 
                                           58.1 - 65.9, 69.1- 88.2, 
                                           102.1- 96.7, 49.2 - NA, 70.1 - 84.3, 58.6- 112.4, 57.2- 65.0
  )), # median survival one arm gain, minus whole chrm gain
  Difference.SplitOpposite.OneArmGain = as.numeric(c( 83.9-92.0,  33.9-44.6,  52.6-58.6, 33.1-58.5,  51.9-55.7,  
                                                      63.4- 80.7,  60.2 -36.7,  58.2- 63.9,  41.4- 60.0,  59.7- 46.2, 
                                                      40.4- 58.1, 51.2 - 69.1, 
                                                      102.3- 102.1, 79.6 - 49.2, 65.2- 70.1, 36.1-58.6, 59.1- 57.2
  )), # median survival p-q opposite minus one arm gain 
  p.value.SplitOpposite.Gain = as.numeric(c(0.1701938, 0.04018812, 5.580839e-06, 2.818235e-05, 6.319596e-09, 
                                            0.2534896,  6.579953e-06, 3.891777e-06, 0.0002983541, 0.02208313, 
                                            0.01411009, 0.01395197, 
                                            0.04514217, 0.004534468, 0.00474612, 4.960926e-07, 0.7080492
  )), 
  p.value.OneArmGain.Gain = as.numeric(c(0.02617978, 0.1048392, 0.03729562, 0.03149564, 1.790352e-05, 
                                         0.8792926, 0.003325178, 0.001027097, 0.5499797, 0.008577418, 
                                         0.08819198, 0.1112563, 
                                         0.4776202, 0.0004594065, 0.3733906, 0.003510754, 0.5141819
                                         
  )), 
  p.value.SplitOpposite.OneArmGain = as.numeric(c(0.003629669, 0.3273353, 0.02682348, 0.2267713, 0.4578595, 
                                                  0.5442964, 0.0547706, 0.8510352, 0.04079509, 0.6913493, 
                                                  0.5240138, 0.2345468, 
                                                  0.7250924, 0.2033016, 0.2456644, 0.08121242, 0.5534703
  ))
)

survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole7)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvSplit7)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = arm1vsWhole7)$pvalue


ggplot(Survival.WholeSplit.Trend.Chrm_Gain, aes(x= Difference.SplitOpposite.Gain, y= -log2(p.value.SplitOpposite.Gain))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-q opposite Split - Whole Chrm Gain", 
        y = "log2(p-value)",
        title = "Difference in survival p-q opposite split vs \nWhole Chrm Gain, per chromosome")
# 4x4
# plot.TCGA.Survival.Oppositesplit.WholeGain.pvalue_PerChrm_Gain.pdf


ggplot(Survival.WholeSplit.Trend.Chrm_Gain, aes(x= Difference.OneArmGain.Gain, y= -log2(p.value.OneArmGain.Gain))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n One arm gain - Whole Chrm Gain", 
        y = "log2(p-value)",
        title = "Difference in survival of One arm gain vs \nWhole Chrm Gain, per chromosome")
# 4x4
# plot.TCGA.Survival.OneArmGain.WholeGain.pvalue_PerChrm_Gain.pdf


ggplot(Survival.WholeSplit.Trend.Chrm_Gain, aes(x= Difference.SplitOpposite.OneArmGain, y= -log2(p.value.SplitOpposite.OneArmGain))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n Opposite Split - One arm gain \n <-Opposite split has lower survival | one arm split has lower survival ->", 
        y = "log2(p-value)",
        title = "Difference in survival of Opposite Split vs \nOne arm gain, per chromosome")
# 4x4
# plot.TCGA.Survival.Oppositesplit.OneArmGain.pvalue_PerChrm_Gain.pdf




write.csv(Survival.WholeSplit.Trend.Chrm_Gain, "TCGA.Survival.WholeSplit.Trend.PerChrm_Gain.csv")
write.csv(TCGA_Patient_Split_Trend_Gain, "TCGA_Patient_Split_Trend_Gain.csv")




            ##### Plot survival for split vs whole PAN-CANCER TREND, LOSS (TCGA):  #####

# Plot Whole CHrm Loss and Split chromosome reflecting arm level trends  
# Plot the different versions of split chromosomes: one arm reflecting pan-cancer trend, and both arms reflecting trend. 

pdf("plot.TCGA.Survival_LossTRENDSPLIT_NoBrain.pdf", width =5, height =4)

TCGA_Patient_Split_Trend_Loss<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )


# Plot high vs low splitting cells survival curve: chrm 1
TCGA_Patient_Split_Trend_Loss$chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm1)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm1[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm1Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm1Split[i]<- "p-Loss q-Gain"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm1[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm1Split[i]<- "p-Loss"
  }
}

# Chrm 1 trend
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Loss",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_Loss.pdf

splitvWhole1<- subset(TCGA_Patient_Split_Trend_Loss, chrm1Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole1)
# p =  
splitvsplit1<- subset(TCGA_Patient_Split_Trend_Loss, chrm1Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvsplit1)
# p =  
arm1vsWhole1<- subset(TCGA_Patient_Split_Trend_Loss, chrm1Split %in% c("p-Loss", "Whole Chrm Loss")) 

#Chrm 1: 




# CHROMOSOME 2
TCGA_Patient_Split_Trend_Loss$chrm2Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm9)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm2[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm2Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm2[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm2Split[i]<- "p-Gain q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm2[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm2Split[i]<- "q-Loss"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 2 Loss", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm2_Loss.pdf


splitvWhole2<- subset(TCGA_Patient_Split_Trend_Loss, chrm2Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvWhole2)
# p =  
splitvSplit2<- subset(TCGA_Patient_Split_Trend_Loss, chrm2Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm2Split, data = splitvSplit2)
# p = 
arm1vsWhole2<- subset(TCGA_Patient_Split_Trend_Loss, chrm2Split %in% c("q-Loss", "Whole Chrm Loss")) 

#Chrm 2: 


# CHRM 3
TCGA_Patient_Split_Trend_Loss$chrm3Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm3)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm3[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm3Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm3[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm3Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm3[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm3Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 3 Loss",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm3.pdf


splitvWhole3<- subset(TCGA_Patient_Split_Trend_Loss, chrm3Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvWhole3)
# p = 
splitvSplit3<- subset(TCGA_Patient_Split_Trend_Loss, chrm3Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm3Split, data = splitvSplit3)
# p = 
arm1vsWhole3<- subset(TCGA_Patient_Split_Trend_Loss, chrm3Split %in% c("p-Loss", "Whole Chrm Loss")) 

#Chrm 3: 



# CHRM 4
TCGA_Patient_Split_Trend_Loss$chrm4Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm9)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm4[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm4Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm4[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm4Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm4[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm4Split[i]<- "p-Gain q-Loss"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 4 Loss", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm4.pdf


splitvWhole4<- subset(TCGA_Patient_Split_Trend_Loss, chrm4Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvWhole4)
# p = 
splitvSplit4<- subset(TCGA_Patient_Split_Trend_Loss, chrm4Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm4Split, data = splitvSplit4)
# p = 
arm1vsWhole4<- subset(TCGA_Patient_Split_Trend_Loss, chrm4Split %in% c("q-Loss", "Whole Chrm Loss")) 

#Chrm 4:



# CHRM 5
TCGA_Patient_Split_Trend_Loss$chrm5Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm5)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm5[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm5Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm5[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm5Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm5[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm5Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 Loss",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm5.pdf

splitvWhole5<- subset(TCGA_Patient_Split_Trend_Loss, chrm5Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole5)
# p =  
splitvSplit5<- subset(TCGA_Patient_Split_Trend_Loss, chrm5Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvSplit5)
# p =   
arm1vsWhole5<- subset(TCGA_Patient_Split_Trend_Loss, chrm5Split %in% c("q-Loss", "Whole Chrm Loss")) 

#Chrm 5: 



# CHRM 6
TCGA_Patient_Split_Trend_Loss$chrm6Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm6)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm6[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm6Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm6[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm6Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm6[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm6Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 6 Loss",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm6.pdf

splitvWhole6<- subset(TCGA_Patient_Split_Trend_Loss, chrm6Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvWhole6)
# p= 
splitvSplit6<- subset(TCGA_Patient_Split_Trend_Loss, chrm6Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm6Split, data = splitvSplit6)
# p= 
arm1vsWhole6<- subset(TCGA_Patient_Split_Trend_Loss, chrm6Split %in% c("q-Loss", "Whole Chrm Loss")) 

#Chrm 6: 


# Plot high vs low splitting cells survival curve: chrm 7
TCGA_Patient_Split_Trend_Loss$chrm7Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm9)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm7[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm7Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm7[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm7Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm7[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm7Split[i]<- "p-Gain q-Loss"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 7 Loss", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm7.pdf

splitvWhole7<- subset(TCGA_Patient_Split_Trend_Loss, chrm7Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvWhole7)
# p = 
splitvSplit7<- subset(TCGA_Patient_Split_Trend_Loss, chrm7Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm7Split, data = splitvSplit7)
# p =  
arm1vsWhole7<- subset(TCGA_Patient_Split_Trend_Loss, chrm7Split %in% c("q-Loss", "Whole Chrm Loss")) 

#Chrm 7: 



# Plot high vs low splitting cells survival curve: chrm 8
TCGA_Patient_Split_Trend_Loss$chrm8Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm8)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm8[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm8Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm8[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm8Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm8[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm8Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 8 Loss",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm8.pdf

splitvWhole8<- subset(TCGA_Patient_Split_Trend_Loss, chrm8Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvWhole8)
# p = 
splitvSplit8<- subset(TCGA_Patient_Split_Trend_Loss, chrm8Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm8Split, data = splitvSplit8)
# p = 
arm1vsWhole8<- subset(TCGA_Patient_Split_Trend_Loss, chrm8Split %in% c("p-Loss", "Whole Chrm Loss")) 

#Chrm 8: 



# CHRM 9 
TCGA_Patient_Split_Trend_Loss$chrm9Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm9)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm9[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm9Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm9[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm9Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm9[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm9Split[i]<- "p-Loss q-Gain"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 9 Loss", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm9.pdf

splitvWhole9<- subset(TCGA_Patient_Split_Trend_Loss, chrm9Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvWhole9)
# p = 3e-04
splitvSplit9<- subset(TCGA_Patient_Split_Trend_Loss, chrm9Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm9Split, data = splitvSplit9)
# p = 0.04
arm1vsWhole9<- subset(TCGA_Patient_Split_Trend_Loss, chrm9Split %in% c("p-Loss", "Whole Chrm Loss")) 

#Chrm 9: 



# Chrm 10 
TCGA_Patient_Split_Trend_Loss$chrm10Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm10)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm10[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm10Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm10[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm10Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm10[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm10Split[i]<- "p-Gain q-Loss"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 Loss", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm10.pdf


splitvWhole10<- subset(TCGA_Patient_Split_Trend_Loss, chrm10Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvWhole10)
# p = 0.02
splitvSplit10<- subset(TCGA_Patient_Split_Trend_Loss, chrm10Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm10Split, data = splitvSplit10)
# p = NS
arm1vsWhole10<- subset(TCGA_Patient_Split_Trend_Loss, chrm10Split %in% c("q-Loss", "Whole Chrm Loss")) 

#Chrm 10: 



# Plot high vs low splitting cells survival curve: chrm 11
TCGA_Patient_Split_Trend_Loss$chrm11Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm11)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm11[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm11Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm11[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm11Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm11[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm11Split[i]<- "p-Loss q-Gain"
  }
}
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 11 Loss", x = "Months", y = "Survival probability")  
# Plot.TCGA.Survival.SplitChrm11.pdf

splitvWhole11<- subset(TCGA_Patient_Split_Trend_Loss, chrm11Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvWhole11)
# p = 0.002
splitvSplit11<- subset(TCGA_Patient_Split_Trend_Loss, chrm11Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm11Split, data = splitvSplit11)
# p = 0.5
arm1vsWhole11<- subset(TCGA_Patient_Split_Trend_Loss, chrm11Split %in% c("p-Loss", "Whole Chrm Loss")) 

# Chrm 11: 




# Plot high vs low splitting cells survival curve: chrm 12
TCGA_Patient_Split_Trend_Loss$chrm12Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm12)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm12[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm12Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm12[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm12Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm12[i] %in% c( "1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm12Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 12 Loss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm12.pdf

splitvWhole12<- subset(TCGA_Patient_Split_Trend_Loss, chrm12Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvWhole12)
# p = 0.01
splitvSplit12<- subset(TCGA_Patient_Split_Trend_Loss, chrm12Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm12Split, data = splitvSplit12)
# p = 0.2 NS
arm1vsWhole12<- subset(TCGA_Patient_Split_Trend_Loss, chrm12Split %in% c("q-Loss", "Whole Chrm Loss")) 


# Chrm 12: 



# CHRM 16
TCGA_Patient_Split_Trend_Loss$chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm16)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm16Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm16Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm16Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16.pdf


splitvWhole16<- subset(TCGA_Patient_Split_Trend_Loss, chrm16Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvWhole16)
# p = 0.0451
splitvSplit16<- subset(TCGA_Patient_Split_Trend_Loss, chrm16Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16Split, data = splitvSplit16)
# p = 0.7
arm1vsWhole16<- subset(TCGA_Patient_Split_Trend_Loss, chrm16Split %in% c("q-Loss", "Whole Chrm Loss")) 

# Chrm 16: 



# CHRM 17
TCGA_Patient_Split_Trend_Loss$chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm17)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm17[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm17Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm17[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm17Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm17Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Loss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17.pdf


splitvWhole17<- subset(TCGA_Patient_Split_Trend_Loss, chrm17Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvWhole17)
# p = 0.005
splitvSplit17<- subset(TCGA_Patient_Split_Trend_Loss, chrm17Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17Split, data = splitvSplit17)
# p = NS 0.2
arm1vsWhole17<- subset(TCGA_Patient_Split_Trend_Loss, chrm17Split %in% c("p-Loss", "Whole Chrm Loss")) 

#Chrm 17: 



# CHRM 18 
TCGA_Patient_Split_Trend_Loss$chrm18Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm18)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm18[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm18Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm18[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm18Split[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm18[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm18Split[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 18 Loss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm18.pdf

splitvWhole18<- subset(TCGA_Patient_Split_Trend_Loss, chrm18Split %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvWhole18)
# p = 
splitvSplit18<- subset(TCGA_Patient_Split_Trend_Loss, chrm18Split %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm18Split, data = splitvSplit18)
# p = 
arm1vsWhole18<- subset(TCGA_Patient_Split_Trend_Loss, chrm18Split %in% c("q-Loss", "Whole Chrm Loss")) 

# Chrm 18:


# Plot high vs low splitting cells survival curve: chrm 19
TCGA_Patient_Split_Trend_Loss$chrm19Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm19)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm19[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm19Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm19[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm19Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm19[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm19Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 19 Loss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm19.pdf

splitvWhole19<- subset(TCGA_Patient_Split_Trend_Loss, chrm19Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvWhole19)
# p =
splitvSplit19<- subset(TCGA_Patient_Split_Trend_Loss, chrm19Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm19Split, data = splitvSplit19)
# p =
arm1vsWhole19<- subset(TCGA_Patient_Split_Trend_Loss, chrm19Split %in% c("p-Loss", "Whole Chrm Loss")) 
# Chrm 19: 



# CHRM 20
TCGA_Patient_Split_Trend_Loss$chrm20Split<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Loss$Chrm20)){
  if(TCGA_Patient_Split_Trend_Loss$Chrm20[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Loss$chrm20Split[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm20[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_Loss$chrm20Split[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_Loss$Chrm20[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_Loss$chrm20Split[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, 
         data = TCGA_Patient_Split_Trend_Loss) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 20 Loss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm20.pdf

splitvWhole20<- subset(TCGA_Patient_Split_Trend_Loss, chrm20Split %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole20)
# p = 
splitvSplit20<- subset(TCGA_Patient_Split_Trend_Loss, chrm20Split %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvSplit20)
# p = 
arm1vsWhole20<- subset(TCGA_Patient_Split_Trend_Loss, chrm20Split %in% c("p-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = arm1vsWhole20)
# p = 

# Chrm 20: 


dev.off()



TCGA_Patient_Split_Trend_Loss

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Split_Trend_Loss)

Survival.WholeSplit.Trend.Chrm_Loss<- data.frame( 
  Chromosome = as.numeric(c(1,2,3,4,5,  6,7,8,9,10,  11,12,  16,17,18,19,20)), 
  Difference.SplitOpposite.Loss= as.numeric(c(83.9- NA,  33.9- 162.1,  52.6- 112.6,  33.1- 61.4, 51.9- 226.0, 
                                              63.4- 84.3,  36.7- 55.6,  58.2- 107.1, 41.4- 59.4,  59.7- 92.0, 
                                              40.4- 96.2,  51.2- 72.1,  
                                              102.3 - 55.2, 79.6- 59.7,  65.2-81.6, 36.1-72.9, 59.1 - 55.5
  )), # median survival p-q opposite, minus whole chrm gain
  Difference.OneArmLoss.Loss= as.numeric(c(113.8- NA,  86.8- 162.1,  73.2- 112.6,  44.3- 61.4, 58.1- 226.0, 
                                           64.3- 84.3,  78.2- 55.6,  80.8- 107.1, 57.1-59.4,  63.1- 92.0, 
                                           44.3- 96.2,  54.9- 72.1,  
                                           72.4- 55.2, 71.3- 59.7,  48.3- 81.6, 38.2- 72.9, 77.3- 55.5
  )), # median survival one arm gain, minus whole chrm gain
  Difference.SplitOpposite.OneArmLoss = as.numeric(c( 83.9-113.8,  33.9- 86.8,  52.6- 73.2,  33.1- 44.3, 51.9- 58.1, 
                                                      63.4- 64.3,  36.7- 78.2,  58.2- 80.8, 41.4- 57.1,  59.7- 63.1, 
                                                      40.4- 44.3,  51.2- 54.9,  
                                                      102.3- 72.4, 79.6-71.3,  65.2-48.3, 36.1- 38.2, 59.1- 77.3
  )), # median survival p-q opposite minus one arm gain 
  
  p.value.SplitOpposite.Loss = as.numeric(c(8.530816e-05, 3.994126e-07, 5.691893e-07, 0.06390227, 9.812265e-07, 
                                            0.3631908, 0.096309, 5.608621e-05, 0.01137122, 0.009261008, 
                                            0.002078795, 0.2629148, 
                                            4.805726e-09, 0.8884761, 0.004815341, 0.0067915, 0.7991882
  )), 
  p.value.OneArmLoss.Loss = as.numeric(c(0.005293952, 0.009919684, 0.1643767, 0.082734, 0.0002951947, 
                                         0.2361196, 0.3405587, 0.03327952, 0.2722067, 0.3840379, 
                                         2.233846e-05, 0.4816343, 
                                         0.01705635, 0.7144629, 0.0007121184, 0.00036189, 0.8618612
                                         
  )), 
  p.value.SplitOpposite.OneArmLoss = as.numeric(c(0.2690226, 0.04295653, 0.0003525575, 0.5098905, 0.423873, 
                                                  0.9586109, 0.02404536, 0.004893763, 0.09695985, 0.08273985, 
                                                  0.6914025, 0.9350674, 
                                                  3.833523e-05, 0.6501017, 0.9220195, 0.78739, 0.6485916
  ))
)

survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvWhole20)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = arm1vsWhole20)$pvalue
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm20Split, data = splitvSplit20)$pvalue

a


ggplot(Survival.WholeSplit.Trend.Chrm_Loss, aes(x= Difference.SplitOpposite.Loss, y= -log2(p.value.SplitOpposite.Loss))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n p-q opposite Split - Whole Chrm Loss", 
        y = "log2(p-value)",
        title = "Difference in survival p-q opposite split vs \nWhole Chrm Loss, per chromosome")
# 4x4
# plot.TCGA.Survival.Oppositesplit.WholeLoss.pvalue_PerChrm_Loss.pdf


ggplot(Survival.WholeSplit.Trend.Chrm_Loss, aes(x= Difference.OneArmLoss.Loss, y= -log2(p.value.OneArmLoss.Loss))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n One arm loss - Whole Chrm Loss", 
        y = "log2(p-value)",
        title = "Difference in survival of One arm loss vs \nWhole Chrm Loss, per chromosome")
# 4x4
# plot.TCGA.Survival.OneArmLoss.WholeLoss.pvalue_PerChrm_Loss.pdf


ggplot(Survival.WholeSplit.Trend.Chrm_Loss, aes(x= Difference.SplitOpposite.OneArmLoss, y= -log2(p.value.SplitOpposite.OneArmLoss))) +
  geom_point()+
  theme_classic()+ 
  geom_text(aes(label=as.character(Chromosome)), hjust=0,vjust=0)+
  labs( x = "Difference in median survival\n Opposite Split - One arm Loss \n <-Opposite split has lower survival | one arm split has lower survival ->", 
        y = "log2(p-value)",
        title = "Difference in survival of Opposite Split vs \nOne arm Loss, per chromosome")
# 4x4
# plot.TCGA.Survival.Oppositesplit.OneArmLoss.pvalue_PerChrm_Loss.pdf



write.csv(Survival.WholeSplit.Trend.Chrm_Loss, "TCGA.Survival.WholeSplit.Trend.PerChrm_Loss.csv")
write.csv(TCGA_Patient_Split_Trend_Loss, "TCGA_Patient_Split_Trend_Loss.csv")



  #### Chrm 16  p-q split#####
# While p-gain and q-loss is most common in TCGA and MSK, p-loss is more common in DepMap. 
# Survival curves show p-gain q-loss has longer survival than whole chrm loss or whole chrm gain. 
# HOWEVER!!! p-loss q-gain, which is less common in tumors, does lead to lower survival. 

# ALSO! p-Gain q-Loss (most common form in TCGA and MSK) has lower survival than neutral and 
# equal to or lower survival than whole chrm when you exclude breast cancer. 
# p-Gain q-Loss is very common in breast cancer, but it does not decrease survival.
# Might be subtype or mutation specific effect. 

TCGA_Patient_Split_Trend<- TCGA_Patient_Split_Trend_Gain



# CHRM 16
TCGA_Patient_Split_Trend$chrm16_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend$Chrm16)){
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend$chrm16_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend$chrm16_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend$chrm16_gain[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend$chrm16_gain[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, 
         data = TCGA_Patient_Split_Trend) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Gain pGainqLoss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Gain2.pdf

A<- subset(TCGA_Patient_Split_Trend, chrm16_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = A)$pvalue
# p = 0.05131647
B<- subset(TCGA_Patient_Split_Trend, chrm16_gain %in% c("q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = B)$pvalue
# p = 0.001578252
C<- subset(TCGA_Patient_Split_Trend, chrm16_gain %in% c("Whole Chrm Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = C)$pvalue
# p = 0.9193716 NS


TCGA_Patient_Split_Trend$chrm16_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend$Chrm16)){
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend$chrm16_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend$chrm16_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend$chrm16_loss[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend$chrm16_loss[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, 
         data = TCGA_Patient_Split_Trend) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss pGain qLoss", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Loss2.pdf

A<- subset(TCGA_Patient_Split_Trend, chrm16_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, data = A)$pvalue
# p = 0.1389828
B<- subset(TCGA_Patient_Split_Trend, chrm16_loss %in% c("p-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, data = B)$pvalue
# p = 0.0368492
C<- subset(TCGA_Patient_Split_Trend, chrm16_loss %in% c("Whole Chrm Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, data = C)
# p = 1e-09

# p-loss and q-Gain uncommon, but does lower survival



# p-gain q-Loss is very common in BREAST CANCER
# Breast only
TCGA_Patient_Split_Trend_Breast<- subset(TCGA_Patient_Split_Trend, CANCER_TYPE == "Breast Cancer")

TCGA_Patient_Split_Trend_Breast$chrm16_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Breast$Chrm16)){
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_gain[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_gain[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, 
         data = TCGA_Patient_Split_Trend_Breast) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Gain Breast Cancer", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16GAIN_BREASTONLY.pdf

A<- subset(TCGA_Patient_Split_Trend_Breast, chrm16_gain %in% c("p-Gain q-Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = A)$pvalue
# p = 0.9406967

# p-Gain q-Loss is no different from neutral copy number in breast
# this may be influenced by subtype? gain-loss is mostly lumA and lumB subtype, loss is mostly Basal subtype


TCGA_Patient_Split_Trend_Breast$chrm16_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_Breast$Chrm16)){
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_loss[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_Breast$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_Breast$chrm16_loss[i]<- "p-Gain q-Loss"
  }
}

# TCGA  chrm 16 BREAST CANCER 16 loss: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, 
         data = TCGA_Patient_Split_Trend_Breast) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss Breast Cancer", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16LOSS_BREASTONLY.pdf

A<- subset(TCGA_Patient_Split_Trend_Breast, chrm16_gain %in% c("p-Gain q-Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = A)$pvalue
# p = 0.9406967



# BREAST CANCER 16 p-q split vs whole: PER SUBTYPE: 
# Lim B is HER2-positive but ER and/or PR positive

TCGA_Patient_Split_Trend_Breast<- subset(TCGA_Patient_Split_Trend, CANCER_TYPE == "Breast Cancer")
TCGA_Patient_Split_Trend_BreastLaminB<- subset(TCGA_Patient_Split_Trend, SUBTYPE == "BRCA_LumB")

TCGA_Patient_Split_Trend_BreastLaminB$chrm16_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16)){
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_gain[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_gain[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, 
         data = TCGA_Patient_Split_Trend_BreastLaminB) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Gain Breast Cancer: BRCA_LumB", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BreastLuminB.pdf
# Neutral copy common


TCGA_Patient_Split_Trend_BreastLaminB$chrm16_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16)){
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_loss[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminB$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_BreastLaminB$chrm16_loss[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, 
         data = TCGA_Patient_Split_Trend_BreastLaminB) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss Breast Cancer: BRCA_LumB", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BreastLuminB_Loss.pdf
# Neutral copy common


# Lamin A is HER2-negative but ER and/or PR positive
TCGA_Patient_Split_Trend_Breast<- subset(TCGA_Patient_Split_Trend, CANCER_TYPE == "Breast Cancer")
TCGA_Patient_Split_Trend_BreastLaminA<- subset(TCGA_Patient_Split_Trend, SUBTYPE == "BRCA_LumA")

TCGA_Patient_Split_Trend_BreastLaminA$chrm16_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16)){
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_gain[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_gain[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Lamin A: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, 
         data = TCGA_Patient_Split_Trend_BreastLaminA) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Gain Breast Cancer: BRCA_LumA", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BreastLuminA.pdf
# p-Gain q-Loss very common in LumA BRCA


TCGA_Patient_Split_Trend_BreastLaminA$chrm16_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16)){
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_loss[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_BreastLaminA$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_BreastLaminA$chrm16_loss[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Lamin A: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, 
         data = TCGA_Patient_Split_Trend_BreastLaminA) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss Breast Cancer: BRCA_LumA", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BreastLuminA.pdf
# p-Gain q-Loss very common in LumA BRCA



# Basel is Triple negative BRCA
TCGA_Patient_Split_Trend_Breast<- subset(TCGA_Patient_Split_Trend, CANCER_TYPE == "Breast Cancer")
TCGA_Patient_Split_Trend_BreastBasel<- subset(TCGA_Patient_Split_Trend, SUBTYPE == "BRCA_Basal")

TCGA_Patient_Split_Trend_BreastBasel$chrm16_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_BreastBasel$Chrm16)){
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_gain[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_gain[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Basel: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, 
         data = TCGA_Patient_Split_Trend_BreastBasel) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Gain Breast Cancer: Basel BRCA", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BreastBasel.pdf
# Neutral and whole chrm gain common


TCGA_Patient_Split_Trend_BreastBasel$chrm16_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_BreastBasel$Chrm16)){
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_loss[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_BreastBasel$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_BreastBasel$chrm16_loss[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Basel: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, 
         data = TCGA_Patient_Split_Trend_BreastBasel) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss Breast Cancer: Basel BRCA", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_BreastBasel_Loss.pdf
# Neutral and whole chrm gain common



## Plot frequency of aneuploidy 16 split/whole in BRCA subtypes: 
TCGA_Patient_Split_Trend_Breast2<- subset(TCGA_Patient_Split_Trend_Breast, 
                                          Chrm16 %in% c("00", "11", "-1-1", "01", "10", "-10", "0-1", "1-1", "-11")
                                          & SUBTYPE %in% c("BRCA_Basal", "BRCA_Her2", "BRCA_LumA", "BRCA_LumB", "BRCA_Normal"))
table(TCGA_Patient_Split_Trend_Breast2$SUBTYPE)
#NA     BRCA_Basal   BRCA_Her2   BRCA_LumA   BRCA_LumB BRCA_Normal 
#70          97          52         434         151          25  

ggplot(TCGA_Patient_Split_Trend_Breast2, aes(x=SUBTYPE, fill=Chrm16))+
  geom_bar(position="fill")
#Plot.TCGA.SplitChrm16_BreastSUBTYPE_bargraph.pdf


table(subset(TCGA_Patient_Split_Trend, Chrm16 %in% c("1-1"))$CANCER_TYPE)
ggplot(subset(TCGA_Patient_Split_Trend, Chrm16 %in% c("1-1")), aes(x=CANCER_TYPE))+
  geom_bar()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
#Plot.TCGA.SplitChrm16_PerType.pdf


survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ SUBTYPE, 
         data = TCGA_Patient_Split_Trend_Breast2) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Survival per BRCA SUBTYPE", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.BRCA.SUBTYPE.pdf


# p-gain q-Loss is very common in BREAST CANCER
# Remove breast cancer: 
TCGA_Patient_Split_Trend_NoBreast<- subset(TCGA_Patient_Split_Trend, CANCER_TYPE != "Breast Cancer")

TCGA_Patient_Split_Trend_NoBreast$chrm16_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_NoBreast$Chrm16)){
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("10")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_gain[i]<- "p-Gain"
  }
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_gain[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, 
         data = TCGA_Patient_Split_Trend_NoBreast) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Gain (No Breast Cancer)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Gain_NoBreastCancer.pdf

A<- subset(TCGA_Patient_Split_Trend_NoBreast, chrm16_gain %in% c("p-Gain q-Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = A)$pvalue
# p = 0.001264264
A<- subset(TCGA_Patient_Split_Trend_NoBreast, chrm16_gain %in% c("p-Gain q-Loss", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = A)$pvalue
# p = 0.002963054
A<- subset(TCGA_Patient_Split_Trend_NoBreast, chrm16_gain %in% c("p-Gain q-Loss", "p-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_gain, data = A)$pvalue
# p = 0.06194065

# This makes since. p-gain q-loss has lower survival than whole gain or neutral



TCGA_Patient_Split_Trend_NoBreast$chrm16_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_NoBreast$Chrm16)){
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("0-1")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_loss[i]<- "q-Loss"
  }
  if(TCGA_Patient_Split_Trend_NoBreast$Chrm16[i] %in% c("1-1")) {
    TCGA_Patient_Split_Trend_NoBreast$chrm16_loss[i]<- "p-Gain q-Loss"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, 
         data = TCGA_Patient_Split_Trend_NoBreast) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 Loss (No Breast Cancer)", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Loss_NoBreastCancer.pdf

A<- subset(TCGA_Patient_Split_Trend_NoBreast, chrm16_loss %in% c("p-Gain q-Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, data = A)$pvalue
# p = 0.001264264
B<- subset(TCGA_Patient_Split_Trend_NoBreast, chrm16_loss %in% c("p-Gain q-Loss", "q-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, data = B)$pvalue
# p = NS
C<- subset(TCGA_Patient_Split_Trend_NoBreast, chrm16_loss %in% c("p-Gain q-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm16_loss, data = C)$pvalue
# p = NS

# loss of 16 has about same effect as split 16 in non-breast. 
# non-breast cancer! 



# Conclusion 16: 16 Splitting is very common in breast cancer. 16 splitting is associated with BRCA types 
# Lumin A and Lumin B, but is uncommon in triple negative breast cancer (Basel). LuminA has longer survival 
# than other BRCA types, influencing Chrm 16 splitting survival curves. 
# When you remove BRCA, p-q split reduces patient survival relative to whole GAIN or neutral chromosomes. but same as 16 LOSS in non-breast types



  #### Chrm 1   p-q split#####
# Why Chrm 1 whole chrm loss/gain? 
# TP53 speicific effect due to MDM4? 

# CHRM 1
TCGA_Patient_Split_Trend$chrm1_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend$Chrm1)){
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("00")) {
    TCGA_Patient_Split_Trend$chrm1_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("11")) {
    TCGA_Patient_Split_Trend$chrm1_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("01")) {
    TCGA_Patient_Split_Trend$chrm1_gain[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend$chrm1_gain[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, 
         data = TCGA_Patient_Split_Trend) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Gain pLossqGain", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Gain2.pdf

A<- subset(TCGA_Patient_Split_Trend, chrm1_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = A)$pvalue
# p = 0.003629669
B<- subset(TCGA_Patient_Split_Trend, chrm1_gain %in% c("q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = B)$pvalue
# p = 0.02617978
C<- subset(TCGA_Patient_Split_Trend, chrm1_gain %in% c("Whole Chrm Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = C)$pvalue
# p = 0.002504107

# This is odd: whole chromosome gain and p-loss q-gain have same low survival

# p-gain q-loss has 9 samples including 3 melanoma and 3 sarcoma
# p-gain has 42 samples including 7 melanoma and 8 ovarian, and 3 sarcoma (tissue type specific -gain?) 



TCGA_Patient_Split_Trend$chrm1_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend$Chrm1)){
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("00")) {
    TCGA_Patient_Split_Trend$chrm1_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend$chrm1_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend$chrm1_loss[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend$chrm1_loss[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, 
         data = TCGA_Patient_Split_Trend) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Loss pLossqGain", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_Loss2.pdf

A<- subset(TCGA_Patient_Split_Trend, chrm1_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = A)$pvalue
# p = 0.2690226 NS
B<- subset(TCGA_Patient_Split_Trend, chrm1_loss %in% c("p-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = B)$pvalue
# p = 0.005293952
C<- subset(TCGA_Patient_Split_Trend, chrm1_loss %in% c("Whole Chrm Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = C)$pvalue
# p = 0.07606867 NS

# This makes sense: loss longer survival. p-loss and p-loss q-gain shorter survival than whole chrm loss or neutral




## TP53-WT ONLY
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Split_Trend_TP53WT<- subset(TCGA_Patient_Split_Trend, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )
TCGA_Patient_Split_Trend_TP53WT<- subset(TCGA_Patient_Split_Trend_TP53WT, Sample %in% TCGA_TP53WT)


# CHRM 1
TCGA_Patient_Split_Trend_TP53WT$chrm1_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53WT$Chrm1)){
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_gain[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_gain[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, 
         data = TCGA_Patient_Split_Trend_TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Gain pLossqGain TP53WT", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_Gain_TP53WT.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm1_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = A)$pvalue
# p = NS
B<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm1_gain %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = B)$pvalue
# p = NS !!
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm1_gain %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = C)$pvalue
# p = 0.0007118669 




TCGA_Patient_Split_Trend_TP53WT$chrm1_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53WT$Chrm1)){
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_loss[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm1_loss[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, 
         data = TCGA_Patient_Split_Trend_TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Loss pLossqGain TP53-WT", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_Loss_TP53WT.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm1_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = A)$pvalue
# p = NS
B<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm1_loss %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = B)$pvalue
# p = 0.002052804
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm1_loss %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = C)$pvalue
# p = 0.0007118669





## TP53-Mut ONLY
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Split_Trend_TP53Mut<- subset(TCGA_Patient_Split_Trend, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )
TCGA_Patient_Split_Trend_TP53Mut<- subset(TCGA_Patient_Split_Trend_TP53Mut, Sample %in% TCGA_TP53Mut)


# CHRM 1
TCGA_Patient_Split_Trend_TP53Mut$chrm1_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53Mut$Chrm1)){
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_gain[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_gain[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, 
         data = TCGA_Patient_Split_Trend_TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Gain pLossqGain TP53-Mut", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Gain_TP53WT.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm1_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = A)$pvalue
# p = 0.04910589. (q-gain only slightly longer survival)
B<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm1_gain %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = B)$pvalue
# p = 0.4272659 NS
C<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm1_gain %in% c("Whole Chrm Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_gain, data = C)$pvalue
# p = 0.8643598 NS



TCGA_Patient_Split_Trend_TP53Mut$chrm1_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53Mut$Chrm1)){
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_loss[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm1[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm1_loss[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, 
         data = TCGA_Patient_Split_Trend_TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 Loss pLossqGain TP53-Mut", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_Loss_TP53Mut.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm1_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = A)$pvalue
# p = 0.6457923 NS
B<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm1_loss %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = B)$pvalue
# p = 0.01662331
C<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm1_loss %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1_loss, data = C)$pvalue
# p = 0.3886765 NS



## Conclusions: chrm 1: 
# TP53-Mutant cancers do not benefit from 1q splitting 
# whole 1 gain lower survival than whole 1 loss
# in TP53-WT p-loss q-gain lower survival than neutral, and loss, but same as whole chrm Gain
# 1q splitting most common p-q arm splitting, ~75% of tumors with chrm 1 aneuploidy have a split. 
# Paper (girith et al.) show 1q trisomy is beneficial to TP53-WT cells due to MDM4 based TP53 inhibition, among other genes. 
# p-q splitting could be a tissue type specific effect. 


  #### Chrm 17   p-q split#####
# Why Chrm 17 whole chrm loss/gain? 
# TP53 specific effect due to TP53 on 17? 

# CHRM 17
TCGA_Patient_Split_Trend$chrm17_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend$Chrm17)){
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("00")) {
    TCGA_Patient_Split_Trend$chrm17_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("11")) {
    TCGA_Patient_Split_Trend$chrm17_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("01")) {
    TCGA_Patient_Split_Trend$chrm17_gain[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend$chrm17_gain[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, 
         data = TCGA_Patient_Split_Trend) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Gain pLossqGain", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_Gain2.pdf

A<- subset(TCGA_Patient_Split_Trend, chrm17_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = A)$pvalue
# p = 0.2033016
B<- subset(TCGA_Patient_Split_Trend, chrm17_gain %in% c("q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = B)$pvalue
# p = 0.0004594065
C<- subset(TCGA_Patient_Split_Trend, chrm17_gain %in% c("Whole Chrm Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = C)$pvalue
# p = 0.9617086

# 


TCGA_Patient_Split_Trend$chrm17_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend$Chrm17)){
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("00")) {
    TCGA_Patient_Split_Trend$chrm17_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend$chrm17_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend$chrm17_loss[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend$chrm17_loss[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, 
         data = TCGA_Patient_Split_Trend) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Loss pLossqGain", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_Loss2.pdf

A<- subset(TCGA_Patient_Split_Trend, chrm17_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = A)$pvalue
# p = 0.6501017 NS
B<- subset(TCGA_Patient_Split_Trend, chrm17_loss %in% c("p-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = B)$pvalue
# p = 0.7144629 NS
C<- subset(TCGA_Patient_Split_Trend, chrm17_loss %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = C)$pvalue
# p = 1.179332e-05
# All aneuploid (whole & split) with p-loss reduces survival over neutral
# NS between split and whole




## TP53-WT ONLY
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Split_Trend_TP53WT<- subset(TCGA_Patient_Split_Trend, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )
TCGA_Patient_Split_Trend_TP53WT<- subset(TCGA_Patient_Split_Trend_TP53WT, Sample %in% TCGA_TP53WT)


# CHRM 17 TP53WT
TCGA_Patient_Split_Trend_TP53WT$chrm17_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53WT$Chrm1)){
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_gain[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_gain[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, 
         data = TCGA_Patient_Split_Trend_TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Gain pLossqGain TP53WT", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_Gain_TP53WT.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = A)$pvalue
# p = 0.03332004
B<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_gain %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = B)$pvalue
# p = NS
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_gain %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = C)$pvalue
# p =  NS
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_gain %in% c("Whole Chrm Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = C)$pvalue
# p =  NS
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_gain %in% c("q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = C)$pvalue
# p =  0.000445443
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_gain %in% c("q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = C)$pvalue
# p =  0.0006125107


#q-gain only lowers survival in TP53-WT more than Neutral or whole gain



TCGA_Patient_Split_Trend_TP53WT$chrm17_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53WT$Chrm17)){
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_loss[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53WT$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53WT$chrm17_loss[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, 
         data = TCGA_Patient_Split_Trend_TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Loss pLossqGain TP53-WT", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_Loss_TP53WT.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = A)$pvalue
# p = NS
B<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_loss %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = B)$pvalue
# p = NS
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_loss %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = C)$pvalue
# p = NS

C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_loss %in% c("p-Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = C)$pvalue
# p = 0.004194882
C<- subset(TCGA_Patient_Split_Trend_TP53WT, chrm17_loss %in% c("p-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = C)$pvalue
# p = 0.04576091




## TP53-Mut ONLY
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Split_Trend_TP53Mut<- subset(TCGA_Patient_Split_Trend, !CANCER_TYPE %in% c("Glioma", "Glioblastoma") )
TCGA_Patient_Split_Trend_TP53Mut<- subset(TCGA_Patient_Split_Trend_TP53Mut, Sample %in% TCGA_TP53Mut)


# CHRM 17
TCGA_Patient_Split_Trend_TP53Mut$chrm17_gain<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53Mut$Chrm17)){
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_gain[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("11")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_gain[i]<- "Whole Chrm Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("01")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_gain[i]<- "q-Gain"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_gain[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, 
         data = TCGA_Patient_Split_Trend_TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Gain pLossqGain TP53-Mut", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_Gain_TP53Mut.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_gain %in% c("p-Loss q-Gain", "q-Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = A)$pvalue
# p = NS
B<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_gain %in% c("p-Loss q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = B)$pvalue
# p = NS
C<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_gain %in% c("Whole Chrm Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = C)$pvalue
# p = NS
A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_gain %in% c("q-Gain", "Whole Chrm Gain")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = A)$pvalue
# NS
A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_gain %in% c("q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_gain, data = A)$pvalue
# NS
# All NS


TCGA_Patient_Split_Trend_TP53Mut$chrm17_loss<- NA
for (i in 1:length(TCGA_Patient_Split_Trend_TP53Mut$Chrm17)){
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("00")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_loss[i]<- "Neutral"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("-1-1")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_loss[i]<- "Whole Chrm Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("-10")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_loss[i]<- "p-Loss"
  }
  if(TCGA_Patient_Split_Trend_TP53Mut$Chrm17[i] %in% c("-11")) {
    TCGA_Patient_Split_Trend_TP53Mut$chrm17_loss[i]<- "p-Loss q-Gain"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, 
         data = TCGA_Patient_Split_Trend_TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 Loss pLossqGain TP53-Mut", 
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_Loss_TP53Mut.pdf

A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_loss %in% c("p-Loss q-Gain", "p-Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = A)$pvalue
# p = NS
B<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_loss %in% c("p-Loss q-Gain", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = B)$pvalue
# p = NS
C<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_loss %in% c("p-Loss q-Gain", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = C)$pvalue
# p = NS
A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_loss %in% c("p-Loss", "Whole Chrm Loss")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = A)$pvalue
# p = NS
A<- subset(TCGA_Patient_Split_Trend_TP53Mut, chrm17_loss %in% c("p-Loss", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm17_loss, data = A)$pvalue
# p = NS
# All NS


## Conclusions: chrm 17: 
# split 17, but only one arm: q-gain and p-loss have lower survival than whole chrm gain/loss or neutral in TP53-WT, 
# but not in TP53-Mutant
# q-gain specifically lowers survival in TP53-WT cells 



        ##### Plot survival for split vs neutral vs whole aneuploid, per chromosomes per tissue type(TCGA):  #####

# Plot whole chrm vs p-q split chrm survival curve for tissue types
TCGA_Patient_Aneu.Split$chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$Chrm1)){
  if(TCGA_Patient_Aneu.Split$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split$chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, 
         data = TCGA_Patient_Aneu.Split) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split)
# Median survival: Neutral: 88.9 months. 
# Median survival: p-q split: 89.1 months. 
# Median survival: Whole chrm: 101.8  months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = TCGA_Patient_Aneu.Split)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split, chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm1Split, data = splitvWhole)
# p = NS 



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 10 Glioblastoma: 

TCGA_Patient_Aneu.Split.GBM<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Glioblastoma")

for (i in 1:length(TCGA_Patient_Aneu.Split.GBM$Chrm5)){
  if(TCGA_Patient_Aneu.Split.GBM$Chrm10[i]== "00") {
    TCGA_Patient_Aneu.Split.GBM$Chrm10Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.GBM$Chrm10[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.GBM$Chrm10Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.GBM$Chrm10[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.GBM$Chrm10Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, 
         data = TCGA_Patient_Aneu.Split.GBM) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Glioblastoma Chrm 10 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm10_GBM.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = TCGA_Patient_Aneu.Split.GBM)
#                                   n events median 0.95LCL 0.95UCL
#Chrm10Split=Neutral               99     75   15.6    12.7    19.8
#Chrm10Split=p-q split             35     25   22.7    16.4    65.3
#Chrm10Split=Whole Chrm Aneuploid 429    364   13.6    12.3    14.5

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = TCGA_Patient_Aneu.Split.GBM)
x$pvalue
# p-value = 3.223798e-05
splitvWhole<- subset(TCGA_Patient_Aneu.Split.GBM, Chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = splitvWhole)
# p = 1e-04 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.GBM, Chrm10Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = splitvNeutral)
# p = 0.04 (NS?) 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.GBM, Chrm10Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = WholevNeutral)
# p = 0.007


# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 10 Glioma: 
TCGA_Patient_Aneu.Split.Glioma<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Glioma")

for (i in 1:length(TCGA_Patient_Aneu.Split.Glioma$Chrm5)){
  if(TCGA_Patient_Aneu.Split.Glioma$Chrm10[i]== "00") {
    TCGA_Patient_Aneu.Split.Glioma$Chrm10Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.Glioma$Chrm10[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.Glioma$Chrm10Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.Glioma$Chrm10[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.Glioma$Chrm10Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, 
         data = TCGA_Patient_Aneu.Split.Glioma) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Glioma Chrm 10 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm10_Glioma.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = TCGA_Patient_Aneu.Split.Glioma)
#                                   n events median 0.95LCL 0.95UCL
#Chrm10Split=Neutral              399     72   95.6    80.0   139.0
#Chrm10Split=p-q split             36     11  117.4    41.1      NA
#Chrm10Split=Whole Chrm Aneuploid  71     42   21.3    18.4    26.8

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = TCGA_Patient_Aneu.Split.Glioma)
x$pvalue
# p-value = 4.754471e-37
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Glioma, Chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = splitvWhole)
# p = 7e-05 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.Glioma, Chrm10Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = splitvNeutral)
# p = 0.02 (NS?) 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.Glioma, Chrm10Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = WholevNeutral)
# p = <2e-16



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 10 Glioma: 
TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split.NoBrain$Chrm10Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain$Chrm10)){
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm10[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm10Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm10[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm10Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm10[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm10Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 10 split (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm10_NoBrain.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = TCGA_Patient_Aneu.Split.NoBrain)
#                                    n events median 0.95LCL 0.95UCL
#Chrm10Split=Neutral              5325   1316  112.5   100.1   122.8
#Chrm10Split=p-q split             858    333   57.8    46.8    64.8
#Chrm10Split=Whole Chrm Aneuploid 1332    456   90.7    73.6   113.5

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = TCGA_Patient_Aneu.Split.NoBrain)
x$pvalue
# p-value = 8.526068e-18
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm10Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = splitvWhole)
# p = 1e-04 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm10Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = splitvNeutral)
# p = <2e-16 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm10Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm10Split, data = WholevNeutral)
# p = 2e-05




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 breast: 
TCGA_Patient_Aneu.Split.Breast<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE ==  "Breast Cancer")
TCGA_Patient_Aneu.Split.Breast$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.Breast$Chrm16)){
  if(TCGA_Patient_Aneu.Split.Breast$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.Breast$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.Breast$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.Breast$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.Breast$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.Breast$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.Breast) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Breast Cancer Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Breast_NS.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.Breast)
#                                    n events median 0.95LCL 0.95UCL
#Chrm16Split=Neutral              212     27     NA     114      NA
#Chrm16Split=p-q split            536     71    129     112      NA
#Chrm16Split=Whole Chrm Aneuploid  81     14    114     114      NA

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.Breast)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Breast, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.Breast, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.Breast, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 Melanoma: 
TCGA_Patient_Aneu.Split.Mel<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE ==  "Melanoma")
TCGA_Patient_Aneu.Split.Mel$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.Mel$Chrm16)){
  if(TCGA_Patient_Aneu.Split.Mel$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.Mel$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.Mel$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.Mel$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.Mel$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.Mel$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.Mel) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Melanoma Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Melanoma_NS.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.Mel)
#                                    n events median 0.95LCL 0.95UCL
# Chrm16Split=Neutral              218    110   89.1    61.5     127
#Chrm16Split=p-q split             72     35   66.7    50.1     111
#Chrm16Split=Whole Chrm Aneuploid  66     34   72.1    55.6     177

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.Mel)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Mel, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.Mel, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.Mel, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 Hepatobiliary: 
TCGA_Patient_Aneu.Split.Hepa<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE ==  "Hepatobiliary Cancer")
TCGA_Patient_Aneu.Split.Hepa$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.Hepa$Chrm16)){
  if(TCGA_Patient_Aneu.Split.Hepa$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.Hepa$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.Hepa$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.Hepa$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.Hepa$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.Hepa$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.Hepa) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Hepatobiliary Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Hepatobiliary_NS.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.Hepa)
#                                   n events median 0.95LCL 0.95UCL
#Chrm16Split=Neutral              185     61   58.9    45.6    83.6
#Chrm16Split=p-q split            126     47   90.7    37.8      NA
#Chrm16Split=Whole Chrm Aneuploid   8      1     NA      NA      NA

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.Hepa)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Hepa, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.Hepa, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.Hepa, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 TP53WT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.TP53WT<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT)


TCGA_Patient_Aneu.Split.TP53WT$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.TP53WT$Chrm16)){
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-WT Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_TP53WT.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.TP53WT)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.TP53WT)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 TP53WT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.TP53Mut<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_TP53Mut)


TCGA_Patient_Aneu.Split.TP53Mut$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.TP53Mut$Chrm16)){
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-Mut Chrm 16 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_TP53Mut.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.TP53Mut)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.TP53Mut)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 APC MUT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_APCMut<- subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.APCMut<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_APCMut)


TCGA_Patient_Aneu.Split.APCMut$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.APCMut$Chrm16)){
  if(TCGA_Patient_Aneu.Split.APCMut$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.APCMut$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.APCMut$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.APCMut$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.APCMut$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.APCMut$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.APCMut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "APC-Mut Chrm 16 split (No Glioma Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_APCMut.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.APCMut)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.APCMut)
x$pvalue
# p-value = 0.005751362
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 APC WT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_APCMut<- subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_APCWT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_APCMut])

TCGA_Patient_Aneu.Split.APCWT<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_APCWT)


TCGA_Patient_Aneu.Split.APCWT$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.APCWT$Chrm16)){
  if(TCGA_Patient_Aneu.Split.APCWT$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.APCWT$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.APCWT$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.APCWT$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.APCWT$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.APCWT$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.APCWT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "APC-WT Chrm 16 split (no Glioblastoma or Glioma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_APCWT.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.APCWT)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.APCWT)
x$pvalue
# p-value = 0.001228013
splitvWhole<- subset(TCGA_Patient_Aneu.Split.APCWT, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.APCWT, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)$pvalue
# p = 0.048 *(ehhhh...)

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.APCWT, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = 4e-04



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 APC WT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_APCMut<- subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_APCWT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_APCMut])

TCGA_Patient_Aneu.Split.APCMut<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_APCMut)


TCGA_Patient_Aneu.Split.APCMut$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.APCMut$Chrm16)){
  if(TCGA_Patient_Aneu.Split.APCMut$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.APCMut$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.APCMut$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.APCMut$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.APCMut$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.APCMut$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.APCMut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "APC-Mut Chrm 16 split (no Glioblastoma or Glioma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_APCMut.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.APCMut)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.APCMut)
x$pvalue
# p-value = 0.005751362
splitvWhole<- subset(TCGA_Patient_Aneu.Split.APCMut, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.APCMut, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)$pvalue
# p = 0.001503105

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.APCMut, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS





# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 & tissue type : 

TCGA_Patient_Aneu.Split.APCWT.Hepa<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Hepatobiliary Cancer")
# Thymic Epithelial Tumor
# Hepatobiliary Cancer
# Ocular Melanoma (ish)
# Renal Clear Cell Carcinoma (not common but lower survival)
# Renal Non-Clear Cell Carcinoma (not common but lower survival)
# Pancreatic Cancer (ish)

TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16)){
  if(TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.APCWT.Hepa$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.APCWT.Hepa) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split (Hepatobiliary Cancer)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Hepa.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.APCWT.Hepa)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.APCWT.Hepa)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.APCWT.Hepa, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.APCWT.Hepa, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.APCWT.Hepa, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS






# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 APC MUT & Thymic Epithelial Tumor: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_Patient_Aneu.Split.ThyE<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Thymic Epithelial Tumor")
# Thymic Epithelial Tumor
# Hepatobiliary Cancer
# Ocular Melanoma (ish)
# Renal Clear Cell Carcinoma (not common but lower survival)
# Renal Non-Clear Cell Carcinoma (not common but lower survival)
# Pancreatic Cancer (ish)

TCGA_Patient_Aneu.Split.ThyE$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.ThyE$Chrm16)){
  if(TCGA_Patient_Aneu.Split.ThyE$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.ThyE$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.ThyE$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.ThyE$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.ThyE$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.ThyE$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.ThyE) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  ylim(0,1)+
  labs(
    title = "Chrm 16 split (Thymic Epithelial Cancer)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_ThyE.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.ThyE)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.ThyE)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.ThyE, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.ThyE, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = 0.03

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.ThyE, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 APC MUT & Thymic Epithelial Tumor: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_APCMut<- subset(TCGA_Mutation, Hugo_Symbol == "APC" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_APCWT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_APCMut])

TCGA_BRAFMut<- subset(TCGA_Mutation, Hugo_Symbol == "BRAF" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_BRAFWT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_BRCA2Mut])

TCGA_Patient_Aneu.Split.APCMut<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_APCMut)
TCGA_Patient_Aneu.Split.APCWT<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_APCWT)
TCGA_BRAFWT.APCWT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% c(TCGA_BRCA2Mut, TCGA_APCMut)])

TCGA_Patient_Aneu.Split.APCWT.ThyE<- subset(TCGA_Patient_Aneu.Split, 
                                            CANCER_TYPE == "Breast Cancer")
                                         
# Thymic Epithelial Tumor
# Hepatobiliary Cancer
# Ocular Melanoma (ish)
# Renal Clear Cell Carcinoma (not common but lower survival)
# Renal Non-Clear Cell Carcinoma (not common but lower survival)
# Pancreatic Cancer (ish)

TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16)){
  if(TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.APCWT.ThyE$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.APCWT.ThyE) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split (Breast Cancer)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_Breast.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.APCWT.ThyE)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.APCWT.ThyE)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.APCWT.ThyE, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.APCWT.ThyE, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = 0.03

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.APCWT.ThyE, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 & Renal cancers RNCC: 

TCGA_Patient_Aneu.Split.RNCC<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Renal Non-Clear Cell Carcinoma")
# Thymic Epithelial Tumor
# Hepatobiliary Cancer
# Ocular Melanoma (ish)
# Renal Clear Cell Carcinoma (not common but lower survival)
# Renal Non-Clear Cell Carcinoma (not common but lower survival)
# Pancreatic Cancer (ish)

TCGA_Patient_Aneu.Split.RNCC$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.RNCC$Chrm16)){
  if(TCGA_Patient_Aneu.Split.RNCC$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.RNCC$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.RNCC$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.RNCC$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.RNCC$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.RNCC$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.RNCC) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split (RNCC)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_RNCC.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.RNCC)
#                                   n events median 0.95LCL 0.95UCL
#Chrm16Split=Neutral              180     24     NA      NA      NA
#Chrm16Split=p-q split             10      6   22.5      13      NA
#Chrm16Split=Whole Chrm Aneuploid 148     16     NA      NA      NA


x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.RNCC)
x$pvalue
# p-value = 5.061417e-07
splitvWhole<- subset(TCGA_Patient_Aneu.Split.RNCC, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = 2e-07 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.RNCC, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = 1e-06 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.RNCC, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 & RCCC: 

TCGA_Patient_Aneu.Split.RCC<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Renal Clear Cell Carcinoma")
# Thymic Epithelial Tumor
# Hepatobiliary Cancer
# Ocular Melanoma (ish)
# Renal Clear Cell Carcinoma (not common but lower survival)
# Renal Non-Clear Cell Carcinoma (not common but lower survival)
# Pancreatic Cancer (ish)

TCGA_Patient_Aneu.Split.RCC$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.RCC$Chrm16)){
  if(TCGA_Patient_Aneu.Split.RCC$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.RCC$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.RCC$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.RCC$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.RCC$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.RCC$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.RCC) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split (RCCC)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_RCCC.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.RCC)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.RCC)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.RCC, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.RCC, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.RCC, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 16 & AdrenoCortical: 

TCGA_Patient_Aneu.Split.AdrC<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Adrenocortical Carcinoma")


TCGA_Patient_Aneu.Split.AdrC$Chrm16Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.AdrC$Chrm16)){
  if(TCGA_Patient_Aneu.Split.AdrC$Chrm16[i]== "00") {
    TCGA_Patient_Aneu.Split.AdrC$Chrm16Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.AdrC$Chrm16[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.AdrC$Chrm16Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.AdrC$Chrm16[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.AdrC$Chrm16Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
         data = TCGA_Patient_Aneu.Split.AdrC) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 16 split (Adrenocortical Carcinoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm16_AdrCar.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
        data = TCGA_Patient_Aneu.Split.AdrC)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, 
             data = TCGA_Patient_Aneu.Split.AdrC)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.AdrC, Chrm16Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.AdrC, Chrm16Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.AdrC, Chrm16Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm16Split, data = WholevNeutral)
# p = NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 1 TP53WT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.TP53WT<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT)


TCGA_Patient_Aneu.Split.TP53WT$Chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.TP53WT$Chrm1)){
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
         data = TCGA_Patient_Aneu.Split.TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-WT Chrm 1 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_TP53WT.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
        data = TCGA_Patient_Aneu.Split.TP53WT)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
             data = TCGA_Patient_Aneu.Split.TP53WT)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 1 TP53Mut: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.TP53Mut<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53Mut)

TCGA_Patient_Aneu.Split.TP53Mut$Chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.TP53Mut$Chrm1)){
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
         data = TCGA_Patient_Aneu.Split.TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-Mut Chrm 1 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_TP53Mut.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
        data = TCGA_Patient_Aneu.Split.TP53Mut)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
             data = TCGA_Patient_Aneu.Split.TP53Mut)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = WholevNeutral)
# p = NS





# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 1 NO BRAIN: 
TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))
TCGA_Patient_Aneu.Split.NoBrain$Chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain$Chrm1)){
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = TCGA_Patient_Aneu.Split.NoBrain)
#                                    n events median 0.95LCL 0.95UCL
#Chrm1Split=Neutral              4119   1024  113.8   103.3   127.3
#Chrm1Split=p-q split            2249    701   86.1    77.2    97.9
#Chrm1Split=Whole Chrm Aneuploid  504    145  129.0    90.9      NA

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = TCGA_Patient_Aneu.Split.NoBrain)
x$pvalue #all
# p-value = 0.0001597972

splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvWhole)
# p = 0.06 NS

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvNeutral)
# p = 4e-05 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = WholevNeutral)
# p = NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 1 NO BRAIN & TP53-WT: 
TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))

ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.NoBrain.TP53WT<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_TP53WT)


TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1)){
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain.TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split: TP53-WT (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_NoBrain_TP53WT.pdf


survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = TCGA_Patient_Aneu.Split.NoBrain.TP53WT)
#                                   n events median 0.95LCL 0.95UCL
#Chrm1Split=Neutral              2820    543    156     126      NA
#Chrm1Split=p-q split            1317    335    117     102     172
#Chrm1Split=Whole Chrm Aneuploid  234     50     NA     104      NA

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = TCGA_Patient_Aneu.Split.NoBrain.TP53WT)
x$pvalue
# p-value = 0.002283089
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53WT, Chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvWhole)
# p = 0.04 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53WT, Chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvNeutral)
# p = 0.001 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53WT, Chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 1 NO BRAIN & TP53-WT: 
TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))

ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.NoBrain.TP53Mut<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_TP53Mut)


TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1)){
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53Mut$Chrm1Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain.TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 1 split: TP53-Mut (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_NoBrain_TP53Mut.pdf


survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = TCGA_Patient_Aneu.Split.NoBrain.TP53Mut)
#                                   n events median 0.95LCL 0.95UCL
#Chrm1Split=Neutral              2820    543    156     126      NA
#Chrm1Split=p-q split            1317    335    117     102     172
#Chrm1Split=Whole Chrm Aneuploid  234     50     NA     104      NA

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = TCGA_Patient_Aneu.Split.NoBrain.TP53Mut)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut, Chrm1Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvWhole)
# p = 0.07 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut, Chrm1Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = splitvNeutral)
# p = NS 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53Mut, Chrm1Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm1Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 17 TP53Mut: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])


TCGA_Patient_Aneu.Split.TP53Mut<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53Mut)

TCGA_Patient_Aneu.Split.TP53Mut$Chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.TP53Mut$Chrm17)){
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.TP53Mut$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.TP53Mut$Chrm17Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
         data = TCGA_Patient_Aneu.Split.TP53Mut) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-Mut Chrm 17 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1_TP53Mut.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
        data = TCGA_Patient_Aneu.Split.TP53Mut)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
             data = TCGA_Patient_Aneu.Split.TP53Mut)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvNeutral)
# p = NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53Mut, Chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = WholevNeutral)
# p = NS




# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 17 TP53WT: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])

TCGA_Patient_Aneu.Split.TP53WT<- subset(TCGA_Patient_Aneu.Split, Sample %in% TCGA_TP53WT)

TCGA_Patient_Aneu.Split.TP53WT$Chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.TP53WT$Chrm17)){
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.TP53WT$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.TP53WT$Chrm17Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
         data = TCGA_Patient_Aneu.Split.TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-WT Chrm 17 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_TP53WT.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
        data = TCGA_Patient_Aneu.Split.TP53WT)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
             data = TCGA_Patient_Aneu.Split.TP53WT)
x$pvalue
# p-value = 0.03
splitvWhole<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvWhole)
# p = 0.007 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvNeutral)
# p = 0.1 NS

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.TP53WT, Chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = WholevNeutral)
# p = 0.09NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 17 TP53WT AND NO BRAIN: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])

TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))

TCGA_Patient_Aneu.Split.NoBrain.TP53WT<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_TP53WT)

TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17)){
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53WT$Chrm17Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain.TP53WT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-WT Chrm 17 split (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_TP53WT_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
        data = TCGA_Patient_Aneu.Split.NoBrain.TP53WT)
#                                   n events median 0.95LCL 0.95UCL
# Chrm17Split=Neutral              3327    700    160   129.1     217
# Chrm17Split=p-q split             699    195    107    83.2      NA
# Chrm17Split=Whole Chrm Aneuploid  538    117    217   112.4      NA

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
             data = TCGA_Patient_Aneu.Split.NoBrain.TP53WT)
x$pvalue
# p-value = 0.000160503
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53WT, Chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvWhole)
# p = 0.001 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53WT, Chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvNeutral)
# p = 7e-05 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53WT, Chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = WholevNeutral)
# p = 0.6 NS



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 17 NO BRAIN: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))

TCGA_Patient_Aneu.Split.NoBrain$Chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain$Chrm17)){
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain$Chrm17Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 17 split (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_TP53WT_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
        data = TCGA_Patient_Aneu.Split.NoBrain)
#                                   n events median 0.95LCL 0.95UCL
#Chrm17Split=Neutral              4206   1015  117.2   112.1   156.5
#Chrm17Split=p-q split            1722    578   72.1    62.9    86.1
#Chrm17Split=Whole Chrm Aneuploid 1152    379   81.9    60.7    92.4

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
             data = TCGA_Patient_Aneu.Split.NoBrain)
x$pvalue
# p-value = 5.814286e-17
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvWhole)
# p = 0.03  

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvNeutral)
# p =  <2e-16 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain, Chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = WholevNeutral)
# p = 1e-06 



# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 17 TP53MUT AND NO BRAIN: 
ignoreMutations <- c("Silent", "Intron", "5'UTR", "3'Flank", "5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])

TCGA_Patient_Aneu.Split.NoBrain<- subset(TCGA_Patient_Aneu.Split, !CANCER_TYPE %in%  c("Glioma", "Glioblastoma"))

TCGA_Patient_Aneu.Split.NoBrain.TP53MUT<- subset(TCGA_Patient_Aneu.Split.NoBrain, Sample %in% TCGA_TP53Mut)

TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17Split<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17)){
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17[i]== "00") {
    TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.NoBrain.TP53MUT$Chrm17Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
         data = TCGA_Patient_Aneu.Split.NoBrain.TP53MUT) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "TP53-Mut Chrm 17 split (No Glioma or Glioblastoma)",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm17_TP53Mut_NoBrain.pdf

survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
        data = TCGA_Patient_Aneu.Split.NoBrain.TP53MUT)
#                                   n events median 0.95LCL 0.95UCL

x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, 
             data = TCGA_Patient_Aneu.Split.NoBrain.TP53MUT)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT, Chrm17Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvWhole)
# p = NS 

splitvNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT, Chrm17Split %in% c("p-q split", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = splitvNeutral)
# p = NS 

WholevNeutral<- subset(TCGA_Patient_Aneu.Split.NoBrain.TP53MUT, Chrm17Split %in% c("Whole Chrm Aneuploid", "Neutral")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ Chrm17Split, data = WholevNeutral)
# p = NS





# Plot whole chrm vs p-q split chrm survival curve for tissue types
# Chrm 5 in Renal Clear cell
TCGA_Patient_Aneu.Split.RCCC<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Renal Clear Cell Carcinoma")

for (i in 1:length(TCGA_Patient_Aneu.Split.RCCC$Chrm5)){
  if(TCGA_Patient_Aneu.Split.RCCC$Chrm5[i]== "00") {
    TCGA_Patient_Aneu.Split.RCCC$chrm5Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.RCCC$Chrm5[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.RCCC$chrm5Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.RCCC$Chrm5[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.RCCC$chrm5Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split.RCCC) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split.RCCC)
# Median survival: Neutral: 75.6 months. 
# Median survival: p-q split: 53.5 months. 
# Median survival: Whole chrm: 116.8  months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split.RCCC)
x$pvalue
# p-value = NS
splitvWhole<- subset(TCGA_Patient_Aneu.Split.RCCC, chrm5Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole)
# p = NS 


# Chrm 5 in Germ cell cancer
TCGA_Patient_Aneu.Split.Germ<- subset(TCGA_Patient_Aneu.Split, CANCER_TYPE == "Non-Seminomatous Germ Cell Tumor")

for (i in 1:length(TCGA_Patient_Aneu.Split.Germ$Chrm5)){
  if(TCGA_Patient_Aneu.Split.Germ$Chrm5[i]== "00") {
    TCGA_Patient_Aneu.Split.Germ$chrm5Split[i]<- "Neutral"
  }
  if(TCGA_Patient_Aneu.Split.Germ$Chrm5[i] %in% c("11", "-1-1")) {
    TCGA_Patient_Aneu.Split.Germ$chrm5Split[i]<- "Whole Chrm Aneuploid"
  }
  if(TCGA_Patient_Aneu.Split.Germ$Chrm5[i] %in% c("10", "-10", "01", "0-1", "1-1", "-11")) {
    TCGA_Patient_Aneu.Split.Germ$chrm5Split[i]<- "p-q split"
  }
}

# TCGA  Survival High vs low p-q splitting: 
survfit2(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, 
         data = TCGA_Patient_Aneu.Split.Germ) %>% 
  ggsurvfit() +
  add_confidence_interval() +
  labs(
    title = "Chrm 5 split",
    x = "Months",
    y = "Survival probability"
  ) 
# Plot.TCGA.Survival.SplitChrm1.pdf
survfit(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split.Germ)
# Median survival: Neutral: 75.6 months. 
# Median survival: p-q split: 53.5 months. 
# Median survival: Whole chrm: 116.8  months. 
x<- survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = TCGA_Patient_Aneu.Split.Germ)
x$pvalue
splitvWhole<- subset(TCGA_Patient_Aneu.Split.Germ, chrm5Split %in% c("p-q split", "Whole Chrm Aneuploid")) 
survdiff(Surv(OS_MONTHS, OS_STATUS== "1:DECEASED") ~ chrm5Split, data = splitvWhole)
# p = 0.008




        ##### Plot survival per chrm: split - whole versus frequency of splitting (ehhh...) #####

Survival.WholeSplit.Chrm_NoBrain<- read.csv("TCGA.Survival.WholeSplit.SplitNeutral.PerChrm_NoBrain.csv")
Arm.split.TCGA
# first remember the names
t_Arm.split.TCGA <- t(Arm.split.TCGA)
t_Arm.split.TCGA<- as.data.frame(t_Arm.split.TCGA)
# get row and colnames in order
colnames(t_Arm.split.TCGA) <- Arm.split.TCGA$Type
t_Arm.split.TCGA$Chrm <- c(0,1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
t_Arm.split.TCGA <-  t_Arm.split.TCGA[2:length(t_Arm.split.TCGA$Split.TCGA),]


Survival.WholeSplit.Chrm2<- merge(x=Survival.WholeSplit.Chrm_NoBrain, by.x = "Chromosome", y=t_Arm.split.TCGA, by.y= "Chrm")
Survival.WholeSplit.Chrm2$PercentSplit<- 100*(as.numeric(Survival.WholeSplit.Chrm2$Split.TCGA)/(as.numeric(Survival.WholeSplit.Chrm2$Split.TCGA)+as.numeric(Survival.WholeSplit.Chrm2$CoAneuploid.TCGA)))
Survival.WholeSplit.Chrm2$TotalAneu<- as.numeric(Survival.WholeSplit.Chrm2$Split.TCGA)+as.numeric(Survival.WholeSplit.Chrm2$CoAneuploid.TCGA)

ggplot(Survival.WholeSplit.Chrm2, aes(x=Difference.pqSplit.Whole, 
                                      y= PercentSplit))+
  geom_point()+
  geom_text(aes(label=Chromosome), hjust=0,vjust=0)+
  labs(x= "Survival difference pqSplit - Whole chrm", 
       y= "Percent of aneuploid chrm split")+
  theme_classic()
# Eh, not super clear. NS
cor.test(Survival.WholeSplit.Chrm2$Difference.pqSplit.Whole, Survival.WholeSplit.Chrm2$PercentSplit)

ggplot(Survival.WholeSplit.Chrm2, aes(x=Difference.pqSplit.Whole, 
                                      y= Split.TCGA))+
  geom_point()+
  geom_text(aes(label=Chromosome), hjust=0,vjust=0)+
  labs(x= "Survival difference pqSplit - Whole chrm", 
       y= "Count of split aneuploid chrm")+
  theme_classic()
# Eh, not super clear. NS
cor.test(Survival.WholeSplit.Chrm2$Difference.pqSplit.Whole, as.numeric(Survival.WholeSplit.Chrm2$Split.TCGA))




    #### Plot p gain vs whole chrm vs q gain: Kidney clear cell ONLY (chrm 5?) #####


# MergeChrmDepMap_Kidney
# Renal Clear Cell kidney specifically. 
KidneyCells<- subset(Cell_Info, OncotreeLineage== "Kidney")$ModelID
# Renal Cell Carcinoma -  5p 50/50, 5q gain. 
# Renal Clear Cell Carcinoma - 5p gain, 5q 50/50
# Kidney - 5p gain, 5q gain

Arm_Call_Scores_Kidney<- subset(Arm_Call_Scores, X %in% KidneyCells)


# DepMap chromosome arm data (kidney Only)
MergeChrmDepMap_Kidney<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_Kidney$X1p, Arm_Call_Scores_Kidney$X1q),
  Chrm2 = paste0(Arm_Call_Scores_Kidney$X2p, Arm_Call_Scores_Kidney$X2q),
  Chrm3 = paste0(Arm_Call_Scores_Kidney$X3p, Arm_Call_Scores_Kidney$X3q),
  Chrm4 = paste0(Arm_Call_Scores_Kidney$X4p, Arm_Call_Scores_Kidney$X4q),
  Chrm5 = paste0(Arm_Call_Scores_Kidney$X5p, Arm_Call_Scores_Kidney$X5q),
  Chrm6 = paste0(Arm_Call_Scores_Kidney$X6p, Arm_Call_Scores_Kidney$X6q),
  Chrm7 = paste0(Arm_Call_Scores_Kidney$X7p, Arm_Call_Scores_Kidney$X7q),
  Chrm8 = paste0(Arm_Call_Scores_Kidney$X8p, Arm_Call_Scores_Kidney$X8q),
  Chrm9 = paste0(Arm_Call_Scores_Kidney$X9p, Arm_Call_Scores_Kidney$X9q),
  Chrm10 = paste0(Arm_Call_Scores_Kidney$X10p, Arm_Call_Scores_Kidney$X10q),
  Chrm11 = paste0(Arm_Call_Scores_Kidney$X11p, Arm_Call_Scores_Kidney$X11q),
  Chrm12 = paste0(Arm_Call_Scores_Kidney$X12p, Arm_Call_Scores_Kidney$X12q),
  Chrm16 = paste0(Arm_Call_Scores_Kidney$X16p, Arm_Call_Scores_Kidney$X16q),
  Chrm17 = paste0(Arm_Call_Scores_Kidney$X17p, Arm_Call_Scores_Kidney$X17q),
  Chrm18 = paste0(Arm_Call_Scores_Kidney$X18p, Arm_Call_Scores_Kidney$X18q),
  Chrm19 = paste0(Arm_Call_Scores_Kidney$X19p, Arm_Call_Scores_Kidney$X19q),
  Chrm20 = paste0(Arm_Call_Scores_Kidney$X20p, Arm_Call_Scores_Kidney$X20q)
)


GainLoss.p.q.DepMap_Kidney<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmDepMap_Kidney[,i] %in% c("10","1-1"))), 
        length(which(MergeChrmDepMap_Kidney[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmDepMap_Kidney[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmDepMap_Kidney[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmDepMap_Kidney[,i] %in% c( "11"))), 
        length(which(MergeChrmDepMap_Kidney[,i] %in% c("-1-1"))), 
        length(which(MergeChrmDepMap_Kidney[,i] %in% c("00"))), 
        
        length(which(MergeChrmDepMap_Kidney[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.DepMap_Kidney<- rbind(GainLoss.p.q.DepMap_Kidney, x)
}
rownames(GainLoss.p.q.DepMap_Kidney)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.DepMap_Kidney)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.DepMap_Kidney$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))

# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.DepMap_Kidney$Split.MeanP<-(GainLoss.p.q.DepMap_Kidney$Gain.p - GainLoss.p.q.DepMap_Kidney$Loss.p)/(GainLoss.p.q.DepMap_Kidney$Gain.p + GainLoss.p.q.DepMap_Kidney$Loss.p)
GainLoss.p.q.DepMap_Kidney$Split.MeanQ<-(GainLoss.p.q.DepMap_Kidney$Gain.q - GainLoss.p.q.DepMap_Kidney$Loss.q)/(GainLoss.p.q.DepMap_Kidney$Gain.q + GainLoss.p.q.DepMap_Kidney$Loss.q)
GainLoss.p.q.DepMap_Kidney$Whole.Mean<-(GainLoss.p.q.DepMap_Kidney$Gain - GainLoss.p.q.DepMap_Kidney$Loss)/(GainLoss.p.q.DepMap_Kidney$Gain + GainLoss.p.q.DepMap_Kidney$Loss)

intermediatek<- GainLoss.p.q.DepMap_Kidney[c(9,10,12,11)]
intermediatek$Chrm<- factor(intermediatek$Chrm, levels= intermediatek$Chrm)

intermediate_meltk<- melt(intermediatek)
intermediate_meltk$Chrm<- factor(intermediate_meltk$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


# gain p or q: ##***
ggplot(intermediate_meltk, aes(y=Chrm, x=variable, 
                              fill= value))+
  geom_tile()+
  ggtitle("DepMap (Kidney) Split arm change")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#4x4 plot.DepMap.Kidney.Splitp.Whole.Splitq.pdf


intermediatek_meltp<- subset(intermediate_meltk, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediatek_meltp$Chrm<- paste0(intermediatek_meltp$Chrm, "p")
intermediatek_meltp$variable<- str_replace(intermediatek_meltp$variable, "Split.MeanP", "Split.Mean")
intermediatek_meltq<-subset(intermediate_meltk, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediatek_meltq$Chrm<- paste0(intermediatek_meltq$Chrm, "q")
intermediatek_meltq$variable<- str_replace(intermediatek_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediatek_melt2<-rbind(intermediatek_meltp, intermediatek_meltq)
intermediatek_melt2$Chrm<- factor(intermediatek_melt2$Chrm, 
                                   levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                             "16q","16p","12q","12p","11q","11p","10q","10p",
                                             "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                             "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediatek_melt2, aes(y=Chrm, x=variable, 
                                 fill= value))+
  geom_tile()+
  ggtitle("DepMap Kidney Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="MSK\nChrm. Change") +
  theme_classic()
#5x5 plot.DepMap.Split.Whole_Kidney.pdf




# now for TCGA KIDNEY CLEAR CELL CARCINOMA
KidneyCells.TCGA<- subset(TCGA_Sample, CANCER_TYPE== "Renal Clear Cell Carcinoma")$SAMPLE_ID

Arm_Call_Scores_Kidney<- subset(TCGA_Aneuploidy, Sample %in% KidneyCells.TCGA)


# TCGA chromosome arm data (kidney Only)
MergeChrmTCGA_Kidney<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_Kidney$X1p, Arm_Call_Scores_Kidney$X1q),
  Chrm2 = paste0(Arm_Call_Scores_Kidney$X2p, Arm_Call_Scores_Kidney$X2q),
  Chrm3 = paste0(Arm_Call_Scores_Kidney$X3p, Arm_Call_Scores_Kidney$X3q),
  Chrm4 = paste0(Arm_Call_Scores_Kidney$X4p, Arm_Call_Scores_Kidney$X4q),
  Chrm5 = paste0(Arm_Call_Scores_Kidney$X5p, Arm_Call_Scores_Kidney$X5q),
  Chrm6 = paste0(Arm_Call_Scores_Kidney$X6p, Arm_Call_Scores_Kidney$X6q),
  Chrm7 = paste0(Arm_Call_Scores_Kidney$X7p, Arm_Call_Scores_Kidney$X7q),
  Chrm8 = paste0(Arm_Call_Scores_Kidney$X8p, Arm_Call_Scores_Kidney$X8q),
  Chrm9 = paste0(Arm_Call_Scores_Kidney$X9p, Arm_Call_Scores_Kidney$X9q),
  Chrm10 = paste0(Arm_Call_Scores_Kidney$X10p, Arm_Call_Scores_Kidney$X10q),
  Chrm11 = paste0(Arm_Call_Scores_Kidney$X11p, Arm_Call_Scores_Kidney$X11q),
  Chrm12 = paste0(Arm_Call_Scores_Kidney$X12p, Arm_Call_Scores_Kidney$X12q),
  Chrm16 = paste0(Arm_Call_Scores_Kidney$X16p, Arm_Call_Scores_Kidney$X16q),
  Chrm17 = paste0(Arm_Call_Scores_Kidney$X17p, Arm_Call_Scores_Kidney$X17q),
  Chrm18 = paste0(Arm_Call_Scores_Kidney$X18p, Arm_Call_Scores_Kidney$X18q),
  Chrm19 = paste0(Arm_Call_Scores_Kidney$X19p, Arm_Call_Scores_Kidney$X19q),
  Chrm20 = paste0(Arm_Call_Scores_Kidney$X20p, Arm_Call_Scores_Kidney$X20q)
)


#MergeChrmTCGA_Kidney
#MergeChrmMSK_Kidney
GainLoss.p.q.TGCA_Kidney<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA_Kidney[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA_Kidney[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA_Kidney[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA_Kidney[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA_Kidney[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA_Kidney[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA_Kidney[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA_Kidney[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA_Kidney<- rbind(GainLoss.p.q.TGCA_Kidney, x)
}
rownames(GainLoss.p.q.TGCA_Kidney)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA_Kidney)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA_Kidney$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA_Kidney$Split.MeanP<-(GainLoss.p.q.TGCA_Kidney$Gain.p - GainLoss.p.q.TGCA_Kidney$Loss.p)/(GainLoss.p.q.TGCA_Kidney$Gain.p + GainLoss.p.q.TGCA_Kidney$Loss.p)
GainLoss.p.q.TGCA_Kidney$Split.MeanQ<-(GainLoss.p.q.TGCA_Kidney$Gain.q - GainLoss.p.q.TGCA_Kidney$Loss.q)/(GainLoss.p.q.TGCA_Kidney$Gain.q + GainLoss.p.q.TGCA_Kidney$Loss.q)
GainLoss.p.q.TGCA_Kidney$Whole.Mean<-(GainLoss.p.q.TGCA_Kidney$Gain - GainLoss.p.q.TGCA_Kidney$Loss)/(GainLoss.p.q.TGCA_Kidney$Gain + GainLoss.p.q.TGCA_Kidney$Loss)

intermediate2k<- GainLoss.p.q.TGCA_Kidney[c(9,10,12,11)]
intermediate2k$Chrm<- factor(intermediate2k$Chrm, levels= intermediate2k$Chrm)

intermediate2k_melt<- melt(intermediate2k)
intermediate2k_melt$Chrm<- factor(intermediate2k_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


ggplot(intermediate2k_melt, aes(y=Chrm, x=variable, 
                               fill= value))+
  geom_tile()+
  ggtitle("TCGA CCR Kidney Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#4x4 plot.TCGA.Kidney.Splitp.Whole.Splitq.pdf


intermediate2k_meltp<- subset(intermediate2k_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2k_meltp$Chrm<- paste0(intermediate2k_meltp$Chrm, "p")
intermediate2k_meltp$variable<- str_replace(intermediate2k_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2k_meltq<-subset(intermediate2k_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2k_meltq$Chrm<- paste0(intermediate2k_meltq$Chrm, "q")
intermediate2k_meltq$variable<- str_replace(intermediate2k_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate2k_melt2<-rbind(intermediate2k_meltp, intermediate2k_meltq)
intermediate2k_melt2$Chrm<- factor(intermediate2k_melt2$Chrm, 
                                   levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                             "16q","16p","12q","12p","11q","11p","10q","10p",
                                             "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                             "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediate2k_melt2, aes(y=Chrm, x=variable, 
                                 fill= value))+
  geom_tile()+
  ggtitle("TCGA Kidney Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="MSK\nChrm. Change") +
  theme_classic()
#4x4 plot.TCGA.Split.Whole_Kidney.pdf



# now for MSK CLEAR CELL KIDNEY ***!
KidneyCells.MSK<- subset(MSK_Info, `Cancer Type Detailed`== "Renal Clear Cell Carcinoma")$`Sample ID`

MSK_Aneuploidy_Kidney<- subset(MSK_Aneuploidy, SAMPLE_ID %in% KidneyCells.MSK)


# TCGA chromosome arm data (kidney Only)
MergeChrmMSK_Kidney<- data.frame(
  Chrm1 = paste0(MSK_Aneuploidy_Kidney$X1p, MSK_Aneuploidy_Kidney$X1q),
  Chrm2 = paste0(MSK_Aneuploidy_Kidney$X2p, MSK_Aneuploidy_Kidney$X2q),
  Chrm3 = paste0(MSK_Aneuploidy_Kidney$X3p, MSK_Aneuploidy_Kidney$X3q),
  Chrm4 = paste0(MSK_Aneuploidy_Kidney$X4p, MSK_Aneuploidy_Kidney$X4q),
  Chrm5 = paste0(MSK_Aneuploidy_Kidney$X5p, MSK_Aneuploidy_Kidney$X5q),
  Chrm6 = paste0(MSK_Aneuploidy_Kidney$X6p, MSK_Aneuploidy_Kidney$X6q),
  Chrm7 = paste0(MSK_Aneuploidy_Kidney$X7p, MSK_Aneuploidy_Kidney$X7q),
  Chrm8 = paste0(MSK_Aneuploidy_Kidney$X8p, MSK_Aneuploidy_Kidney$X8q),
  Chrm9 = paste0(MSK_Aneuploidy_Kidney$X9p, MSK_Aneuploidy_Kidney$X9q),
  Chrm10 = paste0(MSK_Aneuploidy_Kidney$X10p, MSK_Aneuploidy_Kidney$X10q),
  Chrm11 = paste0(MSK_Aneuploidy_Kidney$X11p, MSK_Aneuploidy_Kidney$X11q),
  Chrm12 = paste0(MSK_Aneuploidy_Kidney$X12p, MSK_Aneuploidy_Kidney$X12q),
  Chrm16 = paste0(MSK_Aneuploidy_Kidney$X16p, MSK_Aneuploidy_Kidney$X16q),
  Chrm17 = paste0(MSK_Aneuploidy_Kidney$X17p, MSK_Aneuploidy_Kidney$X17q),
  Chrm18 = paste0(MSK_Aneuploidy_Kidney$X18p, MSK_Aneuploidy_Kidney$X18q),
  Chrm19 = paste0(MSK_Aneuploidy_Kidney$X19p, MSK_Aneuploidy_Kidney$X19q),
  Chrm20 = paste0(MSK_Aneuploidy_Kidney$X20p, MSK_Aneuploidy_Kidney$X20q)
)


GainLoss.p.q.MSK.Kidney<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmMSK_Kidney[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmMSK_Kidney[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmMSK_Kidney[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmMSK_Kidney[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmMSK_Kidney[,i] %in% c("11"))), 
        length(which(MergeChrmMSK_Kidney[,i] %in% c("-1-1"))), 
        length(which(MergeChrmMSK_Kidney[,i] %in% c("00"))), 
        
        length(which(MergeChrmMSK_Kidney[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.MSK.Kidney<- rbind(GainLoss.p.q.MSK.Kidney, x)
}
rownames(GainLoss.p.q.MSK.Kidney)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.MSK.Kidney)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.MSK.Kidney$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.MSK.Kidney$Split.MeanP<-(GainLoss.p.q.MSK.Kidney$Gain.p - GainLoss.p.q.MSK.Kidney$Loss.p)/(GainLoss.p.q.MSK.Kidney$Gain.p + GainLoss.p.q.MSK.Kidney$Loss.p)
GainLoss.p.q.MSK.Kidney$Split.MeanQ<-(GainLoss.p.q.MSK.Kidney$Gain.q - GainLoss.p.q.MSK.Kidney$Loss.q)/(GainLoss.p.q.MSK.Kidney$Gain.q + GainLoss.p.q.MSK.Kidney$Loss.q)
GainLoss.p.q.MSK.Kidney$Whole.Mean<-(GainLoss.p.q.MSK.Kidney$Gain - GainLoss.p.q.MSK.Kidney$Loss)/(GainLoss.p.q.MSK.Kidney$Gain + GainLoss.p.q.MSK.Kidney$Loss)

intermediate3k<- GainLoss.p.q.MSK.Kidney[c(9,10,12,11)]
intermediate3k$Chrm<- factor(intermediate3k$Chrm, levels= intermediate3k$Chrm)

intermediate3k_melt<- melt(intermediate3k)
intermediate3k_melt$Chrm<- factor(intermediate3k_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


ggplot(intermediate3k_melt, aes(y=Chrm, x=variable, 
                               fill= value))+
  geom_tile()+
  ggtitle("MSK Kidney Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="MSK\nChrm. Change") +
  theme_classic()
#4x4 plot.MSK.Kidney.Splitp.Whole.Splitq.pdf


intermediate3k_meltp<- subset(intermediate3k_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate3k_meltp$Chrm<- paste0(intermediate3k_meltp$Chrm, "p")
intermediate3k_meltp$variable<- str_replace(intermediate3k_meltp$variable, "Split.MeanP", "Split.Mean")

intermediate3k_meltq<-subset(intermediate3k_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate3k_meltq$Chrm<- paste0(intermediate3k_meltq$Chrm, "q")
intermediate3k_meltq$variable<- str_replace(intermediate3k_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate3k_melt2<-rbind(intermediate3k_meltp, intermediate3k_meltq)
intermediate3k_melt2$Chrm<- factor(intermediate3k_melt2$Chrm, 
                                   levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                             "16q","16p","12q","12p","11q","11p","10q","10p",
                                             "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                             "4q","4p","3q","3p","2q","2p","1q","1p") )


ggplot(intermediate3k_melt2, aes(y=Chrm, x=variable, 
                                fill= value))+
  geom_tile()+
  ggtitle("MSK Kidney Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="MSK\nChrm. Change") +
  theme_classic()
#4x4 plot.MSK.Split.Whole_KidneyRCCC.pdf





write.csv(GainLoss.p.q.MSK.Kidney, "SplitChrm_Frequency_MSK_Kidney.csv")
write.csv(GainLoss.p.q.TGCA_Kidney, "SplitChrm_Frequency_TCGA_Kidney.csv")
write.csv(GainLoss.p.q.DepMap_Kidney, "SplitChrm_Frequency_DepMap_Kidney.csv")


    #### Plot p gain vs whole chrm vs q gain: TP53 WT vs MUT (chrm 17q?) #####


ignoreMutations <- c(
  "Silent",
  "Intron",
  "5'UTR",
  "3'Flank",
  "5'Flank",
  "3'UTR",
  "IGR",
  "RNA"
)

TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% TCGA_TP53Mut])

Arm_Call_Scores_TP53WT<- subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53WT)


# TCGA chromosome arm data TP53WT
MergeChrmTCGA_TP53WT<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_TP53WT$X1p, Arm_Call_Scores_TP53WT$X1q),
  Chrm2 = paste0(Arm_Call_Scores_TP53WT$X2p, Arm_Call_Scores_TP53WT$X2q),
  Chrm3 = paste0(Arm_Call_Scores_TP53WT$X3p, Arm_Call_Scores_TP53WT$X3q),
  Chrm4 = paste0(Arm_Call_Scores_TP53WT$X4p, Arm_Call_Scores_TP53WT$X4q),
  Chrm5 = paste0(Arm_Call_Scores_TP53WT$X5p, Arm_Call_Scores_TP53WT$X5q),
  Chrm6 = paste0(Arm_Call_Scores_TP53WT$X6p, Arm_Call_Scores_TP53WT$X6q),
  Chrm7 = paste0(Arm_Call_Scores_TP53WT$X7p, Arm_Call_Scores_TP53WT$X7q),
  Chrm8 = paste0(Arm_Call_Scores_TP53WT$X8p, Arm_Call_Scores_TP53WT$X8q),
  Chrm9 = paste0(Arm_Call_Scores_TP53WT$X9p, Arm_Call_Scores_TP53WT$X9q),
  Chrm10 = paste0(Arm_Call_Scores_TP53WT$X10p, Arm_Call_Scores_TP53WT$X10q),
  Chrm11 = paste0(Arm_Call_Scores_TP53WT$X11p, Arm_Call_Scores_TP53WT$X11q),
  Chrm12 = paste0(Arm_Call_Scores_TP53WT$X12p, Arm_Call_Scores_TP53WT$X12q),
  Chrm16 = paste0(Arm_Call_Scores_TP53WT$X16p, Arm_Call_Scores_TP53WT$X16q),
  Chrm17 = paste0(Arm_Call_Scores_TP53WT$X17p, Arm_Call_Scores_TP53WT$X17q),
  Chrm18 = paste0(Arm_Call_Scores_TP53WT$X18p, Arm_Call_Scores_TP53WT$X18q),
  Chrm19 = paste0(Arm_Call_Scores_TP53WT$X19p, Arm_Call_Scores_TP53WT$X19q),
  Chrm20 = paste0(Arm_Call_Scores_TP53WT$X20p, Arm_Call_Scores_TP53WT$X20q)
)


#MergeChrmTCGA_TP53WT
GainLoss.p.q.TGCA_TP53WT<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA_TP53WT[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA_TP53WT[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA_TP53WT<- rbind(GainLoss.p.q.TGCA_TP53WT, x)
}
rownames(GainLoss.p.q.TGCA_TP53WT)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA_TP53WT)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA_TP53WT$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA_TP53WT$Split.MeanP<-(GainLoss.p.q.TGCA_TP53WT$Gain.p - GainLoss.p.q.TGCA_TP53WT$Loss.p)/
  (GainLoss.p.q.TGCA_TP53WT$Gain.p + GainLoss.p.q.TGCA_TP53WT$Loss.p)
GainLoss.p.q.TGCA_TP53WT$Split.MeanQ<-(GainLoss.p.q.TGCA_TP53WT$Gain.q - GainLoss.p.q.TGCA_TP53WT$Loss.q)/
  (GainLoss.p.q.TGCA_TP53WT$Gain.q + GainLoss.p.q.TGCA_TP53WT$Loss.q)
GainLoss.p.q.TGCA_TP53WT$Whole.Mean<-(GainLoss.p.q.TGCA_TP53WT$Gain - GainLoss.p.q.TGCA_TP53WT$Loss)/
  (GainLoss.p.q.TGCA_TP53WT$Gain + GainLoss.p.q.TGCA_TP53WT$Loss)

intermediate2TP53WT<- GainLoss.p.q.TGCA_TP53WT[c(9,10,12,11)]
intermediate2TP53WT$Chrm<- factor(intermediate2TP53WT$Chrm, levels= intermediate2TP53WT$Chrm)

intermediate2TP53WT_melt<- melt(intermediate2TP53WT)
intermediate2TP53WT_melt$Chrm<- factor(intermediate2TP53WT_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


ggplot(intermediate2TP53WT_melt, aes(y=Chrm, x=variable, 
                                   fill= value))+
  geom_tile()+
  ggtitle("TCGA TP53WT Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#4x4 plot.TCGA.TP53WT.Splitp.Whole.Splitq.pdf
# 7q loss. (4 7q loss)
# 8p loss, 8q gain ( 1 each) 


# reformat into two rows: whole vs split: 
intermediate2TP53WT_meltp<- subset(intermediate2TP53WT_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2TP53WT_meltp$Chrm<- paste0(intermediate2TP53WT_meltp$Chrm, "p")
intermediate2TP53WT_meltp$variable<- str_replace(intermediate2TP53WT_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2TP53WT_meltq<-subset(intermediate2TP53WT_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2TP53WT_meltq$Chrm<- paste0(intermediate2TP53WT_meltq$Chrm, "q")
intermediate2TP53WT_meltq$variable<- str_replace(intermediate2TP53WT_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate2TP53WT_melt2<-rbind(intermediate2TP53WT_meltp, intermediate2TP53WT_meltq)
intermediate2TP53WT_melt2$Chrm<- factor(intermediate2TP53WT_melt2$Chrm, 
                                      levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                                "16q","16p","12q","12p","11q","11p","10q","10p",
                                                "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                                "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediate2TP53WT_melt2, aes(y=Chrm, x=variable, 
                                    fill= value))+
  geom_tile()+
  ggtitle("TCGA TP53WT arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#5x5 plot.TCGA.Split.Whole_TP53WT.pdf



## Now for TP53 Mutant: 

Arm_Call_Scores_TP53Mut<- subset(TCGA_Aneuploidy, Sample %in% TCGA_TP53Mut)


# TCGA chromosome arm data TP53Mut
MergeChrmTCGA_TP53Mut<- data.frame(
  Chrm1 = paste0(Arm_Call_Scores_TP53Mut$X1p, Arm_Call_Scores_TP53Mut$X1q),
  Chrm2 = paste0(Arm_Call_Scores_TP53Mut$X2p, Arm_Call_Scores_TP53Mut$X2q),
  Chrm3 = paste0(Arm_Call_Scores_TP53Mut$X3p, Arm_Call_Scores_TP53Mut$X3q),
  Chrm4 = paste0(Arm_Call_Scores_TP53Mut$X4p, Arm_Call_Scores_TP53Mut$X4q),
  Chrm5 = paste0(Arm_Call_Scores_TP53Mut$X5p, Arm_Call_Scores_TP53Mut$X5q),
  Chrm6 = paste0(Arm_Call_Scores_TP53Mut$X6p, Arm_Call_Scores_TP53Mut$X6q),
  Chrm7 = paste0(Arm_Call_Scores_TP53Mut$X7p, Arm_Call_Scores_TP53Mut$X7q),
  Chrm8 = paste0(Arm_Call_Scores_TP53Mut$X8p, Arm_Call_Scores_TP53Mut$X8q),
  Chrm9 = paste0(Arm_Call_Scores_TP53Mut$X9p, Arm_Call_Scores_TP53Mut$X9q),
  Chrm10 = paste0(Arm_Call_Scores_TP53Mut$X10p, Arm_Call_Scores_TP53Mut$X10q),
  Chrm11 = paste0(Arm_Call_Scores_TP53Mut$X11p, Arm_Call_Scores_TP53Mut$X11q),
  Chrm12 = paste0(Arm_Call_Scores_TP53Mut$X12p, Arm_Call_Scores_TP53Mut$X12q),
  Chrm16 = paste0(Arm_Call_Scores_TP53Mut$X16p, Arm_Call_Scores_TP53Mut$X16q),
  Chrm17 = paste0(Arm_Call_Scores_TP53Mut$X17p, Arm_Call_Scores_TP53Mut$X17q),
  Chrm18 = paste0(Arm_Call_Scores_TP53Mut$X18p, Arm_Call_Scores_TP53Mut$X18q),
  Chrm19 = paste0(Arm_Call_Scores_TP53Mut$X19p, Arm_Call_Scores_TP53Mut$X19q),
  Chrm20 = paste0(Arm_Call_Scores_TP53Mut$X20p, Arm_Call_Scores_TP53Mut$X20q)
)


#MergeChrmTCGA_TP53Mut
GainLoss.p.q.TGCA_TP53Mut<- data.frame()

for (i in 1:17){
  x = c(length(which(MergeChrmTCGA_TP53Mut[,i] %in% c( "10","1-1"))), 
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c( "-11","01"))), 
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c("-10", "-11"))), 
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c("0-1","1-1"))), 
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c( "11"))), 
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c("-1-1"))), 
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c("00"))), 
        
        length(which(MergeChrmTCGA_TP53Mut[,i] %in% c("10","1-1", "-11","01", "-10", "-11", "0-1","1-1", "-1-1", "11"))) ) 
  GainLoss.p.q.TGCA_TP53Mut<- rbind(GainLoss.p.q.TGCA_TP53Mut, x)
}
rownames(GainLoss.p.q.TGCA_TP53Mut)<- c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20)
colnames(GainLoss.p.q.TGCA_TP53Mut)<- c("Gain.p", "Gain.q", "Loss.p", "Loss.q", "Gain", "Loss", "Not.Aneuploid", "All.Aneuploid")
GainLoss.p.q.TGCA_TP53Mut$Chrm<-as.character(c(1,2,3,4,5,6,7,8,9,10,11,12,16,17,18,19,20))


# Now calculate frequency of gain p, loss p in split chromosomes, and mean gain/loss/nautral in whole chromosomes
GainLoss.p.q.TGCA_TP53Mut$Split.MeanP<-(GainLoss.p.q.TGCA_TP53Mut$Gain.p - GainLoss.p.q.TGCA_TP53Mut$Loss.p)/
  (GainLoss.p.q.TGCA_TP53Mut$Gain.p + GainLoss.p.q.TGCA_TP53Mut$Loss.p)
GainLoss.p.q.TGCA_TP53Mut$Split.MeanQ<-(GainLoss.p.q.TGCA_TP53Mut$Gain.q - GainLoss.p.q.TGCA_TP53Mut$Loss.q)/
  (GainLoss.p.q.TGCA_TP53Mut$Gain.q + GainLoss.p.q.TGCA_TP53Mut$Loss.q)
GainLoss.p.q.TGCA_TP53Mut$Whole.Mean<-(GainLoss.p.q.TGCA_TP53Mut$Gain - GainLoss.p.q.TGCA_TP53Mut$Loss)/
  (GainLoss.p.q.TGCA_TP53Mut$Gain + GainLoss.p.q.TGCA_TP53Mut$Loss)

intermediate2TP53Mut<- GainLoss.p.q.TGCA_TP53Mut[c(9,10,12,11)]
intermediate2TP53Mut$Chrm<- factor(intermediate2TP53Mut$Chrm, levels= intermediate2TP53Mut$Chrm)

intermediate2TP53Mut_melt<- melt(intermediate2TP53Mut)
intermediate2TP53Mut_melt$Chrm<- factor(intermediate2TP53Mut_melt$Chrm, levels= c(20,19,18,17,16,12,11,10,9,8,7,6,5,4,3,2,1) )


ggplot(intermediate2TP53Mut_melt, aes(y=Chrm, x=variable, 
                                     fill= value))+
  geom_tile()+
  ggtitle("TCGA TP53Mut Arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#4x4 plot.TCGA.TP53Mut.Splitp.Whole.Splitq.pdf


# reformat into two rows: whole vs split: 
intermediate2TP53Mut_meltp<- subset(intermediate2TP53Mut_melt, variable %in% c("Split.MeanP", "Whole.Mean") ) 
intermediate2TP53Mut_meltp$Chrm<- paste0(intermediate2TP53Mut_meltp$Chrm, "p")
intermediate2TP53Mut_meltp$variable<- str_replace(intermediate2TP53Mut_meltp$variable, "Split.MeanP", "Split.Mean")
intermediate2TP53Mut_meltq<-subset(intermediate2TP53Mut_melt, variable %in% c("Split.MeanQ", "Whole.Mean") ) 
intermediate2TP53Mut_meltq$Chrm<- paste0(intermediate2TP53Mut_meltq$Chrm, "q")
intermediate2TP53Mut_meltq$variable<- str_replace(intermediate2TP53Mut_meltq$variable, "Split.MeanQ", "Split.Mean")
intermediate2TP53Mut_melt2<-rbind(intermediate2TP53Mut_meltp, intermediate2TP53Mut_meltq)
intermediate2TP53Mut_melt2$Chrm<- factor(intermediate2TP53Mut_melt2$Chrm, 
                                        levels= c("20q", "20p", "19q", "19p", "18q","18p","17q","17p", 
                                                  "16q","16p","12q","12p","11q","11p","10q","10p",
                                                  "9q","9p","8q","8p","7q","7p","6q","6p","5q","5p",
                                                  "4q","4p","3q","3p","2q","2p","1q","1p") )

ggplot(intermediate2TP53Mut_melt2, aes(y=Chrm, x=variable, 
                                      fill= value))+
  geom_tile()+
  ggtitle("TCGA TP53Mut arm specifc gain")+
  scale_fill_gradient2(low="Blue", mid="white", high="Red", midpoint=0, limits=c(-1, 1),
                       name="Chrm. Change") +
  theme_classic()
#5x5 plot.TCGA.Split.Whole_TP53Mut.pdf


write.csv(GainLoss.p.q.TGCA_TP53WT, "SplitChrm_Frequency_TCGA_TP53WT.csv")
write.csv(GainLoss.p.q.TGCA_TP53Mut, "SplitChrm_Frequency_TCGA_TP53Mut.csv")



for( i in 1:17){
  x<- chisq.test(data.frame(c(GainLoss.p.q.TGCA_TP53WT$Gain.p[i],  # WT p gain
                              GainLoss.p.q.TGCA_TP53WT$Loss.p[i]), # WT p loss
                            c(GainLoss.p.q.TGCA_TP53Mut$Gain.p[i], #                  Mutant p gain
                              GainLoss.p.q.TGCA_TP53Mut$Loss.p[i])))$p.value #        Mutant p loss
  print(paste(x*51, " p-value for p arm, Chrm ", GainLoss.p.q.TGCA_TP53Mut$Chrm[i])) # 
}
# [1] "0.0233947415261912  p-value for p arm, Chrm  1".  .
#[1] "33.0801869223605  p-value for p arm, Chrm  2"
#[1] "0.50413332481033  p-value for p arm, Chrm  3"
#[1] "32.8766086405003  p-value for p arm, Chrm  4"
#[1] "0.0202947386610104  p-value for p arm, Chrm  5".  .
#[1] "1.60135390317038e-10  p-value for p arm, Chrm  6" ***
#[1] "43.6227826497355  p-value for p arm, Chrm  7"
#[1] "5.67998530733723  p-value for p arm, Chrm  8"
#[1] "9.58185053932872e-06  p-value for p arm, Chrm  9" ***
#[1] "0.825726608032869  p-value for p arm, Chrm  10"
#[1] "0.0981537925370213  p-value for p arm, Chrm  11"
#[1] "0.294764336324561  p-value for p arm, Chrm  12"
#[1] "4.59638168832529e-19  p-value for p arm, Chrm  16". ***
#[1] "1.25696512880759  p-value for p arm, Chrm  17"
#[1] "2.6989721047324e-06  p-value for p arm, Chrm  18". ***
#[1] "0.0310509264782394  p-value for p arm, Chrm  19".  .
#[1] "0.00534400057480255  p-value for p arm, Chrm  20" *


for( i in 1:17){
  x<- chisq.test(data.frame(c(GainLoss.p.q.TGCA_TP53WT$Gain.q[i],  # WT q gain
                              GainLoss.p.q.TGCA_TP53WT$Loss.q[i]), # WT q loss
                            c(GainLoss.p.q.TGCA_TP53Mut$Gain.q[i], #                  Mutant q gain
                              GainLoss.p.q.TGCA_TP53Mut$Loss.q[i])))$p.value #        Mutant q loss
  print(paste(x*51, " p-value for q arm, Chrm ", GainLoss.p.q.TGCA_TP53Mut$Chrm[i])) # 
}

# [1] "0.000336360266886361  p-value for q arm, Chrm  1". **
#[1] "37.950793549531  p-value for q arm, Chrm  2"
#[1] "6.08204871417285e-18  p-value for q arm, Chrm  3". ***
#[1] "16.65103388967  p-value for q arm, Chrm  4"
#[1] "0.228970440408188  p-value for q arm, Chrm  5"
#[1] "7.56111080424093e-07  p-value for q arm, Chrm  6". ***
#[1] "3.96660855210836  p-value for q arm, Chrm  7"
#[1] "21.5706225912435  p-value for q arm, Chrm  8"
#[1] "14.3395941763356  p-value for q arm, Chrm  9"
#[1] "8.64178420395788  p-value for q arm, Chrm  10"
#[1] "1.77805492481085e-11  p-value for q arm, Chrm  11". ***
#[1] "0.000119193759618964  p-value for q arm, Chrm  12".  **
#[1] "2.33387988393348e-12  p-value for q arm, Chrm  16". ***
#[1] "0.955659575536864  p-value for q arm, Chrm  17"
#[1] "14.5450330489473  p-value for q arm, Chrm  18"
#[1] "8.21850214011097e-10  p-value for q arm, Chrm  19". ***
#[1] "8.29456930833415  p-value for q arm, Chrm  20"


for( i in 1:17){
  x<- chisq.test(data.frame(c(GainLoss.p.q.TGCA_TP53WT$Gain[i],  # WT q gain
                              GainLoss.p.q.TGCA_TP53WT$Loss[i]), # WT q loss
                            c(GainLoss.p.q.TGCA_TP53Mut$Gain[i], #                  Mutant q gain
                              GainLoss.p.q.TGCA_TP53Mut$Loss[i])))$p.value #        Mutant q loss
  print(paste(x*51, " p-value for whole chrm, Chrm ", GainLoss.p.q.TGCA_TP53Mut$Chrm[i])) # 
}

# [1] "0.000326245405921779  p-value for whole chrm, Chrm  1". **
#[1] "0.0877736392694946  p-value for whole chrm, Chrm  2"
#[1] "0.0909882493143229  p-value for whole chrm, Chrm  3"
#[1] "7.34673231757661e-08  p-value for whole chrm, Chrm  4". ***
#[1] "7.07966926192331e-19  p-value for whole chrm, Chrm  5". ***
#[1] "0.000135627933458418  p-value for whole chrm, Chrm  6".   **
#[1] "2.17881255002312  p-value for whole chrm, Chrm  7"
#[1] "0.671156121701342  p-value for whole chrm, Chrm  8"
#[1] "4.40609511889369  p-value for whole chrm, Chrm  9"
#[1] "7.51785435545935  p-value for whole chrm, Chrm  10"
#[1] "0.117947632455503  p-value for whole chrm, Chrm  11"
#[1] "7.95700624602025e-24  p-value for whole chrm, Chrm  12". ***
#[1] "1.35120423996019e-25  p-value for whole chrm, Chrm  16".  ***
#[1] "1.49857668369087e-44  p-value for whole chrm, Chrm  17". ***
#[1] "2.5465319624287  p-value for whole chrm, Chrm  18"
#[1] "2.60166232481822e-16  p-value for whole chrm, Chrm  19". ***
#[1] "29.5305883454907  p-value for whole chrm, Chrm  20"


       #### Chromosome arm separation: MSK & (TCGA) & DepMap Primary vs Metastasis  #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between DepMap and TCGA and MSK


# TCGA Per Tumor type analysis: 
# TCGA HAS VERY LIMITED METASTATIC SAMPLES AND MOST OF THEM ARE FROM ONLY ONE TISSUE TYPE. NOT REPRESENTATIVE. 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")


TCGA_Group<- list(Metastasis = subset(TCGA_Sample, SAMPLE_TYPE == "Metastasis")$SAMPLE_ID, 
                  Primary = subset(TCGA_Sample, SAMPLE_TYPE == "Primary")$SAMPLE_ID)


# TCGA chromosome arm data
TCGA.Split.Metastasis<- data.frame(Category= character(), 
                                       Number.Split = as.numeric(),
                                       Number.Whole =as.numeric(), 
                                       Number.NotAneuploid = as.numeric(), 
                                       Percent_Split= as.numeric())

for (i in 1:2){ 
  SubsetType<- subset(TCGA_Aneuploidy, Sample %in% TCGA_Group[[i]] )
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
  
  TCGA.Split.Metastasis<- rbind(TCGA.Split.Metastasis, data.frame(Category= names(TCGA_Group)[i], 
                                                                          Number.Split= Sum.Split, 
                                                                          Number.Whole = Sum.Whole, 
                                                                          Number.NotAneuploid = Sum.Eu, 
                                                                          Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.Metastasis
#    Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split ???
#1 Metastasis          879         1324                2762         39.90014
#2    Primary        21669        22701               93571         48.83705

chisq.test(data.frame(c(879, 1324), c(21669,22701)))$p.value #   Metastasis to primary: p= 3.064849e-16






# MSK  Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")


MSK_Group<- list("Metastasis" = subset(MSK_Info,  `Sample Type` == "Metastasis" & `Metastatic patient` == TRUE)$`Sample ID`, 
                 "PriMet" = subset(MSK_Info,  `Sample Type` == "Primary" & `Metastatic patient` == TRUE)$`Sample ID`, 
                 "Primary" = subset(MSK_Info,  `Sample Type` == "Primary" & `Metastatic patient` == FALSE)$`Sample ID` )

# TCGA chromosome arm data
MSK.Split.Metastasis<- data.frame(Category= character(), 
                                      Number.Split = as.numeric(),
                                      Number.Whole =as.numeric(), 
                                      Number.NotAneuploid = as.numeric(), 
                                      Percent_Split= as.numeric())


for (i in 1:3){ 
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
#     Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#2     PriMet        24057        19307              156233         55.47689
#3    Primary         5787         4605               55755         55.68707
#1 Metastasis        26378        16910              123397         60.93606

chisq.test(data.frame(c(26378, 16910), c(24057,19307)))$p.value #  Primary-Met to Metastasis: p= 1.28461e-59
chisq.test(data.frame(c(26378, 16910), c(5787,4605)))$p.value #  Primary to Metastasis: p= 1.195064e-22
chisq.test(data.frame(c(24057,19307), c(5787,4605)))$p.value #  Primary to pri-met: p= 0.71 NS 





# DepMap Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")


DepMap_Group<- list(Metastasis = subset(Cell_Info, PrimaryOrMetastasis == "Metastatic")$ModelID, 
                    Primary = subset(Cell_Info,  PrimaryOrMetastasis == "Primary")$ModelID )

# DepMap chromosome arm data
DepMap.Split.Metastasis<- data.frame(Category= character(), 
                                         Number.Split = as.numeric(),
                                         Number.Whole =as.numeric(), 
                                         Number.NotAneuploid = as.numeric(), 
                                         Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(Arm_Call_Scores, X %in% DepMap_Group[[i]] )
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
  
  DepMap.Split.Metastasis<- rbind(DepMap.Split.Metastasis, data.frame(Category= names(DepMap_Group)[i], 
                                                                              Number.Split= Sum.Split, 
                                                                              Number.Whole = Sum.Whole, 
                                                                              Number.NotAneuploid = Sum.Eu, 
                                                                              Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

DepMap.Split.Metastasis
#    Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#2    Primary         3042         1771                4775         63.20382
#1 Metastasis         2038         1173                2484         63.46932


chisq.test(data.frame(c(2038, 1173), c(3042,1771)))$p.value # Primary to Metastasis: p= 0.8273327. NS



## Plot ### 

MSK.Split.Metastasis<- MSK.Split.Metastasis[order(MSK.Split.Metastasis$Percent_An_Split),]
MSK.Split.Metastasis$Category<- factor(MSK.Split.Metastasis$Category, 
                                           levels= MSK.Split.Metastasis$Category)

ggplot(MSK.Split.Metastasis, aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("MSK: category")+
  ylab("Aneuploid chromosome arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.MSK.Metastasis.pdf
# 5x4


TCGA.Split.Metastasis<- TCGA.Split.Metastasis[order(TCGA.Split.Metastasis$Percent_An_Split),]
TCGA.Split.Metastasis$Category<- factor(TCGA.Split.Metastasis$Category, 
                                            levels= TCGA.Split.Metastasis$Category)

ggplot(TCGA.Split.Metastasis, aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("TCGA: Category")+
  ylab("Aneuploid chromosome arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.TCGA.Primary.pdf
# 4x3 




DepMap.Split.Metastasis<- DepMap.Split.Metastasis[order(DepMap.Split.Metastasis$Percent_An_Split),]
DepMap.Split.Metastasis$Category<- factor(DepMap.Split.Metastasis$Category, 
                                              levels= DepMap.Split.Metastasis$Category)

ggplot(DepMap.Split.Metastasis, aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("DepMap: Category")+
  ylab("Aneuploid chromosome arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.DepMap.Primary.pdf
# 5x4


Split.Metastasis<- rbind(DepMap.Split.Metastasis, MSK.Split.Metastasis)
#Split.Metastasis<- rbind(Split.Metastasis, TCGA.Split.Metastasis) #TCGA has very limited metastasis data. removed. 
Split.Metastasis$Dataset<- c("DepMap","DepMap", "MSK","MSK","MSK")
Split.Metastasis$ID<- paste0(Split.Metastasis$Category,"_", Split.Metastasis$Dataset)
Split.Metastasis$ID<- factor(Split.Metastasis$ID, 
                                 levels= c("Primary_DepMap", "Metastasis_DepMap", 
                                           "Primary_MSK", "PriMet_MSK","Metastasis_MSK", 
                                           "Primary_TCGA", "Metastasis_TCGA" ))
ggplot(Split.Metastasis, aes(x=ID, y=Percent_An_Split, fill=Dataset))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("")+
  ylab("Aneuploid chromosome\narm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.DepMap.MSK.PriMet.pdf
# 6x4





       #### Chromosome arm separation: TCGA & DepMap Genome Doubling  #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between DepMap and TCGA


# TCGA Genome Doubling analysis: 
TCGA.Split.GD<- data.frame(Category= character(), 
                                   Number.Split = as.numeric(),
                                   Number.Whole =as.numeric(), 
                                   Number.NotAneuploid = as.numeric(), 
                                   Percent_Split= as.numeric())

SubsetType<- subset(TCGA_Aneuploidy, Genome_doublings == 0 )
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
  
  TCGA.Split.GD<- rbind(TCGA.Split.GD, data.frame(Category= "No Doubling", 
                                                                  Number.Split= Sum.Split, 
                                                                  Number.Whole = Sum.Whole, 
                                                                  Number.NotAneuploid = Sum.Eu, 
                                                                  Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
  # Now add GD >0
  SubsetType<- subset(TCGA_Aneuploidy, Genome_doublings != 0 )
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
  
  TCGA.Split.GD<- rbind(TCGA.Split.GD, data.frame(Category= "Genome_Doubling", 
                                                  Number.Split= Sum.Split, 
                                                  Number.Whole = Sum.Whole, 
                                                  Number.NotAneuploid = Sum.Eu, 
                                                  Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))

  

TCGA.Split.GD
#          Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1     No Doubling        10235         8036               81350         56.01773
#2 Genome_Doubling        12518        16217               15768         43.56360

chisq.test(data.frame(c(10235, 8036), c(12518,16217)))$p.value #   GD negative to positive: p= 9.156262e-153








# DepMap Per GENOME DOUBLING analysis: 
head(Aneuploidy_Scores)
Cell_Lines_GD0<- subset(Aneuploidy_Scores, Genome.doublings ==0 )$DepMap_ID
Cell_Lines_GD1<- subset(Aneuploidy_Scores, Genome.doublings !=0 )$DepMap_ID


# DepMap chromosome arm data
DepMap.Split.GD<- data.frame(Category= character(), 
                                     Number.Split = as.numeric(),
                                     Number.Whole =as.numeric(), 
                                     Number.NotAneuploid = as.numeric(), 
                                     Percent_Split= as.numeric())

SubsetType<- subset(Arm_Call_Scores, X %in% Cell_Lines_GD0)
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
  
  DepMap.Split.GD<- rbind(DepMap.Split.GD, data.frame(Category= "No Doubling", 
                                                                      Number.Split= Sum.Split, 
                                                                      Number.Whole = Sum.Whole, 
                                                                      Number.NotAneuploid = Sum.Eu, 
                                                                      Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
  SubsetType<- subset(Arm_Call_Scores, X %in% Cell_Lines_GD1)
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
  
  DepMap.Split.GD<- rbind(DepMap.Split.GD, data.frame(Category= "Genome Doubling", 
                                                      Number.Split= Sum.Split, 
                                                      Number.Whole = Sum.Whole, 
                                                      Number.NotAneuploid = Sum.Eu, 
                                                      Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
  

  
DepMap.Split.GD
#          Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1     No Doubling         1600          642                5935         71.36485
#2 Genome Doubling         3851         2464                2457         60.98179

chisq.test(data.frame(c(1600, 642), c(3851,2464)))$p.value # Genome Doubling: p=  1.994156e-18



Split.GD<- rbind(DepMap.Split.GD, TCGA.Split.GD)
Split.GD$Dataset<- c("DepMap","DepMap", "TCGA","TCGA")
Split.GD$ID<- paste0(Split.GD$Dataset,"_", Split.GD$Category)
Split.GD$ID<- factor(Split.GD$ID, 
                             levels= c("DepMap_No Doubling", "DepMap_Genome Doubling", 
                                       "TCGA_No Doubling", "TCGA_Genome_Doubling" ))
ggplot(Split.GD, aes(x=ID, y=Percent_An_Split, fill=Dataset))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("")+
  ylab("Aneuploid chromosome\narm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.DepMap.TCGA.GenomeDoubling.pdf
# 6x4




       #### Chromosome arm separation: MSK & TCGA & DepMap TP53  #### 

# DOES TP53 INFLUENCE P-Q ARM SPLITTING 

# TCGA Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_TP53WT <- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_TP53Mut) # all in list, remove from list


TCGA_Group<- list(TP53WT = TCGA_TP53WT, 
                  TP53Mut = TCGA_TP53Mut )

# TCGA chromosome arm data
TCGA.Split.P53<- data.frame(Category= character(), 
                                       Number.Split = as.numeric(),
                                       Number.Whole =as.numeric(), 
                                       Number.NotAneuploid = as.numeric(), 
                                       Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(TCGA_Aneuploidy, Sample %in% TCGA_Group[[i]] )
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
  
  TCGA.Split.P53<- rbind(TCGA.Split.P53, data.frame(Category= names(TCGA_Group)[i], 
                                                                          Number.Split= Sum.Split, 
                                                                          Number.Whole = Sum.Whole, 
                                                                          Number.NotAneuploid = Sum.Eu, 
                                                                          Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.P53
#   Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   TP53WT        10844        14074               74066         43.51874
#2  TP53Mut        11718         9974               22344         54.01992

chisq.test(data.frame(c(10844, 14074), c(11718,9974)))$p.value # TP53 WT Primary to Metastasis: p= 2.80549e-113




# MSK  Per TP53 analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

# Split MSK into metastasis and Primary datasets
MSK_TP53Mut<- unique(subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$"Tumor_Sample_Barcode")
MSK_TP53WT<- subset(MSK_Info, ! `Sample ID` %in% MSK_TP53Mut)$"Sample ID"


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




# DepMap Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

DepMap_TP53Mut<- unique(subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)
DepMap_TP53WT <- setdiff(Arm_Call_Scores$X, DepMap_TP53Mut) # all in list, remove from list


DepMap_Group<- list(TP53WT = DepMap_TP53WT, 
                    TP53Mut = DepMap_TP53Mut)

# DepMap chromosome arm data
DepMap.Split.P53<- data.frame(Category= character(), 
                                         Number.Split = as.numeric(),
                                         Number.Whole =as.numeric(), 
                                         Number.NotAneuploid = as.numeric(), 
                                         Percent_Split= as.numeric())


for (i in 1:2){ 
  SubsetType<- subset(Arm_Call_Scores, X %in% DepMap_Group[[i]] )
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
  
  DepMap.Split.P53<- rbind(DepMap.Split.P53, data.frame(Category= names(DepMap_Group)[i], 
                                                                              Number.Split= Sum.Split, 
                                                                              Number.Whole = Sum.Whole, 
                                                                              Number.NotAneuploid = Sum.Eu, 
                                                                              Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

DepMap.Split.P53
#    Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   TP53WT         1159          717                3394         61.78038
#2  TP53Mut         4292         2389                4998         64.24188

chisq.test(data.frame(c(1159, 717), c(4292,2389)))$p.value # TP53 WT to Mut : p= NS. 0.05336712



## Plot ### 

Split.P53<- rbind(DepMap.Split.P53, TCGA.Split.P53)
Split.P53<- rbind(Split.P53, MSK.Split.P53)
Split.P53$Dataset<- c("DepMap","DepMap", "TCGA", "TCGA","MSK","MSK")
Split.P53$ID<- paste0(Split.P53$Category,"_", Split.P53$Dataset)
Split.P53$ID<- factor(Split.P53$ID, 
                                 levels= c("TP53WT_DepMap", "TP53Mut_DepMap", 
                                           "TP53WT_MSK", "TP53Mut_MSK", 
                                           "TP53WT_TCGA", "TP53Mut_TCGA" ))
ggplot(Split.P53, aes(x=ID, y=Percent_An_Split, fill=Dataset))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("")+
  ylab("Aneuploid chromosome\narm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.AllDataset.TP53.pdf
# 6x4



       #### Chromosome arm separation: MSK & TCGA & DepMap Correlate with total aneuploidy: #####

# Count aneuploidy 
# count split & whole chromosomes 


## TCGA 
count_Whole <- function(row) {  sum(row %in% c("11", "-1-1"))}
count_Split <- function(row) {  sum(row %in% c("10", "-10", "01", "0-1", "1-1", "-11")) }

MergeChrmTCGA$Aneu.WholeChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Whole)
MergeChrmTCGA$Aneu.SplitChrm <- apply(MergeChrmTCGA[, 1:17], 1, count_Split)
MergeChrmTCGA$PercentSplit<- MergeChrmTCGA$Aneu.SplitChrm/(MergeChrmTCGA$Aneu.SplitChrm + MergeChrmTCGA$Aneu.WholeChrm)


TCGA_Aneu.Split<- TCGA_Aneuploidy
TCGA_Aneu.Split<- cbind(TCGA_Aneu.Split, MergeChrmTCGA)
TCGA_Aneu.Split$SumAneu <- rowSums(abs(TCGA_Aneu.Split[,14:52]), na.rm=TRUE)

TCGA_Aneu.Split


# Does percent splitting correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= TCGA_Aneu.Split$SumAneu, y= TCGA_Aneu.Split$PercentSplit))+
  geom_point()+
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.TCGA.Split.TotanAneu.pdf


# Does percent splitting correlate with aneuploidy score? 
ggplot(TCGA_Aneu.Split, aes(x= TCGA_Aneu.Split$SumAneu, y= TCGA_Aneu.Split$Aneu.SplitChrm))+
  geom_point()+ 
  labs(x= "Aneuploidy Score", 
                      y= "Total Count p-q splitting")+ 
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.TCGA.SplitCount.TotanAneu.pdf

x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$Aneu.SplitChrm)
x
# Cor = 0.5627276
# p-value = 0


x<- cor.test(TCGA_Aneu.Split$SumAneu, TCGA_Aneu.Split$PercentSplit)
# Cor = -0.3273004
# p-value = 3.149759e-224




## DepMap 
count_Whole <- function(row) {  sum(row %in% c("11", "-1-1"))}
count_Split <- function(row) {  sum(row %in% c("10", "-10", "01", "0-1", "1-1", "-11")) }

MergeChrmDepMap$Aneu.WholeChrm <- apply(MergeChrmDepMap, 1, count_Whole)
MergeChrmDepMap$Aneu.SplitChrm <- apply(MergeChrmDepMap, 1, count_Split)
MergeChrmDepMap$PercentSplit<- MergeChrmDepMap$Aneu.SplitChrm/(MergeChrmDepMap$Aneu.SplitChrm + MergeChrmDepMap$Aneu.WholeChrm)


DepMap_Aneu.Split<- Arm_Call_Scores
DepMap_Aneu.Split<- cbind(DepMap_Aneu.Split, MergeChrmDepMap)
DepMap_Aneu.Split$SumAneu <- rowSums(abs(DepMap_Aneu.Split[,2:40]), na.rm=TRUE)


# Does percent splitting correlate with aneuploidy score? 
ggplot(DepMap_Aneu.Split, aes(x= DepMap_Aneu.Split$SumAneu, y= DepMap_Aneu.Split$PercentSplit))+
  geom_point()+
  labs(x= "Aneuploidy Score", 
       y= "Percent of aneuploid chrm p-q splitting")+ 
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.DepMap.Split.TotanAneu.pdf


# Does percent splitting correlate with aneuploidy score? 
ggplot(DepMap_Aneu.Split, aes(x= DepMap_Aneu.Split$SumAneu, y= DepMap_Aneu.Split$Aneu.SplitChrm))+
  geom_point()+
  labs(x= "Aneuploidy Score", 
       y= "Total Count p-q splitting")+ 
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.DepMap.SplitCOUNT.TotanAneu.pdf

x<- cor.test(DepMap_Aneu.Split$SumAneu, DepMap_Aneu.Split$Aneu.SplitChrm)
x$p.value
# Cor = - 0.2309354
# p-value = 1.258e-12


x<- cor.test(DepMap_Aneu.Split$SumAneu, DepMap_Aneu.Split$PercentSplit)
x
# Cor = - 0.2309354
# p-value = 1.258e-12





## MSK 
count_Whole <- function(row) {  sum(row %in% c("11", "-1-1"))}
count_Split <- function(row) {  sum(row %in% c("10", "-10", "01", "0-1", "1-1", "-11")) }

MergeChrmMSK$Aneu.WholeChrm <- apply(MergeChrmMSK, 1, count_Whole)
MergeChrmMSK$Aneu.SplitChrm <- apply(MergeChrmMSK, 1, count_Split)
MergeChrmMSK$PercentSplit<- MergeChrmMSK$Aneu.SplitChrm/(MergeChrmMSK$Aneu.SplitChrm + MergeChrmMSK$Aneu.WholeChrm)


MSK_Aneu.Split<- MSK_Aneuploidy
MSK_Aneu.Split<- cbind(MSK_Aneu.Split, MergeChrmMSK)
MSK_Aneu.Split$SumAneu <- rowSums(abs(MSK_Aneu.Split[,3:41]), na.rm=TRUE)


# Does percent splitting correlate with aneuploidy score? 
ggplot(MSK_Aneu.Split, aes(x= MSK_Aneu.Split$SumAneu, y= MSK_Aneu.Split$PercentSplit))+
  geom_point()+
  labs(x= "Aneuploidy Score", 
       y= "Percent of aneuploid chrm p-q splitting", 
       title = "MSK aneuploidy Score & p-q splitting")+ 
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.MSK.Split.TotanAneu.pdf

# Does TOTAL splitting correlate with aneuploidy score? 
ggplot(MSK_Aneu.Split, aes(x= MSK_Aneu.Split$SumAneu, y= MSK_Aneu.Split$Aneu.SplitChrm))+
  geom_point()+
  labs(x= "Aneuploidy Score", 
       y= "Total Count p-q splitting", 
       title = "MSK aneuploidy Score & Count p-q splitting")+ 
  geom_smooth(method="lm", col="black") +
  theme_classic()
# plot.MSK.SplitCOUNT.TotanAneu.pdf

x<- cor.test(MSK_Aneu.Split$SumAneu, MSK_Aneu.Split$PercentSplit)
x$p.value
# Cor = -0.29585
# p-value = < 2.2e-16

x<- cor.test(MSK_Aneu.Split$SumAneu, MSK_Aneu.Split$Aneu.SplitChrm)
x$p.value
# Cor = 0.5966738
# p-value = 0 






       #### Chromosome arm separation: MSK & TCGA & DepMap Primary vs Metastasis +/- TP53  #### 

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between DepMap and TCGA


# TCGA Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)
TCGA_TP53WT <- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_TP53Mut) # all in list, remove from list


TCGA_Group<- list(TP53WT_Metastasis = subset(TCGA_Sample, SAMPLE_ID %in% TCGA_TP53WT & SAMPLE_TYPE == "Metastasis")$SAMPLE_ID, 
                        TP53WT_Primary = subset(TCGA_Sample, SAMPLE_ID %in% TCGA_TP53WT & SAMPLE_TYPE == "Primary")$SAMPLE_ID, 
                        TP53Mut_Metastasis = subset(TCGA_Sample, SAMPLE_ID %in% TCGA_TP53Mut & SAMPLE_TYPE == "Metastasis")$SAMPLE_ID, 
                        TP53MUT_Primary = subset(TCGA_Sample, SAMPLE_ID %in% TCGA_TP53Mut & SAMPLE_TYPE == "Primary")$SAMPLE_ID )

# TCGA chromosome arm data
TCGA.Split.P53.Metastasis<- data.frame(Category= character(), 
                                Number.Split = as.numeric(),
                                Number.Whole =as.numeric(), 
                                Number.NotAneuploid = as.numeric(), 
                                Percent_Split= as.numeric())


for (i in 1:4){ 
  SubsetType<- subset(TCGA_Aneuploidy, Sample %in% TCGA_Group[[i]] )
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
  
  TCGA.Split.P53.Metastasis<- rbind(TCGA.Split.P53.Metastasis, data.frame(Category= names(TCGA_Group)[i], 
                                                            Number.Split= Sum.Split, 
                                                            Number.Whole = Sum.Whole, 
                                                            Number.NotAneuploid = Sum.Eu, 
                                                            Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.P53.Metastasis
#            Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#3 TP53Mut_Metastasis          161          276                 411         36.84211.   --> Very few metastatic samples  Do not include
#1  TP53WT_Metastasis          718         1048                2351         40.65685.   --> Very few metastatic samples  Do not include
#2     TP53WT_Primary        10121        13016               71677         43.74379
#4    TP53MUT_Primary        11548         9685               21894         54.38704

chisq.test(data.frame(c(718, 1048), c(10121,13016)))$p.value # TP53 WT Primary to Metastasis: p= 0.0125196
chisq.test(data.frame(c(161,276), c(11548,9685)))$p.value  # TP53 Mut Primary to Metastasis: p= 4.611181e-13
chisq.test(data.frame(c(718, 1048), c(161,276)))$p.value  # Metastasis TP53 Mut vs WT: p= NS
chisq.test(data.frame(c(10121,13016), c(11548,9685)))$p.value # Primary TP53 Mut vs WT: p= 4.398257e-111



# MSK  Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

# Split MSK into metastasis and Primary datasets
MSK_TP53Mut<- unique(subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$"Tumor_Sample_Barcode")
MSK_TP53WT<- subset(MSK_Info, ! `Sample ID` %in% MSK_TP53Mut)$"Sample ID"


MSK_Group<- list(TP53WT_Metastasis = subset(MSK_Info, `Sample ID` %in% MSK_TP53WT & `Sample Type` == "Metastasis" & `Metastatic patient` == TRUE)$`Sample ID`, 
                  TP53WT_Primary = subset(MSK_Info, `Sample ID` %in% MSK_TP53WT & `Sample Type` == "Primary"& `Metastatic patient` == FALSE)$`Sample ID`, 
                  TP53Mut_Metastasis = subset(MSK_Info, `Sample ID` %in% MSK_TP53Mut & `Sample Type` == "Metastasis"& `Metastatic patient` == TRUE)$`Sample ID`, 
                  TP53MUT_Primary = subset(MSK_Info, `Sample ID` %in% MSK_TP53Mut & `Sample Type` == "Primary"& `Metastatic patient` == FALSE)$`Sample ID` )

# TCGA chromosome arm data
MSK.Split.P53.Metastasis<- data.frame(Category= character(), 
                                       Number.Split = as.numeric(),
                                       Number.Whole =as.numeric(), 
                                       Number.NotAneuploid = as.numeric(), 
                                       Percent_Split= as.numeric())


for (i in 1:4){ 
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
  
  MSK.Split.P53.Metastasis<- rbind(MSK.Split.P53.Metastasis, data.frame(Category= names(TCGA_Group)[i], 
                                                                          Number.Split= Sum.Split, 
                                                                          Number.Whole = Sum.Whole, 
                                                                          Number.NotAneuploid = Sum.Eu, 
                                                                          Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

MSK.Split.P53.Metastasis
#            Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1  TP53WT_Metastasis        10289         7534               62893         57.72878
#2     TP53WT_Primary         3007         2619               38540         53.44828
#3 TP53Mut_Metastasis        16089         9376               60504         63.18084
#4    TP53MUT_Primary         2780         1986               17215         58.32984

chisq.test(data.frame(c(3007,2619), c(2780,1986)))$p.value # TP53 WT Primary to TP53Mut Pri: p= 6.632443e-07
chisq.test(data.frame(c(3007,2619), c(10289,7534)))$p.value # TP53 WT Primary to TP53WT Metastasis: p= 1.762812e-08
chisq.test(data.frame(c(3007,2619), c(16089,9376)))$p.value # TP53 WT Primary to TP53Mut Met: p= 7.212081e-42



# DepMap Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

DepMap_TP53Mut<- unique(subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID)
DepMap_TP53WT <- setdiff(Arm_Call_Scores$X, DepMap_TP53Mut) # all in list, remove from list


DepMap_Group<- list(TP53WT_Metastasis = subset(Cell_Info, ModelID %in% DepMap_TP53WT & PrimaryOrMetastasis == "Metastatic")$ModelID, 
                  TP53WT_Primary = subset(Cell_Info, ModelID %in% DepMap_TP53WT & PrimaryOrMetastasis == "Primary")$ModelID, 
                  
                  TP53Mut_Metastasis = subset(Cell_Info, ModelID %in% DepMap_TP53Mut & PrimaryOrMetastasis == "Metastatic")$ModelID, 
                  TP53Mut_Primary = subset(Cell_Info, ModelID %in% DepMap_TP53Mut & PrimaryOrMetastasis == "Primary")$ModelID, 
                  
                  TP53WT_Unknown = subset(Cell_Info, ModelID %in% DepMap_TP53WT & PrimaryOrMetastasis == "" )$ModelID, 
                  TP53Mut_Unknown = subset(Cell_Info, ModelID %in% DepMap_TP53Mut & PrimaryOrMetastasis == "")$ModelID )

# DepMap chromosome arm data
DepMap.Split.P53.Metastasis<- data.frame(Category= character(), 
                                       Number.Split = as.numeric(),
                                       Number.Whole =as.numeric(), 
                                       Number.NotAneuploid = as.numeric(), 
                                       Percent_Split= as.numeric())


for (i in 1:4){ 
  SubsetType<- subset(Arm_Call_Scores, X %in% DepMap_Group[[i]] )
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
  
  DepMap.Split.P53.Metastasis<- rbind(DepMap.Split.P53.Metastasis, data.frame(Category= names(DepMap_Group)[i], 
                                                                          Number.Split= Sum.Split, 
                                                                          Number.Whole = Sum.Whole, 
                                                                          Number.NotAneuploid = Sum.Eu, 
                                                                          Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

DepMap.Split.P53.Metastasis
#            Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#  TP53WT_Metastasis          447          281                 921         61.40110
#     TP53WT_Primary          645          391                1854         62.25869
# TP53Mut_Metastasis         1591          892                1563         64.07571
#    TP53Mut_Primary         2397         1380                2921         63.46307

chisq.test(data.frame(c(447, 281), c(645,391)))$p.value # TP53 WT Primary to Metastasis: p= NS
chisq.test(data.frame(c(1591,892), c(2397,1380)))$p.value  # TP53 Mut Primary to Metastasis: p= NS
chisq.test(data.frame(c(447, 281), c(1591,892)))$p.value  # Metastasis TP53 Mut vs WT: p= NS
chisq.test(data.frame(c(645,391), c(2397,1380)))$p.value # Primary TP53 Mut vs WT: p= NS



## Plot ### 

MSK.Split.P53.Metastasis<- MSK.Split.P53.Metastasis[order(MSK.Split.P53.Metastasis$Percent_An_Split),]
MSK.Split.P53.Metastasis$Category<- factor(MSK.Split.P53.Metastasis$Category, 
                                            levels= MSK.Split.P53.Metastasis$Category)

ggplot(MSK.Split.P53.Metastasis, aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("MSK: category")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.MSK.Metastasis.TP53.pdf
# 5x4


TCGA.Split.P53.Metastasis<- TCGA.Split.P53.Metastasis[order(TCGA.Split.P53.Metastasis$Percent_An_Split),]
TCGA.Split.P53.Metastasis$Category<- factor(TCGA.Split.P53.Metastasis$Category, 
                                           levels= TCGA.Split.P53.Metastasis$Category)

ggplot(TCGA.Split.P53.Metastasis[c(3,4),], aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("TCGA: Category")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.TCGA.Primary.TP53.pdf
# 4x3 


ggplot(TCGA.Split.P53.Metastasis[c(1,2),], aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("TCGA: Category")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.TCGA.Metastasis.TP53.pdf
# 4x3 



DepMap.Split.P53.Metastasis<- DepMap.Split.P53.Metastasis[order(DepMap.Split.P53.Metastasis$Percent_An_Split),]
DepMap.Split.P53.Metastasis$Category<- factor(DepMap.Split.P53.Metastasis$Category, 
                                            levels= DepMap.Split.P53.Metastasis$Category)

ggplot(DepMap.Split.P53.Metastasis, aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("DepMap: Category")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.DepMap.Primary.TP53.pdf
# 5x4


Split.P53.Metastasis<- rbind(DepMap.Split.P53.Metastasis, TCGA.Split.P53.Metastasis[c(3,4),])
Split.P53.Metastasis<- rbind(Split.P53.Metastasis, MSK.Split.P53.Metastasis)
Split.P53.Metastasis$Dataset<- c("DepMap","DepMap","DepMap","DepMap","TCGA", "TCGA", "MSK","MSK","MSK","MSK")
Split.P53.Metastasis$ID<- paste0(Split.P53.Metastasis$Category,"_", Split.P53.Metastasis$Dataset)
Split.P53.Metastasis$ID<- factor(Split.P53.Metastasis$ID, 
                                              levels= c("TP53WT_Primary_DepMap", "TP53Mut_Primary_DepMap", 
                                                        "TP53WT_Metastasis_DepMap", "TP53Mut_Metastasis_DepMap", 
                                                        "TP53WT_Primary_MSK", "TP53MUT_Primary_MSK", 
                                                        "TP53WT_Metastasis_MSK", "TP53Mut_Metastasis_MSK",
                                                        "TP53WT_Primary_TCGA", "TP53MUT_Primary_TCGA" ))
ggplot(Split.P53.Metastasis, aes(x=ID, y=Percent_An_Split, fill=Dataset))+
  geom_hline(yintercept=c(20,40,60,80))+
  geom_bar(stat="identity")+
  xlab("")+
  ylab("Aneuploid chromosome\narm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,80)+
  theme_classic()
# plot.ChrmSplit.All.Met.TP53.pdf
# 6x4

Split.P53.Metastasis
chisq.test(data.frame(c(645,391), c(16507,9679)))$p.value # MSK TP53Mut Met to DepMap Pri TPWT: p= NS
chisq.test(data.frame(c(447,281), c(16507,9679)))$p.value # MSK TP53Mut Met to DepMap met TPWT: p= NS
chisq.test(data.frame(c(2397,1380), c(16507,9679)))$p.value # MSK TP53Mut Met to DepMap Pri TPmut: p= NS
chisq.test(data.frame(c(1591,892), c(16507,9679)))$p.value # MSK TP53Mut Met to DepMap met TPmut: p= NS



       #### Chromosome arm separation: TCGA by tumor grade  #### 

# Per chromosome (& mean) percent p-q splitting by tumor grade
# also total count p-q splitting by tumor grade


# TCGA Per Tumor type analysis: 

TCGA_Stage<- list(STAGE_I = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE I", "STAGE I/II (NOS)", "STAGE IA", "STAGE IB"))$PATIENT_ID, #NOS = Not otherwise specified. 
                  STAGE_II = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE II",  "STAGE IIA", "STAGE IIB", "STAGE IIC"))$PATIENT_ID, 
                  STAGE_III = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE III",  "STAGE IIIA", "STAGE IIIB", "STAGE IIIC", "STAGE IIIS"))$PATIENT_ID, 
                  STAGE_IV = subset(TCGA_Patient, AJCC_PATHOLOGIC_TUMOR_STAGE %in% c("STAGE IV",  "STAGE IVA", "STAGE IVB", "STAGE IVC"))$PATIENT_ID )
TCGA_Aneuploidy2<- TCGA_Aneuploidy
TCGA_Aneuploidy2$Patient_ID<- gsub(".{3}$", "", TCGA_Aneuploidy2$Sample) #Get patient ID from samples ID (remove last three letters)

# TCGA chromosome arm data
TCGA.Split.Stage<- data.frame(Category= character(), 
                                       Number.Split = as.numeric(),
                                       Number.Whole =as.numeric(), 
                                       Number.NotAneuploid = as.numeric(), 
                                       Percent_Split= as.numeric())


for (i in 1:4){ 
  SubsetType<- subset(TCGA_Aneuploidy2, Patient_ID %in% TCGA_Stage[[i]] )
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
  
  TCGA.Split.Stage<- rbind(TCGA.Split.Stage, data.frame(Category= names(TCGA_Stage)[i], 
                                                                          Number.Split= Sum.Split, 
                                                                          Number.Whole = Sum.Whole, 
                                                                          Number.NotAneuploid = Sum.Eu, 
                                                                          Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}

TCGA.Split.Stage
#     Category Number.Split Number.Whole Number.NotAneuploid Percent_An_Split
#1   STAGE_I         3947         4649               19493         45.91671
#2  STAGE_II         5456         5352               16361         50.48113
#3 STAGE_III         4018         4588               13328         46.68836
#4  STAGE_IV         2353         2086                6378         53.00743

chisq.test(data.frame(c(3947, 4649), c(5456,5352)))$p.value # Stage 1 vs 2 # p= 2.8E-10.   45.9% -> 50.5%
chisq.test(data.frame(c(3947, 4649), c(4018,4588)))$p.value # Stage 1 vs 3 # p= 0.32 NS.   45.9% --> 46.7%
chisq.test(data.frame(c(3947, 4649), c(2353, 2086)))$p.value # Stage 1 vs 4 #p= 1.8 E-14   45.9% --> 53.0%





TCGA.Split.Stage$Category<- factor(TCGA.Split.Stage$Category, 
                                            levels= TCGA.Split.Stage$Category)

ggplot(TCGA.Split.Stage, aes(x=Category, y=Percent_An_Split))+
  geom_hline(yintercept=c(0,20,40,60))+
  geom_bar(stat="identity")+
  xlab("TCGA: Tumor stage")+
  ylab("Aneuploid Chrm percent p-q split (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,60)+
  theme_classic()
# plot.ChrmSplit.TCGA.TumorStage.pdf
# 4x3 




       #### Chromosome arm separation: Percent per cancer type ######

# Per chromosome, per cell line/tissue, are chromosome arms gained/lost together or split (ignore neutral) 
# Compare frequency of arm arm separation between DepMap and TCGA


# DepMap Per cancer Subtype analysis: 
Arm_Call_Scores_Info<- merge(x=Arm_Call_Scores, y=Cell_Info, by.x="X", by.y="DepMap_ID")
# only look at OncotreeLineage subtypes with at least 10 samples
DepMapTypeList<- data.frame(table(Arm_Call_Scores_Info$OncotreeLineage))
DepMapTypeList<- subset(DepMapTypeList, Freq >9)

# DepMap chromosome arm data
DepMap.Split.PerType<- data.frame(OncotreeLineage.Subtype= character(), 
                                  Number.Split = as.numeric(),
                                  Number.Whole =as.numeric(), 
                                  Number.NotAneuploid = as.numeric(), 
                                  Percent_Split= as.numeric())
  
for (CancerType in DepMapTypeList$Var1){
  SubsetType<- subset(Arm_Call_Scores_Info, OncotreeLineage == CancerType)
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

  DepMap.Split.PerType<- rbind(DepMap.Split.PerType, data.frame(OncotreeLineage.Subtype= CancerType, 
                                         Number.Split= Sum.Split, 
                                         Number.Whole = Sum.Whole, 
                                         Number.NotAneuploid = Sum.Eu, 
                                         Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}



# TCGA Per Tumor type analysis: 
TCGA_Aneu_Info<- merge(x=TCGA_Aneuploidy, y=TCGA_Sample, by.x="Sample", by.y="SAMPLE_ID")
# only look at OncotreeLineage subtypes with at least 10 samples
TCGATypeList<- data.frame(table(TCGA_Aneu_Info$CANCER_TYPE))
TCGATypeList<- subset(TCGATypeList, Freq >9)

# DepMap chromosome arm data
TCGA.Split.PerType<- data.frame(OncotreeLineage.Subtype= character(), 
                                  Number.Split = as.numeric(),
                                  Number.Whole =as.numeric(), 
                                  Number.NotAneuploid = as.numeric(), 
                                  Percent_Split= as.numeric())

for (CancerType in TCGATypeList$Var1){
  SubsetType<- subset(TCGA_Aneu_Info, CANCER_TYPE == CancerType)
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
  
  TCGA.Split.PerType<- rbind(TCGA.Split.PerType, data.frame(OncotreeLineage.Subtype= CancerType, 
                                                                Number.Split= Sum.Split, 
                                                                Number.Whole = Sum.Whole, 
                                                                Number.NotAneuploid = Sum.Eu, 
                                                                Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}



# MSK Per Tumor type analysis: 
MSK_Aneu_Info<- merge(x=MSK_Aneuploidy, y=MSK_Info, by.x="SAMPLE_ID", by.y="Sample ID")
# only look at OncotreeLineage subtypes with at least 10 samples
MSKTypeList<- data.frame(table(MSK_Aneu_Info$`Cancer Type`))
MSKTypeList<- subset(MSKTypeList, Freq >9)

# DepMap chromosome arm data
MSK.Split.PerType<- data.frame(OncotreeLineage.Subtype= character(), 
                                Number.Split = as.numeric(),
                                Number.Whole =as.numeric(), 
                                Number.NotAneuploid = as.numeric(), 
                                Percent_Split= as.numeric())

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
                                                            Percent_An_Split = (100*Sum.Split)/(Sum.Split+Sum.Whole) ))
}


#Plot percent arm separation per cancer

DepMap.Split.PerType<- DepMap.Split.PerType[order(DepMap.Split.PerType$Percent_An_Split),]
DepMap.Split.PerType$OncotreeLineage.Subtype<- factor(DepMap.Split.PerType$OncotreeLineage.Subtype, 
                                            levels= DepMap.Split.PerType$OncotreeLineage.Subtype)

ggplot(DepMap.Split.PerType, aes(x=OncotreeLineage.Subtype, y=Percent_An_Split))+
  geom_hline(yintercept=c(25,50,75,100))+
  geom_bar(stat="identity")+
  xlab("DepMap OncotreeLineage Sub-Type")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,100)+
  theme_classic()
# plot.ChrmSplit.DepMap.PerType2.pdf
# 7x4.5

#In DepMap, no cancer type has less than 50% two-sided chromosome arm separation



TCGA.Split.PerType<- TCGA.Split.PerType[order(TCGA.Split.PerType$Percent_An_Split),]
TCGA.Split.PerType$OncotreeLineage.Subtype<- factor(TCGA.Split.PerType$OncotreeLineage.Subtype, 
                                           levels= TCGA.Split.PerType$OncotreeLineage.Subtype)

ggplot(TCGA.Split.PerType, aes(x=OncotreeLineage.Subtype, y=Percent_An_Split))+
  geom_hline(yintercept=c(25,50,75,100))+
  geom_bar(stat="identity")+
  xlab("TCGA: Cancer Type")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,100)+
  theme_classic()
# plot.ChrmSplit.TCGA.PerType.pdf
# 7x4.5

#In TCGA, 15 cancer types have less than 50% chromosome arm separation
# Renal Non-Clear Cell Carcinoma only has 11% splittting. 
# Adrenocortical Carcinoma and Glioblastoma both have less than 25% arm separation


MSK.Split.PerType<- MSK.Split.PerType[order(MSK.Split.PerType$Percent_An_Split),]
MSK.Split.PerType$OncotreeLineage.Subtype<- factor(MSK.Split.PerType$OncotreeLineage.Subtype, 
                                              levels= MSK.Split.PerType$OncotreeLineage.Subtype)

ggplot(MSK.Split.PerType, aes(x=OncotreeLineage.Subtype, y=Percent_An_Split))+
  geom_hline(yintercept=c(25,50,75,100))+
  geom_bar(stat="identity")+
  xlab("MSK: Cancer Type")+
  ylab("Aneuploid chromosome arm arm separation (%)")+
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  ylim(0,100)+
  theme_classic()
# plot.ChrmSplit.MSK.PerType.pdf
# 7x4.5


# In MSK, 7 cancer types have less than 50% chromosome arm separation
# Appendiceal Cancer only has 36% arm separation. 
# Renal Cell Carcinoma and Renal Cell Carcinoma, Gastrointestinal Neuroendocrine Tumor and Seminoma cell tumors
# both have less than 42% arm separation 



       #### Chromosome arm separation: Percent p-q split and percent aneuploid per cancer type ######

# DepMap Per cancer Subtype analysis: 
Arm_Call_Scores_Info<- merge(x=Arm_Call_Scores, y=Cell_Info, by.x="X", by.y="ModelID")
# only look at OncotreeLineage subtypes with at least 10 samples
DepMapTypeList<- data.frame(table(Arm_Call_Scores_Info$OncotreeLineage))
DepMapTypeList<- subset(DepMapTypeList, Freq >9)

# DepMap chromosome arm data
DepMap.Split.PerType_2<- data.frame(OncotreeLineage.Subtype= character(), 
                                  Number.Split = as.numeric(),
                                  Number.Whole =as.numeric(), 
                                  Number.NotAneuploid = as.numeric(), 
                                  Number.Aneu.Telo = as.numeric(), 
                                  Number.Eu.Telo = as.numeric(), 
                                  Percent.aneuploid = as.numeric(), 
                                  Percent.An.Split= as.numeric())

for (CancerType in DepMapTypeList$Var1){
  SubsetType<- subset(Arm_Call_Scores_Info, OncotreeLineage == CancerType)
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
  
  OneArmPloidy<- c(SubsetType$X13q, SubsetType$X14q, SubsetType$X15q, SubsetType$X21q, SubsetType$X22q)
  
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11"))) 
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00"))) # euploid 2-armed chromosomes
  
  Sum.An.Telo<- length(which(OneArmPloidy %in% c("1", "-1"))) # all aneuploid telocentric chromosomes
  Sum.Eu.Telo<- length(which(OneArmPloidy %in% c("0"))) # all euploid including telocentric chromosomes
  
  DepMap.Split.PerType_2<- rbind(DepMap.Split.PerType_2, data.frame(OncotreeLineage.Subtype= CancerType, 
                                                                Number.Split = Sum.Split, 
                                                                Number.Whole = Sum.Whole, 
                                                                Number.NotAneuploid = Sum.Eu, 
                                                                Number.Aneu.Telo = Sum.An.Telo, 
                                                                Number.Eu.Telo = Sum.Eu.Telo, 
                                                                
                                                                Percent.aneuploid = 100*(Sum.Split+Sum.Whole+Sum.An.Telo)/(Sum.Split+Sum.Whole+Sum.An.Telo+Sum.Eu.Telo+Sum.Eu),
                                                                Percent.An.Split = 100*(Sum.Split)/(Sum.Split+Sum.Whole) ))
}
cor.test(DepMap.Split.PerType_2$Percent.aneuploid, DepMap.Split.PerType_2$Percent.An.Split)
# p= 0.06612, cor= -0.4083199



# TCGA Per Tumor type analysis: 
TCGA_Aneu_Info<- merge(x=TCGA_Aneuploidy, y=TCGA_Sample, by.x="Sample", by.y="SAMPLE_ID")
# only look at OncotreeLineage subtypes with at least 10 samples
TCGATypeList<- data.frame(table(TCGA_Aneu_Info$CANCER_TYPE))
TCGATypeList<- subset(TCGATypeList, Freq >9)

# TCGA chromosome arm data
TCGA.Split.PerType_2<- data.frame(OncotreeLineage.Subtype= character(), 
                                Number.Split = as.numeric(),
                                Number.Whole =as.numeric(), 
                                Number.NotAneuploid = as.numeric(), 
                                Number.Aneu.Telo = as.numeric(), 
                                Number.Eu.Telo = as.numeric(), 
                                Percent.aneuploid = as.numeric(), 
                                Percent.An.Split= as.numeric())

for (CancerType in TCGATypeList$Var1){
  SubsetType<- subset(TCGA_Aneu_Info, CANCER_TYPE == CancerType)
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
  
  OneArmPloidy<- c(SubsetType$X13q, SubsetType$X14q, SubsetType$X15q, SubsetType$X21q, SubsetType$X22q)
  
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  
  Sum.An.Telo<- length(which(OneArmPloidy %in% c("1", "-1"))) # all aneuploid telocentric chromosomes
  Sum.Eu.Telo<- length(which(OneArmPloidy %in% c("0"))) # all euploid including telocentric chromosomes
  
  TCGA.Split.PerType_2<- rbind(TCGA.Split.PerType_2, data.frame(OncotreeLineage.Subtype= CancerType, 
                                                            Number.Split= Sum.Split, 
                                                            Number.Whole = Sum.Whole, 
                                                            Number.NotAneuploid = Sum.Eu, 
                                                            
                                                            Number.Aneu.Telo = Sum.An.Telo, 
                                                            Number.Eu.Telo = Sum.Eu.Telo, 
                                                            
                                                            Percent.aneuploid = 100*(Sum.Split+Sum.Whole+Sum.An.Telo)/(Sum.Split+Sum.Whole+Sum.An.Telo+Sum.Eu.Telo+Sum.Eu),
                                                            Percent.An.Split = 100*(Sum.Split)/(Sum.Split+Sum.Whole) ))
}


# MSK Per Tumor type analysis: 
MSK_Aneu_Info<- merge(x=MSK_Aneuploidy, y=MSK_Info, by.x="SAMPLE_ID", by.y="Sample ID")
# only look at OncotreeLineage subtypes with at least 10 samples
MSKTypeList<- data.frame(table(MSK_Aneu_Info$`Cancer Type`))
MSKTypeList<- subset(MSKTypeList, Freq >9)

# MSK chromosome arm data
MSK.Split.PerType_2<- data.frame(OncotreeLineage.Subtype= character(), 
                                 Number.Split = as.numeric(),
                                 Number.Whole =as.numeric(), 
                                 Number.NotAneuploid = as.numeric(), 
                                 Number.Aneu.Telo = as.numeric(), 
                                 Number.Eu.Telo = as.numeric(), 
                                 Percent.aneuploid = as.numeric(), 
                                 Percent.An.Split= as.numeric())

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
  
  
  OneArmPloidy<- c(SubsetType$X13q, SubsetType$X14q, SubsetType$X15q, SubsetType$X21q, SubsetType$X22q)
  
  Sum.Split<- length(which(TwoArmChrmPloidy %in% c("-10", "10", "-11", "0-1", "01", "1-1")))
  Sum.Whole<- length(which(TwoArmChrmPloidy %in% c("-1-1", "11")))
  Sum.Eu<- length(which(TwoArmChrmPloidy %in% c("00")))
  
  
  Sum.An.Telo<- length(which(OneArmPloidy %in% c("1", "-1"))) # all aneuploid telocentric chromosomes
  Sum.Eu.Telo<- length(which(OneArmPloidy %in% c("0"))) # all euploid including telocentric chromosomes
  
  
  MSK.Split.PerType_2<- rbind(MSK.Split.PerType_2, data.frame(OncotreeLineage.Subtype= CancerType, 
                                                              Number.Split= Sum.Split, 
                                                              Number.Whole = Sum.Whole, 
                                                              Number.NotAneuploid = Sum.Eu, 
                                                              
                                                              Number.Aneu.Telo = Sum.An.Telo, 
                                                              Number.Eu.Telo = Sum.Eu.Telo, 
                                                              
                                                              Percent.aneuploid = 100*(Sum.Split+Sum.Whole+Sum.An.Telo)/(Sum.Split+Sum.Whole+Sum.An.Telo+Sum.Eu.Telo+Sum.Eu),
                                                              Percent.An.Split = 100*(Sum.Split)/(Sum.Split+Sum.Whole) ))
}


# correlation between aneuploidy and percent splitting? 
# No
cor.test(DepMap.Split.PerType_2$Percent.aneuploid, DepMap.Split.PerType_2$Percent.An.Split)
# p= 0.06612, cor= -0.4083199

cor.test(TCGA.Split.PerType_2$Percent.aneuploid, TCGA.Split.PerType_2$Percent.An.Split)
# p= 0.7555, cor= -0.05931877

cor.test(MSK.Split.PerType_2$Percent.aneuploid, MSK.Split.PerType_2$Percent.An.Split)
# p= 0.1165, cor= 0.3092905


# Percent aneuploidy does not correlate with Percent chromosome splitting
# Plot
ggplot(DepMap.Split.PerType_2, aes(x= Percent.aneuploid, Percent.An.Split))+
  geom_point()+
  geom_text(aes(label=as.character(OncotreeLineage.Subtype)), hjust=0,vjust=0)+
  theme_classic()
#plot.totalaneu.splitchrm_DepMap_withlabel.pdf
ggplot(TCGA.Split.PerType_2, aes(x= Percent.aneuploid, Percent.An.Split))+
  geom_point()+
  geom_text(aes(label=as.character(OncotreeLineage.Subtype)), hjust=0,vjust=0)+
  theme_classic()
# plot.totalaneu.splitchrm_TCGA_withLabel.pdf
ggplot(MSK.Split.PerType_2, aes(x= Percent.aneuploid, Percent.An.Split))+
  geom_point()+
  geom_text(aes(label=as.character(OncotreeLineage.Subtype)), hjust=0,vjust=0)+
  theme_classic()
# plot.totalaneu.splitchrm_MSK_withlabel.pdf





#### Calculate gene mutation effect on p-q splitting ######
# Are certain mutations more common in cells with lots of chromosome arm separation? 
# looking only at genes that have at least 50 cells with gene mutations. 
# looking at each dataset. 

# Conclusions: 
# TP53 is strongly correlated with chromosome arm separation. 
# PTEN tends to be mutated in cells with less chromosome arm separation
# BRAF, APC also have less arm separation

            ### DepMap Mutation t.test Chrm arm separation ####
# step 1: give each cell line two chromosome split scores: 
# Number of split chromosomes
# Percent of aneuploid chromosomes that are split. 
# Of two armed chromosomes that have are least one aneuploid arm. 

Arm_Call_Scores

# DepMap chromosome arm data
MergeChrmDepMap2<- data.frame(
  Cell = Arm_Call_Scores$X,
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
  Chrm19 = paste0(Arm_Call_Scores$X19p, Arm_Call_Scores$X19q),
  Chrm20 = paste0(Arm_Call_Scores$X20p, Arm_Call_Scores$X20q)
)

Split_PerCell_DepMap<- data.frame(Cell = character(), 
                                  Split = numeric(), 
                                  Whole = numeric(), 
                                  NotAneuploid = numeric())

for( i in 1:length(MergeChrmDepMap2$Cell)){
  Sample<- MergeChrmDepMap2[i,2:18] 
  Split_PerCell_DepMap<- rbind(Split_PerCell_DepMap, 
                               data.frame(Cell = MergeChrmDepMap2$Cell[i], 
                                          Split = length(which(Sample %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
                                          Whole = length(which(Sample %in% c("-1-1", "11"))), 
                                          NotAneuploid = length(which(Sample %in% c("00")))   ))
  
}

#Not add Split Score: #Split/#aneuploid
Split_PerCell_DepMap$SplitScore <- 0 
for (w in 1:length(Split_PerCell_DepMap$Cell)){
  if(Split_PerCell_DepMap$Split[w] + Split_PerCell_DepMap$Whole[w] >0){
    Split_PerCell_DepMap$SplitScore[w]<- Split_PerCell_DepMap$Split[w]/ (Split_PerCell_DepMap$Split[w] +Split_PerCell_DepMap$Whole[w])
  }
}
write.csv(Split_PerCell_DepMap, "SplitScore_PerCell_DepMap.csv")


# Get list of mutations with >50 cells
# and list of cells with these muttions

ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

Remove_SilentMut_Mutations<- subset(CCLE_Mutations, ! Variant_Classification %in% ignoreMutations)
Mutation.Count<- melt(table(Remove_SilentMut_Mutations$Hugo_Symbol))
CommonMutations<- subset(Mutation.Count, value>50)$Var1

CCLE_Mutations_subset<-subset(CCLE_Mutations, Hugo_Symbol %in% CommonMutations) # Mutations with at least 50 cells
CCLE_Mutations_subset<- subset(CCLE_Mutations_subset, ! Variant_Classification %in% ignoreMutations) # damaging mutations
CCLE_Mutations_subset<- subset(CCLE_Mutations_subset, DepMap_ID %in% Split_PerCell_DepMap$Cell) # for cells with chromosome info


# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_DepMap<- data.frame(Mutation = character(), 
                                   Mean_Split_Mutant = numeric(), 
                                   Mean_split_WT = numeric(),
                                   Difference = numeric(), 
                                   p.value = numeric() ) 

for (i in 1:length(CommonMutations)){ 
  CellsWithMut<- subset(CCLE_Mutations_subset, Hugo_Symbol == CommonMutations[i])
  Split.Mut<- subset(Split_PerCell_DepMap, Cell %in% CellsWithMut$DepMap_ID)
  Split.WT <- subset(Split_PerCell_DepMap, ! Cell %in% CellsWithMut$DepMap_ID)
  Splittest<- t.test(Split.WT$SplitScore, Split.Mut$SplitScore)
  
  Mut_SplitScore_DepMap<- rbind(Mut_SplitScore_DepMap, data.frame(Mutation = CommonMutations[i], 
                                                                  Mean_Split_Mutant = mean(Split.Mut$SplitScore),
                                                                  Mean_split_WT = mean(Split.WT$SplitScore),
                                                                  Difference = mean(Split.Mut$SplitScore) - mean(Split.WT$SplitScore), # >0 means mutants have more arm separation
                                                                  p.value = Splittest$p.value
  ))
}

#write.csv(Mut_SplitScore_DepMap, "DepMap.Difference.pvalue.mutationsOnarm separationScore.csv")
Mut_SplitScore_DepMap<- read_csv("DepMap.Difference.pvalue.mutationsOnarm separationScore.csv")

# DepMap had 5603 genes with at least 50 cells that had a mutation. 
Mut_SplitScore_DepMap$p_bonferroni<- Mut_SplitScore_DepMap$p.value*5603
Mut_SplitScore_DepMap<- Mut_SplitScore_DepMap[order(Mut_SplitScore_DepMap$p.value),]

# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_DepMap, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_DepMap, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in percent arm separation (DepMap)\n<- WT has more arm separation | Mutants have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_DepMap.pdf 
# 4x4

subset(Mut_SplitScore_DepMap, p_bonferroni< 0.05)

subset(Mut_SplitScore_DepMap, p.value< 0.05 & Difference < -0.1)
# TP53

# trending more in low-arm separation cells: PTEN


                ### DepMap TP53WT Mutation t.test Chrm arm separation ####

Split_PerCell_DepMap<- read.csv("SplitScore_PerCell_DepMap.csv")


ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

# Now find only cells with TP53 WT
Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID
Cell_Lines_TP53WT<- unique(CRISPR_Gene_Effect$DepMap_ID[!CRISPR_Gene_Effect$DepMap_ID %in% Cell_Lines_TP53Mut])


Remove_SilentMut_Mutations<- subset(CCLE_Mutations, ! Variant_Classification %in% ignoreMutations)
Remove_SilentMut_Mutations<- subset(Remove_SilentMut_Mutations,DepMap_ID  %in% Cell_Lines_TP53WT) ### Only TP53WT cells
Mutation.Count<- melt(table(Remove_SilentMut_Mutations$Hugo_Symbol))
CommonMutations<- subset(Mutation.Count, value>50)$Var1


CCLE_Mutations_subset_TP53WT<-subset(CCLE_Mutations, Hugo_Symbol %in% CommonMutations) # Mutations with at least 50 cells
CCLE_Mutations_subset_TP53WT<- subset(CCLE_Mutations_subset_TP53WT, DepMap_ID %in% Cell_Lines_TP53WT)
CCLE_Mutations_subset_TP53WT<- subset(CCLE_Mutations_subset_TP53WT, ! Variant_Classification %in% ignoreMutations) # damaging mutations
CCLE_Mutations_subset_TP53WT<- subset(CCLE_Mutations_subset_TP53WT, DepMap_ID %in% Split_PerCell_DepMap$Cell) # for cells with chromosome info
Split_PerCell_DepMap_Tp53WT<- subset(Split_PerCell_DepMap,  Cell %in% Cell_Lines_TP53WT)


# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_DepMap_TP53WT<- data.frame(Mutation = character(), 
                                   Mean_Split_Mutant = numeric(), 
                                   Mean_split_WT = numeric(),
                                   Difference = numeric(), 
                                   p.value = numeric() ) 

for (i in 1:length(CommonMutations)){ 
  CellsWithMut<- subset(CCLE_Mutations_subset_TP53WT, Hugo_Symbol == CommonMutations[i])
  Split.Mut<- subset(Split_PerCell_DepMap_Tp53WT, Cell %in% CellsWithMut$DepMap_ID)
  Split.WT <- subset(Split_PerCell_DepMap_Tp53WT, ! Cell %in% CellsWithMut$DepMap_ID)
  Splittest<- t.test(Split.WT$SplitScore, Split.Mut$SplitScore)
  
  Mut_SplitScore_DepMap_TP53WT<- rbind(Mut_SplitScore_DepMap_TP53WT, data.frame(Mutation = CommonMutations[i], 
                                                                  Mean_Split_Mutant = mean(Split.Mut$SplitScore),
                                                                  Mean_split_WT = mean(Split.WT$SplitScore),
                                                                  Difference = mean(Split.Mut$SplitScore) - mean(Split.WT$SplitScore), # >0 means mutants have more arm separation
                                                                  p.value = Splittest$p.value
  ))
}

#write.csv(Mut_SplitScore_DepMap_TP53WT, "DepMap.TP53WT.Difference.pvalue.mutationsOnarm separationScore.csv")
Mut_SplitScore_DepMap_TP53WT<- read_csv("DepMap.TP53WT.Difference.pvalue.mutationsOnarm separationScore.csv")

# DepMap had 5603 genes with at least 50 cells that had a mutation. 
Mut_SplitScore_DepMap_TP53WT$p_bonferroni<- Mut_SplitScore_DepMap_TP53WT$p.value*length(Mut_SplitScore_DepMap_TP53WT$p.value)
Mut_SplitScore_DepMap_TP53WT<- Mut_SplitScore_DepMap_TP53WT[order(Mut_SplitScore_DepMap_TP53WT$p.value),]

# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_DepMap_TP53WT, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_DepMap_TP53WT, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in percent arm separation (DepMap)\n<- WT has more arm separation | Mutants have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_DepMap_TP53WTonly.pdf 
# 4x4

subset(Mut_SplitScore_DepMap_TP53WT, p_bonferroni< 0.05)

subset(Mut_SplitScore_DepMap_TP53WT, p.value< 0.05 & Difference < -0.1)
# In TP53 WT cells only, we analyse 122 genes, none are significant. 



                ### DepMap TP53Mut Mutation t.test Chrm arm separation ####

Split_PerCell_DepMap<- read.csv("SplitScore_PerCell_DepMap.csv")


ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

# Now find only cells with TP53 WT
Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$DepMap_ID
Cell_Lines_TP53WT<- unique(CRISPR_Gene_Effect$DepMap_ID[!CRISPR_Gene_Effect$DepMap_ID %in% Cell_Lines_TP53Mut])


Remove_SilentMut_Mutations<- subset(CCLE_Mutations, ! Variant_Classification %in% ignoreMutations)
Remove_SilentMut_Mutations<- subset(Remove_SilentMut_Mutations, DepMap_ID  %in% Cell_Lines_TP53Mut) ### Only TP53Mut cells
Mutation.Count<- melt(table(Remove_SilentMut_Mutations$Hugo_Symbol))
CommonMutations<- subset(Mutation.Count, value>50)$Var1
CommonMutations<- CommonMutations[CommonMutations != "TP53"] 

CCLE_Mutations_subset_TP53Mut<-subset(CCLE_Mutations, Hugo_Symbol %in% CommonMutations) # Mutations with at least 50 cells
CCLE_Mutations_subset_TP53Mut<- subset(CCLE_Mutations_subset_TP53Mut, DepMap_ID %in% Cell_Lines_TP53Mut)
CCLE_Mutations_subset_TP53Mut<- subset(CCLE_Mutations_subset_TP53Mut, ! Variant_Classification %in% ignoreMutations) # damaging mutations
CCLE_Mutations_subset_TP53Mut<- subset(CCLE_Mutations_subset_TP53Mut, DepMap_ID %in% Split_PerCell_DepMap$Cell) # for cells with chromosome info

Split_PerCell_DepMap_Tp53Mut<- subset(Split_PerCell_DepMap,  Cell %in% Cell_Lines_TP53Mut)

# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_DepMap_TP53Mut<- data.frame(Mutation = character(), 
                                          Mean_Split_Mutant = numeric(), 
                                          Mean_split_WT = numeric(),
                                          Difference = numeric(), 
                                          p.value = numeric() ) 

for (i in 1:length(CommonMutations)){ 
  CellsWithMut<- subset(CCLE_Mutations_subset_TP53Mut, Hugo_Symbol == CommonMutations[i])
  Split.Mut<- subset(Split_PerCell_DepMap_Tp53Mut, Cell %in% CellsWithMut$DepMap_ID)
  Split.WT <- subset(Split_PerCell_DepMap_Tp53Mut, ! Cell %in% CellsWithMut$DepMap_ID)
  Splittest<- t.test(Split.WT$SplitScore, Split.Mut$SplitScore)
  
  Mut_SplitScore_DepMap_TP53Mut<- rbind(Mut_SplitScore_DepMap_TP53Mut, data.frame(Mutation = CommonMutations[i], 
                                                                                Mean_Split_Mutant = mean(Split.Mut$SplitScore),
                                                                                Mean_split_WT = mean(Split.WT$SplitScore),
                                                                                Difference = mean(Split.Mut$SplitScore) - mean(Split.WT$SplitScore), # >0 means mutants have more arm separation
                                                                                p.value = Splittest$p.value
  ))
}

#write.csv(Mut_SplitScore_DepMap_TP53Mut, "DepMap.TP53Mut.Difference.pvalue.mutationsOnarm separationScore.csv")
#Mut_SplitScore_DepMap_TP53Mut<- read_csv("DepMap.TP53Mut.Difference.pvalue.mutationsOnarm separationScore.csv")

# DepMap had 5603 genes with at least 50 cells that had a mutation. 
Mut_SplitScore_DepMap_TP53Mut$p_bonferroni<- Mut_SplitScore_DepMap_TP53Mut$p.value*length(Mut_SplitScore_DepMap_TP53Mut$p.value)
Mut_SplitScore_DepMap_TP53Mut<- Mut_SplitScore_DepMap_TP53Mut[order(Mut_SplitScore_DepMap_TP53Mut$p.value),]

# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_DepMap_TP53Mut, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_DepMap_TP53Mut, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in percent arm separation (DepMap)\n<- WT has more arm separation | Mutants have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_DepMap_TP53Mutonly.pdf 
# 4x4

subset(Mut_SplitScore_DepMap_TP53Mut, p_bonferroni< 0.05)
# PTEN mutants are more common in cells without split chromosomes. 

#       Mutation Mean_Split_Mutant Mean_split_WT Difference     p.value    p_bonferroni
#2138     PTEN         0.4865828     0.6527419  -0.166159     8.46927e-07  0.002576352
 



            ### TCGA   Mutation t.test Chrm arm separation ####
# step 1: give each cell line two chromosome split scores: 
# Number of split chromosomes
# Percent of aneuploid chromosomes that are split. 
# Of two armed chromosomes that have are least one aneuploid arm. 

# TCGA chromosome arm data
MergeChrmTCGA2<- data.frame(
  Sample = TCGA_Aneuploidy$Sample, 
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
  Chrm19 = paste0(TCGA_Aneuploidy$X19p, TCGA_Aneuploidy$X19q),
  Chrm20 = paste0(TCGA_Aneuploidy$X20p, TCGA_Aneuploidy$X20q)
)


Split_PerCell_TCGA<- data.frame(Sample = character(), 
                                Split = numeric(), 
                                Whole = numeric(), 
                                NotAneuploid = numeric())

for( i in 1:length(MergeChrmTCGA2$Sample)){
  Data<- MergeChrmTCGA2[i,2:18] 
  Split_PerCell_TCGA<- rbind(Split_PerCell_TCGA, 
                             data.frame(Sample = MergeChrmTCGA2$Sample[i], 
                                        Split = length(which(Data %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
                                        Whole = length(which(Data %in% c("-1-1", "11"))), 
                                        NotAneuploid = length(which(Data %in% c("00")))   ))
  
}

#Not add Split Score: #Split/#aneuploid
Split_PerCell_TCGA$SplitScore <- 0 
for (w in 1:length(Split_PerCell_TCGA$Sample)){
  if(Split_PerCell_TCGA$Split[w] + Split_PerCell_TCGA$Whole[w] >0){
    Split_PerCell_TCGA$SplitScore[w]<- Split_PerCell_TCGA$Split[w]/ (Split_PerCell_TCGA$Split[w] +Split_PerCell_TCGA$Whole[w])
  }
}
write.csv(Split_PerCell_TCGA, "SplitScore_PerCell_TCGA.csv")


# Get list of mutations with >50 cells
# and list of cells with these muttions

ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

Remove_SilentMut_Mutations_TCGA<- subset(TCGA_Mutation, ! Variant_Classification %in% ignoreMutations)
Mutation.Count_TCGA<- melt(table(Remove_SilentMut_Mutations_TCGA$Hugo_Symbol))
CommonMutations_TCGA<- subset(Mutation.Count_TCGA, value>50)$Var1  #13,471 in TCGA data

TCGA_Mutations_subset<- subset(TCGA_Mutation, Hugo_Symbol %in% CommonMutations_TCGA) # Mutations with at least 50 cells
TCGA_Mutations_subset<- subset(TCGA_Mutations_subset, ! Variant_Classification %in% ignoreMutations) # damaging mutations
TCGA_Mutations_subset<- subset(TCGA_Mutations_subset, Tumor_Sample_Barcode %in% Split_PerCell_TCGA$Sample) # for cells with chromosome info
# TCGA has9676 tumors with aneuploidy info

# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_TCGA<- data.frame(Mutation = character(), 
                                 Mean_Split_Mutant = numeric(), 
                                 Mean_split_WT = numeric(),
                                 Difference = numeric(), 
                                 p.value = numeric() ) 

for (i in 9730:length(CommonMutations_TCGA)){ 
  CellsWithMut<- subset(TCGA_Mutations_subset, Hugo_Symbol == CommonMutations_TCGA[i])
  Split.Mut<- subset(Split_PerCell_TCGA, Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Split.WT <- subset(Split_PerCell_TCGA, ! Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Splittest<- t.test(Split.WT, Split.Mut)
  
  Mutx<- mean(Split.Mut)
  WTx <- mean(Split.WT)
  
  Mut_SplitScore_TCGA<- rbind(Mut_SplitScore_TCGA, data.frame(Mutation = CommonMutations_TCGA[i], 
                                                              Mean_Split_Mutant = Mutx,
                                                              Mean_split_WT = WTx,
                                                              Difference = Mutx - WTx, # >0 means mutants have more arm separation
                                                              p.value = Splittest$p.value
  ))
} # This takes a while to run! 


#write.csv(Mut_SplitScore_TCGA, "TCGA.Difference.pvalue.mutationsOnarm separationScore.csv")
Mut_SplitScore_TCGA<- read_csv("TCGA.Difference.pvalue.mutationsOnarm separationScore.csv")



# number of genes tested: 13,471
Mut_SplitScore_TCGA$p_bonferroni<- Mut_SplitScore_TCGA$p.value*13471

Mut_SplitScore_TCGA<- Mut_SplitScore_TCGA[order(Mut_SplitScore_TCGA$p.value),]

# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_TCGA, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_TCGA, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in Percent arm separation (TCGA)\n<- WT has more arm separation | Mutants have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_TCGA.pdf 
# 4x4


subset(Mut_SplitScore_TCGA, p_bonferroni < 0.05 & Difference > 0.1)
# TP53, CDKN2A and IDH1 are occur in cells with more chromosome arm separation. 
# TTN significant, but biggest gene in genome. and difference only 0.5


subset(Mut_SplitScore_TCGA, p_bonferroni < 0.01 & Difference < -0.1)$Mutation
#[1] "BRAF"     "PTEN"     "ACVR2A"   "EGFR"     "TOP2B"    "ANKS6"    "TTC28"    "GALNT11"  "KMT2B"    "CAPN5"    "SCAF8"    "KIAA1239"
#[13] "CCDC168"  "ACVR2B"   "ANKRD18A" "KIF11"    "ZXDA"     "KIAA0825" "JMY"      "TBC1D9B"  "TCF7L2"   "SNX18"    "ABCC4"    "SNX9"    
#[25] "FAM98B"   "RBM20"    "PPA2"     "APPL1"    "ZBED1"    "ZNF709"   "LRRC9"    "PPP1R12C" "UVSSA"    "BMPR2"    "CAMTA2"   "WDFY4"   
#[37] "LZTS2"    "CHD3"     "ENTPD4"   "BRF1"     "NUGGC"    "NRIP1"    "PSAT1"    "DENND5A"  "THNSL1"   "ABTB2"    "ADGB"     "OLFML3"  
#[49] "USP25"    "CTSC"     "ELFN1"    "BRD1"     "REPS1"    "PRR14L"   "TEX30"    "UNC80"    "USP24"    "SLC25A37" "GALNT9"   "C16orf59"
#[61] "KLF3"     "SPAG5"    "ZNF354B"  "SUDS3"    "GRID2IP"  "ELMSAN1"  "PCDHB17"  "GPATCH8"  "ADAM32"   "TAS1R1"   "RPL22"    "L1TD1"   
#[73] "SIN3A"    "EGR2"     "TCP1"     "BTBD7"    "POLI"     "PITPNM3"  "DDX10"    "ATP4A"    "ZNF442"   "SCAF11"   "CHD8"     "CENPC"   
#[85] "NTAN1"    "CTIF"     "LRRD1"    "CCAR2"    "HELZ2"    "CTNND1"   "EPS8L1"   "CCDC64"   "VWA5B2"   "MSH6"     "UGT8"     "CD58"    
#[97] "GTF3C5"   "TMEM232"  "IGSF9"    "GEMIN8"   "FAM9A"    "PSMC4"    "KCTD18"   "ZDHHC8"   "SLC44A1"  "TOM1L2"   "FCHO2"    "CAND2"   
#[109] "EHD2"     "U2AF2"    "KIF13B"   "AGK"      "RRBP1"    "ATCAY"    "VPS9D1"   "FILIP1"   "ZMYM5" 


# BRAF and PTEN are present in samples that have much less chromosome arm separation
# ACVR2A and APC also a hit
# BRAF biggest hit for least chromosome arm separation. 



                ### TCGA  TP53 WT  Mutation t.test Chrm arm separation ####
# get: Split_PerCell_TCGA from above
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")
Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53"& !(Variant_Classification %in% ignoreMutations))$DepMap_ID #1267
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- setdiff(TCGA_Sample$SAMPLE_ID, TCGA_TP53Mut) # all in list, remove from list


Remove_SilentMut_Mutations_TCGA<- subset(TCGA_Mutation, ! Variant_Classification %in% ignoreMutations)
Remove_SilentMut_Mutations_TCGA<- subset(Remove_SilentMut_Mutations_TCGA, Tumor_Sample_Barcode %in% TCGA_TP53WT)
Mutation.Count_TCGA<- melt(table(Remove_SilentMut_Mutations_TCGA$Hugo_Symbol))
CommonMutations_TCGA<- subset(Mutation.Count_TCGA, value>50)$Var1  #13,471 in TCGA data

TCGA_Mutations_subset<- subset(TCGA_Mutation, Hugo_Symbol %in% CommonMutations_TCGA) # Mutations with at least 50 cells
TCGA_Mutations_subset<- subset(TCGA_Mutations_subset, !(Variant_Classification %in% ignoreMutations) ) # damaging mutations

Split_PerCell_TCGA_TP53WT<- subset(Split_PerCell_TCGA, Sample %in% TCGA_TP53WT)
TCGA_Mutations_subset<- subset(TCGA_Mutations_subset, Tumor_Sample_Barcode %in% Split_PerCell_TCGA_TP53WT$Sample) # for cells with chromosome info




# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_TCGA_TP53WT<- data.frame(Mutation = character(), 
                                 Mean_Split_Mutant = numeric(), 
                                 Mean_split_WT = numeric(),
                                 Difference = numeric(), 
                                 p.value = numeric() ) 

for (i in 1:length(CommonMutations_TCGA)){ ### Ongoing! 
  CellsWithMut<- subset(TCGA_Mutations_subset, Hugo_Symbol == CommonMutations_TCGA[i])
  Split.Mut<- subset(Split_PerCell_TCGA_TP53WT, Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Split.WT <- subset(Split_PerCell_TCGA_TP53WT, ! Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Splittest<- t.test(Split.WT, Split.Mut)
  
  Mutx<- mean(Split.Mut)
  WTx <- mean(Split.WT)
  
  Mut_SplitScore_TCGA_TP53WT<- rbind(Mut_SplitScore_TCGA_TP53WT, data.frame(Mutation = CommonMutations_TCGA[i], 
                                                              Mean_Split_Mutant = Mutx,
                                                              Mean_split_WT = WTx,
                                                              Difference = Mutx - WTx, # >0 means mutants have more arm separation
                                                              p.value = Splittest$p.value
  ))
} # This takes a while to run!!! 


# i= 7838


write.csv(Mut_SplitScore_TCGA_TP53WT, "TCGA.TP53WT.Difference.pvalue.mutationsOnarm separationScore.csv")
# Mut_SplitScore_TCGA_TP53WT<- read_csv("TCGA.TP53WT.Difference.pvalue.mutationsOnarm separationScore.csv")




# number of genes tested: 
Mut_SplitScore_TCGA_TP53WT$p_bonferroni<- Mut_SplitScore_TCGA_TP53WT$p.value*length(Mut_SplitScore_TCGA_TP53WT$p.value)

Mut_SplitScore_TCGA_TP53WT<- Mut_SplitScore_TCGA_TP53WT[order(Mut_SplitScore_TCGA_TP53WT$p.value),]

# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_TCGA_TP53WT, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_TCGA_TP53WT, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in Percent arm separation (TCGA)\n<- WT has more arm separation | Mutants have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.TCGA_GeneMoreChrmarm separation_TP53WT.pdf 
# 4x4


subset(Mut_SplitScore_TCGA_TP53WT, p_bonferroni < 0.05 & Difference > 0.1) 
# IDH1   GATA3

subset(Mut_SplitScore_TCGA_TP53WT, p_bonferroni < 0.005 & Difference < -0.1)$Mutation
#  BRAF    PTEN    SUV39H1 LZTS2   HTR3B   SOX9    ACVR2A  ZXDA    LRRC9   CD58    EHD2   

subset(Mut_SplitScore_TCGA_TP53WT, Mutation == "CDKN2A") #NS




                ### TCGA  TP53 Mut  Mutation t.test Chrm arm separation ####
# get: Split_PerCell_TCGA from above
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")
Cell_Lines_TP53Mut<- subset(CCLE_Mutations, Hugo_Symbol == "TP53"& !(Variant_Classification %in% ignoreMutations))$DepMap_ID #1267
TCGA_TP53Mut<- subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode
TCGA_TP53WT<- unique(TCGA_Mutation$Tumor_Sample_Barcode[!TCGA_Mutation$Tumor_Sample_Barcode %in% Cell_Lines_TP53Mut])


Remove_SilentMut_Mutations_TCGA<- subset(TCGA_Mutation, ! Variant_Classification %in% ignoreMutations)
Remove_SilentMut_Mutations_TCGA<- subset(Remove_SilentMut_Mutations_TCGA, Tumor_Sample_Barcode %in% TCGA_TP53Mut)
Mutation.Count_TCGA<- melt(table(Remove_SilentMut_Mutations_TCGA$Hugo_Symbol))
CommonMutations_TCGA<- subset(Mutation.Count_TCGA, value>50)$Var1  #13,471 in TCGA data

TCGA_Mutations_subset<- subset(TCGA_Mutation, Hugo_Symbol %in% CommonMutations_TCGA) # Mutations with at least 50 cells
TCGA_Mutations_subset<- subset(TCGA_Mutations_subset, ! Variant_Classification %in% ignoreMutations) # damaging mutations
TCGA_Mutations_subset<- subset(TCGA_Mutations_subset, Tumor_Sample_Barcode %in% Split_PerCell_TCGA$Sample) # for cells with chromosome info

Split_PerCell_TCGA_TP53Mut<- subset(Split_PerCell_TCGA, Sample %in% TCGA_TP53Mut) # samples = 3720


# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_TCGA_TP53Mut<- data.frame(Mutation = character(), 
                                        Mean_Split_Mutant = numeric(), 
                                        Mean_split_WT = numeric(),
                                        Difference = numeric(), 
                                        p.value = numeric() ) 

for (i in 6089:length(CommonMutations_TCGA)){ ### Ongoing! 
  CellsWithMut<- subset(TCGA_Mutations_subset, Hugo_Symbol == CommonMutations_TCGA[i])
  Split.Mut<- subset(Split_PerCell_TCGA_TP53Mut, Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Split.WT <- subset(Split_PerCell_TCGA_TP53Mut, ! Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Splittest<- t.test(Split.WT, Split.Mut)
  
  Mutx<- mean(Split.Mut)
  WTx <- mean(Split.WT)
  
  Mut_SplitScore_TCGA_TP53Mut<- rbind(Mut_SplitScore_TCGA_TP53Mut, data.frame(Mutation = CommonMutations_TCGA[i], 
                                                                            Mean_Split_Mutant = Mutx,
                                                                            Mean_split_WT = WTx,
                                                                            Difference = Mutx - WTx, # >0 means mutants have more arm separation
                                                                            p.value = Splittest$p.value
  ))
} # This takes a while to run!!! 

# i=
#Mut_SplitScore_TCGA_TP53Mut_part1<- Mut_SplitScore_TCGA_TP53Mut

write.csv(Mut_SplitScore_TCGA_TP53Mut, "TCGA.TP53Mut.Difference.pvalue.mutationsOnarm separationScore.csv")
# Mut_SplitScore_TCGA_TP53Mut<- read_csv("TCGA.TP53Mut.Difference.pvalue.mutationsOnarm separationScore.csv")

#6088 = TP53


# number of genes tested: 
Mut_SplitScore_TCGA_TP53Mut$p_bonferroni<- Mut_SplitScore_TCGA_TP53Mut$p.value*length(Mut_SplitScore_TCGA_TP53Mut$p.value)

Mut_SplitScore_TCGA_TP53Mut<- Mut_SplitScore_TCGA_TP53Mut[order(Mut_SplitScore_TCGA_TP53Mut$p.value),]

# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_TCGA_TP53Mut, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_TCGA_TP53Mut, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in Percent arm separation: TP53 Mut only (TCGA)\n<- WT has more arm separation | Mutants have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.TCGA_GeneMoreChrmarm separation_TP53Mut.pdf 
# 4x4


subset(Mut_SplitScore_TCGA_TP53Mut, p_bonferroni < 0.05 & Difference > 0.1) 
# None
# CDKN2A is trending to more arm separation, NS

subset(Mut_SplitScore_TCGA_TP53Mut, p_bonferroni < 0.05 & Difference < -0.1)$Mutation
#  APC       is top hit
# DHX30     TAS1R1    PTEN      ABCC4     ACVR2A    FAM179A   UVSSA     CPT1C     PCDHB17   TENM2     MAP3K1    DNAH2    
#[14] TTC28     EGFR      USP24     SERPINB10 DOCK3     URB1      ZNF709    PIK3R1    ZZEF1     ZBED1     CUX1      MSH6      DDX10    
#[27] TOP2B     RALGAPA2  ANKS6     ZCCHC2    COL7A1    KMT2B     KIF7      NUGGC     UGT2B15   ATP8B1    CYP4V2    PKDREJ    CAPN5    
#[40] EPB41     DAB2      VWDE      ZNFX1    

# APC most significant by far. but only in TP53 Mutant cells.  
# PTEN and ACVR2A significant for less arm separation in both TP53 WT and mutant groups. 


subset(Mut_SplitScore_TCGA_TP53Mut, Mutation == "CDKN2A") #NS
subset(Mut_SplitScore_TCGA_TP53Mut, Mutation == "IDH1") #NS



            ### MSK    Mutation t.test Chrm arm separation#### 
# step 1: give each cell line two chromosome split scores: 
# Number of split chromosomes
# Percent of aneuploid chromosomes that are split. 
# Of two armed chromosomes that have are least one aneuploid arm. 


# MSK chromosome arm data

MergeChrmMSK2<- data.frame(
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


Split_PerCell_MSK<- data.frame(Sample = character(), 
                               Split = numeric(), 
                               Whole = numeric(), 
                               NotAneuploid = numeric())

for( i in 1:length(MergeChrmMSK2$Sample)){
  Data<- MergeChrmMSK2[i,2:18] 
  Split_PerCell_MSK<- rbind(Split_PerCell_MSK, 
                            data.frame(Sample = MergeChrmMSK2$Sample[i], 
                                       Split = length(which(Data %in% c("-10", "10", "-11", "0-1", "01", "1-1"))), 
                                       Whole = length(which(Data %in% c("-1-1", "11"))), 
                                       NotAneuploid = length(which(Data %in% c("00")))   ))
  
}

#Not add Split Score: #Split/#aneuploid
Split_PerCell_MSK$SplitScore <- 0 
for (w in 1:length(Split_PerCell_MSK$Sample)){
  if(Split_PerCell_MSK$Split[w] + Split_PerCell_MSK$Whole[w] >0){
    Split_PerCell_MSK$SplitScore[w]<- Split_PerCell_MSK$Split[w]/ (Split_PerCell_MSK$Split[w] +Split_PerCell_MSK$Whole[w])
  }
}

# write.csv(Split_PerCell_MSK, "SplitScore_PerCell_MSK.csv")

# Get list of mutations with >50 cells
# and list of cells with these muttions

ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

Remove_SilentMut_Mutations_MSK<- subset(MSK_Mutation, ! Variant_Classification %in% ignoreMutations)
Mutation.Count_MSK<- melt(table(Remove_SilentMut_Mutations_MSK$Hugo_Symbol))
CommonMutations_MSK<- subset(Mutation.Count_MSK, value>50)$Var1  #458 in MSK data

MSK_Mutations_subset<- subset(MSK_Mutation, Hugo_Symbol %in% CommonMutations_MSK) # Mutations with at least 50 cells
MSK_Mutations_subset<- subset(MSK_Mutations_subset, ! Variant_Classification %in% ignoreMutations) # damaging mutations
MSK_Mutations_subset<- subset(MSK_Mutations_subset, Tumor_Sample_Barcode %in% Split_PerCell_MSK$Sample) # for cells with chromosome info
# MSK has 24714 tumors with aneuploidy info


# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_MSK<- data.frame(Mutation = character(), 
                                Mean_Split_Mutant = numeric(), 
                                Mean_split_WT = numeric(),
                                Difference = numeric(), 
                                p.value = numeric() ) 

for (i in 1:length(CommonMutations_MSK)){ 
  CellsWithMut<- subset(MSK_Mutations_subset, Hugo_Symbol == CommonMutations_MSK[i])
  Split.Mut<- subset(Split_PerCell_MSK, Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Split.WT <- subset(Split_PerCell_MSK, ! Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Splittest<- t.test(Split.WT, Split.Mut)
  
  Mutx<- mean(Split.Mut)
  WTx <- mean(Split.WT)
  
  Mut_SplitScore_MSK<- rbind(Mut_SplitScore_MSK, data.frame(Mutation = CommonMutations_MSK[i], 
                                                            Mean_Split_Mutant = Mutx,
                                                            Mean_split_WT = WTx,
                                                            Difference = Mutx - WTx, # >0 means mutants have more arm separation
                                                            p.value = Splittest$p.value
  ))
} # This takes a while to run! 


#write.csv(Mut_SplitScore_MSK, "MSK.Difference.pvalue.mutationsOnarm separationScore.csv")
Mut_SplitScore_MSK<- read_csv("MSK.Difference.pvalue.mutationsOnarm separationScore.csv")
Mut_SplitScore_MSK<- Mut_SplitScore_MSK[,2:6]


Mut_SplitScore_MSK<- Mut_SplitScore_MSK[order(Mut_SplitScore_MSK$p.value),]
# number of genes tested: 458
Mut_SplitScore_MSK$p_bonferroni<- Mut_SplitScore_MSK$p.value*length(Mut_SplitScore_MSK$p.value)


# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_MSK, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_MSK, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in Percent arm separation (MSK)\n<- WT have more chromosome arm separation | Mutant have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_MSK.pdf 
# 4x4



subset(Mut_SplitScore_MSK, p_bonferroni < 0.05 & Difference > 0)$Mutation
# TP53  RB1   GATA3 KEAP1 STK11
# TP53 top hit, RB1 next, then GATA3



subset(Mut_SplitScore_MSK, p_bonferroni < 0.001 & Difference < -0.05)$Mutation
# KRAS    APC     RNF43   PTEN    SOX9    TCF7L2  FBXW7   MSH3    BRAF    
# GNAS    KMT2B   CTCF    CASP8   ARID1A  MSH6    ERBB3   SMAD2   MSH2   
# MITF    PIK3R1  PTPRS   VHL     FLCN    SPOP    SMAD4   HLA-B   TNFAIP3 
# MEN1    B2M     SMAD3   MLH1    ARID5B  POLD1   PPM1D   ABL1    DNMT1  
# TCF3    HLA-A 

# BRAF and PTEN are present in samples that have much less chromosome arm separation
# MSH3 is one of the top hits
# KRAS and APC are the biggest hits for least chromosome arm separation. 


## Overall conclusion: BRAF, APC and PTEN tend to have less chromosome arm separation. 



                ### MSK TP53 WT only #####
# Split_PerCell_MSK 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

# Split MSK into metastasis and Primary datasets
MSK_TP53Mut<- unique(subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$"Tumor_Sample_Barcode")
MSK_TP53WT<- subset(MSK_Info, ! `Sample ID` %in% MSK_TP53Mut)$"Sample ID"  #13,325 samples

Remove_SilentMut_Mutations_MSK<- subset(MSK_Mutation, ! Variant_Classification %in% ignoreMutations)
Remove_SilentMut_Mutations_MSK<- subset(Remove_SilentMut_Mutations_MSK, Tumor_Sample_Barcode %in% MSK_TP53WT)


Mutation.Count_MSK<- melt(table(Remove_SilentMut_Mutations_MSK$Hugo_Symbol))
CommonMutations_MSK_TP53WT<- subset(Mutation.Count_MSK, value>50)$Var1  #458 in MSK data

MSK_Mutations_subset_TP53WT<- subset(MSK_Mutation, Hugo_Symbol %in% CommonMutations_MSK_TP53WT) # Mutations with at least 50 cells
MSK_Mutations_subset_TP53WT<- subset(MSK_Mutations_subset_TP53WT, ! Variant_Classification %in% ignoreMutations) # damaging mutations
MSK_Mutations_subset_TP53WT<- subset(MSK_Mutations_subset_TP53WT, Tumor_Sample_Barcode %in% Split_PerCell_MSK$Sample) # for cells with chromosome info

# MSK has 24714 tumors with aneuploidy info

Split_PerCell_MSK_TP53WT<- subset(Split_PerCell_MSK, Sample %in% MSK_TP53WT)


# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_MSK_TP53WT<- data.frame(Mutation = character(), 
                                Mean_Split_Mutant = numeric(), 
                                Mean_split_WT = numeric(),
                                Difference = numeric(), 
                                p.value = numeric() ) 

for (i in 1:length(CommonMutations_MSK_TP53WT)){ 
  CellsWithMut<- subset(MSK_Mutations_subset_TP53WT, Hugo_Symbol == CommonMutations_MSK_TP53WT[i])
  Split.Mut<- subset(Split_PerCell_MSK_TP53WT, Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Split.WT <- subset(Split_PerCell_MSK_TP53WT, ! Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Splittest<- t.test(Split.WT, Split.Mut)
  
  Mutx<- mean(Split.Mut)
  WTx <- mean(Split.WT)
  
  Mut_SplitScore_MSK_TP53WT<- rbind(Mut_SplitScore_MSK_TP53WT, data.frame(Mutation = CommonMutations_MSK_TP53WT[i], 
                                                            Mean_Split_Mutant = Mutx,
                                                            Mean_split_WT = WTx,
                                                            Difference = Mutx - WTx, # >0 means mutants have more arm separation
                                                            p.value = Splittest$p.value
  ))
} # This takes a while to run! 


write.csv(Mut_SplitScore_MSK_TP53WT, "MSK.Difference.pvalue.mutationsOnarm separationScore_TP53WT.csv")
#Mut_SplitScore_MSK_TP53WT<- read_csv("MSK.Difference.pvalue.mutationsOnarm separationScore_TP53WT.csv")


Mut_SplitScore_MSK_TP53WT<- Mut_SplitScore_MSK_TP53WT[order(Mut_SplitScore_MSK_TP53WT$p.value),]
# number of genes tested: 458
Mut_SplitScore_MSK_TP53WT$p_bonferroni<- Mut_SplitScore_MSK_TP53WT$p.value*length(Mut_SplitScore_MSK_TP53WT$p.value)


# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_MSK_TP53WT, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_MSK_TP53WT, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in Percent arm separation: TP53 WT (MSK)\n<- WT have more chromosome arm separation | Mutant have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_MSK_TP53WT.pdf 
# 4x4



subset(Mut_SplitScore_MSK_TP53WT, p_bonferroni < 0.05 & Difference > 0)$Mutation
# GATA3 STK11 CDH1  KEAP1 CBFB 
# GATA3 also in TCGA TP53 WT


subset(Mut_SplitScore_MSK_TP53WT, p_bonferroni < 0.005 & Difference < -0.05)
# KRAS   PTEN!   RNF43  APC    SOX9!   FBXW7  TCF7L2 MSH2   PIK3R1 GNAS   PTPRS  MSH3   ARID1A KMT2B  BRAF!   SMAD2  MSH6   CASP8 
# HLA-B  SMAD4  ERBB3  CTCF   FLCN  ARID5B! PPM1D  SMAD3  PRKCI

# PTEN, SOX9, BRAF and ARID5B are also top hits in TCGA TP53 non-arm separation. 


subset(Mut_SplitScore_MSK_TP53WT, Mutation == "IDH1")# NS




                ### MSK TP53 Mutant only #####
# Split_PerCell_MSK 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

# Split MSK into metastasis and Primary datasets
MSK_TP53Mut<- unique(subset(MSK_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$"Tumor_Sample_Barcode")
MSK_TP53WT<- subset(MSK_Info, ! `Sample ID` %in% MSK_TP53Mut)$"Sample ID"  #13,325 samples

Remove_SilentMut_Mutations_MSK<- subset(MSK_Mutation, ! Variant_Classification %in% ignoreMutations)
Remove_SilentMut_Mutations_MSK<- subset(Remove_SilentMut_Mutations_MSK, Tumor_Sample_Barcode %in% MSK_TP53Mut)


Mutation.Count_MSK<- melt(table(Remove_SilentMut_Mutations_MSK$Hugo_Symbol))
CommonMutations_MSK_TP53Mut<- subset(Mutation.Count_MSK, value>50)$Var1  #458 in MSK data
CommonMutations_MSK_TP53Mut<- CommonMutations_MSK_TP53Mut[-435] # Remove TP53

MSK_Mutations_subset_TP53Mut<- subset(MSK_Mutation, Hugo_Symbol %in% CommonMutations_MSK_TP53Mut) # Mutations with at least 50 cells
MSK_Mutations_subset_TP53Mut<- subset(MSK_Mutations_subset_TP53Mut, ! Variant_Classification %in% ignoreMutations) # damaging mutations
MSK_Mutations_subset_TP53Mut<- subset(MSK_Mutations_subset_TP53Mut, Tumor_Sample_Barcode %in% Split_PerCell_MSK$Sample) # for cells with chromosome info

# MSK has 24714 tumors with aneuploidy info

Split_PerCell_MSK_TP53Mut<- subset(Split_PerCell_MSK, Sample %in% MSK_TP53Mut)


# Then find difference and p-value for each mutation: 
# Only look at mutations that are present in 50 cells or more. 
# categorize as mutant vs Not mutant, and do t.test on arm separation score. 

Mut_SplitScore_MSK_TP53Mut<- data.frame(Mutation = character(), 
                                       Mean_Split_Mutant = numeric(), 
                                       Mean_split_WT = numeric(),
                                       Difference = numeric(), 
                                       p.value = numeric() ) 

for (i in 1:length(CommonMutations_MSK_TP53Mut)){ 
  CellsWithMut<- subset(MSK_Mutations_subset_TP53Mut, Hugo_Symbol == CommonMutations_MSK_TP53Mut[i])
  Split.Mut<- subset(Split_PerCell_MSK_TP53Mut, Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Split.WT <- subset(Split_PerCell_MSK_TP53Mut, ! Sample %in% CellsWithMut$Tumor_Sample_Barcode)$SplitScore
  Splittest<- t.test(Split.WT, Split.Mut)
  
  Mutx<- mean(Split.Mut)
  WTx <- mean(Split.WT)
  
  Mut_SplitScore_MSK_TP53Mut<- rbind(Mut_SplitScore_MSK_TP53Mut, data.frame(Mutation = CommonMutations_MSK_TP53Mut[i], 
                                                                          Mean_Split_Mutant = Mutx,
                                                                          Mean_split_WT = WTx,
                                                                          Difference = Mutx - WTx, # >0 means mutants have more arm separation
                                                                          p.value = Splittest$p.value
  ))
} 


write.csv(Mut_SplitScore_MSK_TP53Mut, "MSK.Difference.pvalue.mutationsOnarm separationScore_TP53Mut.csv")
#Mut_SplitScore_MSK_TP53Mut<- read_csv("MSK.Difference.pvalue.mutationsOnarm separationScore_TP53Mut.csv")


Mut_SplitScore_MSK_TP53Mut<- Mut_SplitScore_MSK_TP53Mut[order(Mut_SplitScore_MSK_TP53Mut$p.value),]
# number of genes tested: 458
Mut_SplitScore_MSK_TP53Mut$p_bonferroni<- Mut_SplitScore_MSK_TP53Mut$p.value*length(Mut_SplitScore_MSK_TP53Mut$p.value)


# Plot difference vs p-value of mutation that coincide with chromosome arm separation: 

ggplot(Mut_SplitScore_MSK_TP53Mut, aes(x= Difference, y= -log(p_bonferroni,2) ))+
  geom_point()+
  geom_point(data=subset(Mut_SplitScore_MSK_TP53Mut, p_bonferroni < 0.05), color="Red")+
  xlab("Difference in Percent arm separation: TP53 Mut (MSK)\n<- WT have more chromosome arm separation | Mutant have more arm separation ->")+
  ylab("-log2(p-value)")+
  theme_classic()
# Plot.Split.Mut_pvalue.difference_MSK_TP53Mut.pdf 
# 4x4



subset(Mut_SplitScore_MSK_TP53Mut, p_bonferroni < 0.05 & Difference > 0)$Mutation
# RB1

subset(Mut_SplitScore_MSK_TP53Mut, p_bonferroni < 0.05 & Difference < -0.05)$Mutation
# KRAS   APC    TCF7L2 FBXW7  RNF43  MSH3   SMAD4  SOX9   CASP8  KMT2B  CTCF 
# of these, APC and KMT2B overlap with TCGA TP53 Muts, all overlap with MSK TP53 WT non-arm separation genes

subset(Mut_SplitScore_MSK_TP53WT, Mutation == "IDH1")# NS

subset(Mut_SplitScore_MSK_TP53WT, p_bonferroni < 0.05 & Difference > 0.1) 
subset(Mut_SplitScore_MSK_TP53Mut, p_bonferroni < 0.05 & Difference > 0.1) 
subset(Mut_SplitScore_TCGA_TP53WT, p_bonferroni < 0.05 & Difference > 0.1) 
subset(Mut_SplitScore_TCGA_TP53Mut, p_bonferroni < 0.05 & Difference > 0.1) 
subset(Mut_SplitScore_DepMap_TP53WT , p_bonferroni < 0.05 & Difference > 0.1) 
subset(Mut_SplitScore_DepMap_TP53Mut , p_bonferroni < 0.05 & Difference > 0.1) 
# conclusion: When you separate the data by TP53 mutation status, GATA3 co-occurs with chromosome arm separation in TP53-WT cells. 
# GATA3 is a transcription factor. a T-cell transcription factor?  


# Nothing co-occurs with chromosome arm separation in TP53 mutant cells. all other mutations not major contributer if TP53 mutant. 
