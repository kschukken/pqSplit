#### pq Split vs Whole chromosome aneuploidy #####
## Author: Klaske M. Schukken, Tanuja S. Desai 

## updated from Klaske's original code: Cleaned up and only includes code for TCGA alternate analyses (Supplementary Figure 2)

## look at DepMap, TCGA, MSK data for whole chromosome or pq split data. 

#### Libraries #####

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
library("survminer") #added these in to run the ggforest command
library("survival")

# Setting data directories and output files:


##### Set data directory #####
DATA_DIR <- "~/Desktop/aitken_data"

#### Get Data #####
setwd(DATA_DIR)


## TCGA
# 1-s2.0-S1535610818301119-mmc2.xlsx
# TCGA human tumor data, from Alison Taylor et al. (2018) 
# Genomic and Functional Approaches to Understanding Cancer Aneuploidy. 
# Volume 33, Issue 4, 9 April 2018, Pages 676-689.e3
# I removed the top row of Table S2, which was just the name, so the actual column names would be the headers. 
# Downloaded November 10, 2023
TCGA_Aneuploidy<- read_xls("1-s2.0-S1535610818301119-mmc2.xls")



# TCGA human tumor data, patient data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Patient <- read.delim("TCGA-patients.tsv", header=TRUE, sep="\t")


# TCGA human tumor data, Sample data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Sample <- read.delim("TCGA-samples.tsv", header=TRUE, sep="\t")



### If looking at mutation data ### 
# these datasets are large. if you don't need to look at mutation data, maybe don't bother. 


# TCGA human tumor data, mutational data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Mutation <- read.delim("TCGA-mutations.tsv", header=TRUE, sep="\t")




##### Set output directories #####
OUTPUT_DIR <- file.path(DATA_DIR, "outputs")
PLOTS_DIR  <- file.path(DATA_DIR, "plots")

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)



#### Color Themes & Top Mutant Genes ####

# Chromosome gain = Red, "firebrick3", 
# Chromosome loss = Blue, "steelblue3"

# DepMap =   purple "#F8766D", Light grey "grey90"
# MSK    =   Green  "#00BA38", medium grey "grey40"
# TCGA   =   Cyan   "#619CFF" , dark grey "grey10"

# pq split: light Green "#00BA38"
# Whole Chromosome Aneuploidy (WCA): Blue "#619CFF"
# or: MAWC= "#00BFC4", ps Split="#F8766D" (cyanish, orange-redish) 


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


##### TCGA Method 3: Remove chromosomes with NA and then calculate freq ####
head(TCGA_Aneuploidy)

TCGA_Aneuploidy_NoNAChrm <- TCGA_Aneuploidy

##### TCGA, adding aneuploidy information for acrocentric chromosomes

#selecting only the acrocentric chromosomes and sample IDs
TCGA_Aneuploidy_NoNAChrm_acro <- TCGA_Aneuploidy_NoNAChrm[, c(1, 38, 39, 40, 51, 52)]



#Loop to create a df with acro aneuploidy counts (0 means neutral and -1 or 1 means aneuploid)

df_acro <- TCGA_Aneuploidy_NoNAChrm_acro[, 1]
c=2

while (c<= ncol(TCGA_Aneuploidy_NoNAChrm_acro)){
    df1 <- TCGA_Aneuploidy_NoNAChrm_acro[, c]
    acro_aneucounts <- case_when(
        is.na(df1) ~ 0,
        df1 == 0 ~ 0,
        TRUE ~ 1 # This is the default case if no other conditions are met
    )
    df_acro <- cbind(df_acro, acro_aneucounts)
    c = c+1
}

#getting the total acrocentric aneuploidy score
df_acro$Acro_ANEUscore <- rowSums(df_acro[, 2:6])

TCGA_Aneuploidy_NoNAChrm_acro<- merge(TCGA_Aneuploidy_NoNAChrm_acro, df_acro)

TCGA_Aneuploidy_NoNAChrm_acro$Num_nonNA_acro <- rowSums(!is.na(TCGA_Aneuploidy_NoNAChrm_acro[, 2:6]))
TCGA_Aneuploidy_NoNAChrm_acro$Acro_Ane_Freq <- TCGA_Aneuploidy_NoNAChrm_acro$Acro_ANEUscore/TCGA_Aneuploidy_NoNAChrm_acro$Num_nonNA_acro

TCGA_Aneuploidy_NoNAChrm_acro <- TCGA_Aneuploidy_NoNAChrm_acro[, c(1,14)]

#### Generating the appropriate dataframes for survival analyses (adapted from the linear regression code)  ####

## TCGA data
MergeChrmTCGA_PercentSplit<- data.frame(
    Sample = TCGA_Aneuploidy_NoNAChrm$Sample, 
    Chrm1 = paste0(TCGA_Aneuploidy_NoNAChrm$'1p', TCGA_Aneuploidy_NoNAChrm$'1q'),
    Chrm2 = paste0(TCGA_Aneuploidy_NoNAChrm$'2p', TCGA_Aneuploidy_NoNAChrm$'2q'),
    Chrm3 = paste0(TCGA_Aneuploidy_NoNAChrm$'3p', TCGA_Aneuploidy_NoNAChrm$'3q'),
    Chrm4 = paste0(TCGA_Aneuploidy_NoNAChrm$'4p', TCGA_Aneuploidy_NoNAChrm$'4q'),
    Chrm5 = paste0(TCGA_Aneuploidy_NoNAChrm$'5p', TCGA_Aneuploidy_NoNAChrm$'5q'),
    Chrm6 = paste0(TCGA_Aneuploidy_NoNAChrm$'6p', TCGA_Aneuploidy_NoNAChrm$'6q'),
    Chrm7 = paste0(TCGA_Aneuploidy_NoNAChrm$'7p', TCGA_Aneuploidy_NoNAChrm$'7q'),
    Chrm8 = paste0(TCGA_Aneuploidy_NoNAChrm$'8p', TCGA_Aneuploidy_NoNAChrm$'8q'),
    Chrm9 = paste0(TCGA_Aneuploidy_NoNAChrm$'9p', TCGA_Aneuploidy_NoNAChrm$'9q'),
    Chrm10 = paste0(TCGA_Aneuploidy_NoNAChrm$'10p', TCGA_Aneuploidy_NoNAChrm$'10q'),
    Chrm11 = paste0(TCGA_Aneuploidy_NoNAChrm$'11p', TCGA_Aneuploidy_NoNAChrm$'11q'),
    Chrm12 = paste0(TCGA_Aneuploidy_NoNAChrm$'12p', TCGA_Aneuploidy_NoNAChrm$'12q'),
    Chrm16 = paste0(TCGA_Aneuploidy_NoNAChrm$'16p', TCGA_Aneuploidy_NoNAChrm$'16q'),
    Chrm17 = paste0(TCGA_Aneuploidy_NoNAChrm$'17p', TCGA_Aneuploidy_NoNAChrm$'17q'),
    Chrm18 = paste0(TCGA_Aneuploidy_NoNAChrm$'18p', TCGA_Aneuploidy_NoNAChrm$'18q'),
    Chrm19 = paste0(TCGA_Aneuploidy_NoNAChrm$'19p', TCGA_Aneuploidy_NoNAChrm$'19q'),
    Chrm20 = paste0(TCGA_Aneuploidy_NoNAChrm$'20p', TCGA_Aneuploidy_NoNAChrm$'20q')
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


TCGA_LM.Split<- merge(MergeChrmTCGA_PercentSplit2, TCGA_Sample[,c(2,4,7,13)], by.x="Sample", by.y="SAMPLE_ID")
TCGA_LM.Split<- merge(TCGA_LM.Split, TCGA_Aneuploidy_NoNAChrm[,c(1,3,6)], by.x="Sample", by.y="Sample")


TCGA_LM.Split2<- merge(TCGA_LM.Split, TCGA_Mutations3, by.x="Sample", by.y="TumorID")
TCGA_LM.Split2$Doubling<- TCGA_LM.Split2$Genome_doublings != 0 # 1+ is labeled "TRUE" , no doubling is "FALSE"
TCGA_LM.Split2$G4High<- TCGA_LM.Split2$GRADE %in% c("G4", "High Grade")
TCGA_LM.Split2 <- unique(TCGA_LM.Split2)


# subset(TCGA_LM.Split2, AneuploidyScore.AS. == 0)
TCGA_LM.Split2$CANCER_TYPE[381]<- c("Reference") #TCGA-06-2566-01 Glioblastoma sample with no aneuploidy


#### Plot TCGA Survival per Low/High pq split & WCA: per tissue #### 
# Calculate percent p-q splitting per samples


# For all samples, find average percent p-q split chromosomes, survival curve low vs high (all)
# Per tissue type, find average percent p-q split chromosomes, survival curve low vs high 
# for each mesocentric chromosome, survival curve split vs unsplit vs not aneuploid

## TCGA data
MergeChrmTCGA<- data.frame(
    Chrm1 = paste0(TCGA_Aneuploidy_NoNAChrm$'1p', TCGA_Aneuploidy_NoNAChrm$'1q'),
    Chrm2 = paste0(TCGA_Aneuploidy_NoNAChrm$'2p', TCGA_Aneuploidy_NoNAChrm$'2q'),
    Chrm3 = paste0(TCGA_Aneuploidy_NoNAChrm$'3p', TCGA_Aneuploidy_NoNAChrm$'3q'),
    Chrm4 = paste0(TCGA_Aneuploidy_NoNAChrm$'4p', TCGA_Aneuploidy_NoNAChrm$'4q'),
    Chrm5 = paste0(TCGA_Aneuploidy_NoNAChrm$'5p', TCGA_Aneuploidy_NoNAChrm$'5q'),
    Chrm6 = paste0(TCGA_Aneuploidy_NoNAChrm$'6p', TCGA_Aneuploidy_NoNAChrm$'6q'),
    Chrm7 = paste0(TCGA_Aneuploidy_NoNAChrm$'7p', TCGA_Aneuploidy_NoNAChrm$'7q'),
    Chrm8 = paste0(TCGA_Aneuploidy_NoNAChrm$'8p', TCGA_Aneuploidy_NoNAChrm$'8q'),
    Chrm9 = paste0(TCGA_Aneuploidy_NoNAChrm$'9p', TCGA_Aneuploidy_NoNAChrm$'9q'),
    Chrm10 = paste0(TCGA_Aneuploidy_NoNAChrm$'10p', TCGA_Aneuploidy_NoNAChrm$'10q'),
    Chrm11 = paste0(TCGA_Aneuploidy_NoNAChrm$'11p', TCGA_Aneuploidy_NoNAChrm$'11q'),
    Chrm12 = paste0(TCGA_Aneuploidy_NoNAChrm$'12p', TCGA_Aneuploidy_NoNAChrm$'12q'),
    Chrm16 = paste0(TCGA_Aneuploidy_NoNAChrm$'16p', TCGA_Aneuploidy_NoNAChrm$'16q'),
    Chrm17 = paste0(TCGA_Aneuploidy_NoNAChrm$'17p', TCGA_Aneuploidy_NoNAChrm$'17q'),
    Chrm18 = paste0(TCGA_Aneuploidy_NoNAChrm$'18p', TCGA_Aneuploidy_NoNAChrm$'18q'),
    Chrm19 = paste0(TCGA_Aneuploidy_NoNAChrm$'19p', TCGA_Aneuploidy_NoNAChrm$'19q'),
    Chrm20 = paste0(TCGA_Aneuploidy_NoNAChrm$'20p', TCGA_Aneuploidy_NoNAChrm$'20q')
    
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


# Count aneuploidy 
# count split & whole chromosomes 



TCGA_Patient_Aneu.Split<- merge(TCGA_LM.Split, TCGA_Sample[, c(1,2,4, 13)], 
                                by.x= "Sample", by.y= "SAMPLE_ID")
TCGA_Patient_Aneu.Split<- merge(y= TCGA_Patient, x= TCGA_Patient_Aneu.Split, 
                                by.y= "PATIENT_ID", by.x= "PATIENT_ID")
TCGA_Patient_Aneu.Split <- TCGA_Patient_Aneu.Split %>%
    separate(col = OS_STATUS, into = c("OS_CENSOR", "OS_STATUS"), sep = ":") 


#Adding code to remove extra columns + rename
TCGA_Patient_Aneu.Split[c("CANCER_TYPE.y", "SAMPLE_TYPE.y")] <- list(NULL)
colnames(TCGA_Patient_Aneu.Split)[26] <- "CANCER_TYPE"
colnames(TCGA_Patient_Aneu.Split)[28] <- "SAMPLE_TYPE"


TCGA_Patient_Aneu.Split$SplitCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$SplitCategory)){
    if(TCGA_Patient_Aneu.Split$PercentSplit[i] == 0){
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "No pq split"
    } else if (TCGA_Patient_Aneu.Split$PercentSplit[i] < 0.15){
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "low pq split (0-15%)"
    } else if (TCGA_Patient_Aneu.Split$PercentSplit[i] < 0.40){
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "med pq split (15-40%)"
    } else{
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "high pq split (>40%)"
    }
}

TCGA_Patient_Aneu.Split$WholeCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$WholeCategory)){
    if(TCGA_Patient_Aneu.Split$PercentWhole[i] == 0){
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "No AMWC"
    } else if (TCGA_Patient_Aneu.Split$PercentWhole[i] < 0.15){
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "low AMWC (0-15%)"
    } else if (TCGA_Patient_Aneu.Split$PercentWhole[i] < 0.40){
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "med AMWC (15-40%)"
    } else{
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "high AMWC (>40%)"
    }
}

table(TCGA_Patient_Aneu.Split$WholeCategory)
#high AMWC (>40%)  low AMWC (0-15%) med AMWC (15-40%)           No AMWC 
#1740              2361              2830              3509 
table(TCGA_Patient_Aneu.Split$SplitCategory)
#high pq split (>40%)  low pq split (0-15%) med pq split (15-40%)           No pq split 
#1658                  2820                  3138                  2824 



# TCGA  Survival High vs low p-q splitting:

zzz <- survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
                 data = TCGA_Patient_Aneu.Split) %>% 
    ggsurvfit() +
    scale_color_manual(values=c( "firebrick2", "#2297E6", "gold2", "black"))+
    scale_fill_manual(values=c("firebrick2", "#2297E6","gold2", "black"))+
    add_confidence_interval() +
    labs(
        title = "TCGA survival:\n High vs low p-q split", 
        x = "Months",
        y = "Survival probability"
    ) 
zzz
#ggsave("TCGA_noNAChrm_survivalcurve_highlowPQSplit_newcolor.pdf", plot = zzz, width = 7, height = 5, units = "in")


survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
         data = TCGA_Patient_Aneu.Split)
# PercentSplit > MeanSplit=FALSE 6980   2017   96.7    90.7   112.1
# PercentSplit > MeanSplit=TRUE  3383   1343   53.9    50.2    57.8
x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
              data = TCGA_Patient_Aneu.Split)
x$pvalue
# 3 way: 9.222721e-30, 57.4, 81.4, NA

# 0.25 cutoff:p-value = 1.124018e-26, difference = 42.8
# median cutoff: p= 1.835819e-23, difference= 45.9 (3 chrm)
# mean cutoff:   p= 1.835819e-23, difference= 45.9 (3 chrm) 


# TCGA  Survival High vs low WCA:
plot_y <- survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
                    data = TCGA_Patient_Aneu.Split) %>% 
    ggsurvfit() +
    scale_color_manual(values=c( "firebrick2", "#2297E6", "gold2", "black"))+
    scale_fill_manual(values=c("firebrick2", "#2297E6","gold2", "black"))+
    add_confidence_interval() +
    labs(
        title = "TCGA survival:\n High vs low Whole chrm aneuploidy", 
        x = "Months",
        y = "Survival probability"
    ) 

plot_y
#ggsave("TCGA_noNAChrm_survivalcurve_highlowMAWC_newcolor.pdf", plot = plot_y, width = 7, height = 5, units = "in")


survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
         data = TCGA_Patient_Aneu.Split)
# PercentWhole > MeanWhole=FALSE 8470   2731   78.4    72.9    83.9
# PercentWhole > MeanWhole=TRUE  1893    629   86.3    71.2   107.1

#                                    n events median 0.95LCL 0.95UCL
#WholeCategory=high AMWC (>40%)  1716    619   69.2    59.1    84.2
#WholeCategory=low AMWC (0-15%)  2346    872   64.9    57.2    72.0
#WholeCategory=med AMWC (15-40%) 2807   1099   52.9    48.8    57.8
#WholeCategory=No AMWC           3494    770  114.1    97.7   130.8


#                                        n events median 0.95LCL 0.95UCL
#SplitCategory=high pq split (>40%)  1646    662   51.9    48.0    58.6
#SplitCategory=low pq split (0-15%)  2802    875   86.7    78.2   103.2
#SplitCategory=med pq split (15-40%) 3111   1103   65.9    59.7    76.2
#SplitCategory=No pq split           2804    720  126.2   105.2      NA


x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
              data = subset(TCGA_Patient_Aneu.Split, WholeCategory %in% c("low AMWC (0-15%)", "No AMWC") ) )
#high AMWC (>40%)  low AMWC (0-15%) med AMWC (15-40%)           No AMWC 
x$pvalue

x<- survdiff( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
              data = subset(TCGA_Patient_Aneu.Split, SplitCategory %in% c("low pq split (0-15%)", "No pq split") ) )
#high pq split (>40%)  low pq split (0-15%) med pq split (15-40%)           No pq split 
x$pvalue




### plot frequency of aneuploidy: 
whole.pq.TCGA.melt<- melt(TCGA_Patient_Aneu.Split[,c(2,24,25)]) #changed values here to get percentages
whole.pq.TCGA.melt$value[whole.pq.TCGA.melt$value > .75] <- .75 #changed the axis as well bc percentages
plot_z <- ggplot(whole.pq.TCGA.melt, aes(x=value, fill= variable))+
    geom_histogram(bins = 10, position = "dodge")+
    xlab("Number of aneuploid chromosomes per tumor (TCGA)")+
    theme_classic()

plot_z
#ggsave("TCGA_noNAChrm_AneuFreq.pdf", plot = plot_z, width = 7, height = 5, units = "in")

#note: 10 means 10+ !!

#### Hazard ratio (Cox model): TCGA ####

# Add TP53 mutation data, cancer type, genome doubling, percent pqSplit and percent WholeChrm into a file for TCGA

head(TCGA_Patient_Aneu.Split) #split chromosome data, p53, genome doubling, cancer type. See above code.

#merging with the acrocentric aneuploidy dataframe
TCGA_Patient_Aneu.Split<- merge(TCGA_Patient_Aneu.Split, TCGA_Aneuploidy_NoNAChrm_acro, by="Sample") 

# TCGA Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)


TCGA_Patient_Aneu.Split$TP53<- TCGA_Patient_Aneu.Split$Sample %in% TCGA_TP53Mut
TCGA_Patient_Aneu.Split$OS_CENSOR<- as.numeric(TCGA_Patient_Aneu.Split$OS_CENSOR)

TCGA_Patient_Aneu.Split$Age2<- TCGA_Patient_Aneu.Split$AGE #factors are set from 0 to 1 or TRUE FALSE
TCGA_Patient_Aneu.Split$GD<- TCGA_Patient_Aneu.Split$Genome_doublings>0  #factors are set from 0 to 1 or TRUE FALSE
TCGA_Patient_Aneu.Split$CANCER_TYPE<- factor(TCGA_Patient_Aneu.Split$CANCER_TYPE, 
                                             levels= c("Bladder Cancer" , "Glioblastoma"  , "Ovarian Epithelial Tumor", "Non-Small Cell Lung Cancer"         
                                                       , "Prostate Cancer" ,"Endometrial Cancer","Seminoma"  , "Non-Seminomatous Germ Cell Tumor","Esophagogastric Cancer"             
                                                       , "Pancreatic Cancer" ,"Renal Non-Clear Cell Carcinoma","Hepatobiliary Cancer","Cervical Cancer" ,"Sarcoma" ,"Breast Cancer"                      
                                                       ,"Thymic Epithelial Tumor" ,"Pleural Mesothelioma","Colorectal Cancer" ,"Melanoma" , "Cholangiocarcinoma","Renal Clear Cell Carcinoma"         
                                                       ,"Thyroid Cancer" , "Head and Neck Cancer", "Leukemia" ,"Glioma" ,  "Mature B-Cell Neoplasms" ,"Adrenocortical Carcinoma" , "Pheochromocytoma" ,
                                                       "Miscellaneous Neuroepithelial Tumor", "Ocular Melanoma"  ))


TCGA_Patient_Aneu.Split$SplitCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$SplitCategory)){
    if(TCGA_Patient_Aneu.Split$PercentSplit[i] == 0){
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "No pq split"
    } else if (TCGA_Patient_Aneu.Split$PercentSplit[i] < 0.15){
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "low pq split (0-15%)"
    } else if (TCGA_Patient_Aneu.Split$PercentSplit[i] < 0.40){
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "med pq split (15-40%)"
    } else{
        TCGA_Patient_Aneu.Split$SplitCategory[i]<- "high pq split (>40%)"
    }
}

TCGA_Patient_Aneu.Split$SplitCategory <- factor(TCGA_Patient_Aneu.Split$SplitCategory, level = c("No pq split", "low pq split (0-15%)","med pq split (15-40%)", "high pq split (>40%)" ) ) 


TCGA_Patient_Aneu.Split$WholeCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$WholeCategory)){
    if(TCGA_Patient_Aneu.Split$PercentWhole[i] == 0){
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "No MAWC"
    } else if (TCGA_Patient_Aneu.Split$PercentWhole[i] < 0.15){
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "low MAWC (0-15%)"
    } else if (TCGA_Patient_Aneu.Split$PercentWhole[i] < 0.40){
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "med MAWC (15-40%)"
    } else{
        TCGA_Patient_Aneu.Split$WholeCategory[i]<- "high MAWC (>40%)"
    }
}

TCGA_Patient_Aneu.Split$WholeCategory <- factor(TCGA_Patient_Aneu.Split$WholeCategory, level = c("No MAWC", "low MAWC (0-15%)","med MAWC (15-40%)", "high MAWC (>40%)" ) ) 


#remove NaN values in AcroAneu or replace with 0

TCGA_Patient_Aneu.Split <- subset(TCGA_Patient_Aneu.Split, !is.na(Acro_Ane_Freq))


#adding a column for acrocentric categories

TCGA_Patient_Aneu.Split$AcroCategory<- NA
for (i in 1:length(TCGA_Patient_Aneu.Split$AcroCategory)){
    if(TCGA_Patient_Aneu.Split$Acro_Ane_Freq[i] == 0){
        TCGA_Patient_Aneu.Split$AcroCategory[i]<- "No Acro"
    } else if (TCGA_Patient_Aneu.Split$Acro_Ane_Freq[i] < 0.40){
        TCGA_Patient_Aneu.Split$AcroCategory[i]<- "low acro (0-40%)"
    } else{
        TCGA_Patient_Aneu.Split$AcroCategory[i]<- "med acro (>40%)"
    }
}

TCGA_Patient_Aneu.Split$AcroCategory <- factor(TCGA_Patient_Aneu.Split$AcroCategory, level = c("No Acro", "low acro (0-40%)","med acro (>40%)" ) ) 



Cox_TCGA <- coxph(
    Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS)` +GD + TP53 + Age2 + CANCER_TYPE,
    data = TCGA_Patient_Aneu.Split)

summary(Cox_TCGA)
coef(summary(Cox_TCGA))[,5] #this is pvalue for coxph model. Pr(>|z|)


coefs <- as.data.frame(summary(Cox_TCGA)$coefficients) #coefficient, pvlaue, z score, etc. 
conf_int <- as.data.frame(summary(Cox_TCGA)$conf.int) # confidence intervals. lower 95, upper 95
coxmodel_df_TCGA <- cbind(coefs[, c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)")],   `lower .95` = conf_int[, "lower .95"],    `upper .95` = conf_int[, "upper .95"] )
coxmodel_df_TCGA$Factor<- rownames(coxmodel_df_TCGA)
coxmodel_df_TCGA$Type<- c("low pq Split", "med pq split", "high pq split", "low MAWC", "med MAWC", "high MAWC", "low acro", "medium acro", 
                          "Aneuploidy Score", "Genome Doubling", "TP53 mutant", "Age",
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type", 
                          "Tumor Type", "Tumor Type","Tumor Type","Tumor Type","Tumor Type" , "Tumor Type", "Tumor Type" ,"Tumor Type", "Tumor Type")

#write.csv(coxmodel_df_TCGA, "Hazard.CoxModel.TCGA_Total.csv")


plot_yyz <- ggplot(coxmodel_df_TCGA, aes(x=exp(coef), y= -log2(`Pr(>|z|)`*32)) )+
    geom_hline(yintercept = 0 )+ 
    geom_vline(xintercept = 1 )+ 
    geom_point()+
    scale_x_log10()+
    #geom_hline(yintercept = -log2(0.05), color= "grey50" )+ 
    xlab("Hazard ratio\ngreater hazard -->")+ 
    ylab("-log2(pvalue)")+ # bonferroni corrected
    geom_text(aes(label=as.character(Factor)), hjust=0,vjust=0)+
    theme_classic()

plot_yyz
#ggsave("TCGA_noNAChrm_HRgraph.pdf", plot = plot_yyz, width = 5, height = 5, units = "in")


plot_xyz <- ggforest(Cox_TCGA, data = TCGA_Patient_Aneu.Split) #hazard ratio plot
# plot.hazardratio.TCGA.pdf
plot_xyz
#ggsave("TCGA_noNAChrm_coxmodel_acro.pdf", plot = plot_xyz, width = 24, height = 12, units = "in")




