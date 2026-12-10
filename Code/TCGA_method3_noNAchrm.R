#### pq Split vs MAWC: method 3 #####
## Author: Klaske M. Schukken, Tanuja S. Desai 
## December 2025; December 2026

## updated from Klaske's original code: Cleaned up and only includes code for TCGA alternate analyses (Supplementary Methods)

## look at TCGA data for whole chromosome or pq split data. 

#### Libraries #####
# Folders
## !! Update these locations to pathway where data was downloaded: 
# Folder with dependency datasets: 
Dependency<- "/Volumes/Schukken_SSD/Chromosome pq split/Code_Dependency"

# Folder with results: 
ResultsFile<- "/Volumes/Schukken_SSD/Chromosome pq split/Results"

# make results folder if you haven't already: 
dir.create(ResultsFile, showWarnings = FALSE, recursive = TRUE)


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
TCGA_Aneuploidy<- read_xls("1-s2.0-S1535610818301119-mmc2.xls")


# TCGA human tumor data, patient data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Patient <- read.delim("TCGA-patients.tsv", header=TRUE, sep="\t")


# TCGA human tumor data, Sample data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
TCGA_Sample <- read.delim("TCGA-samples.tsv", header=TRUE, sep="\t")


# TCGA human tumor data, mutational data
# made by Ryan Hagenson, November 2023
# Merges TCGA data, downloaded November 14, 2023
# Download full file for cBioPortal and merge all TCGA project files into one
# TCGA_Mutation <- read.delim("TCGA-mutations.tsv", header=TRUE, sep="\t")       # Full mutation file,   22,470 genes whole genome 
TCGA_Mutation <- read.csv("TCGA.Mutation.Subset.csv", header=TRUE)  #7,692 samples with mutations in subset of data
# Subset of mutations of interest. non-silent mutations. file small enough to upload to GitHub



#### Color Themes & Top Mutant Genes ####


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

ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")


#### TCGA data analysis: calculate pq split or MAWC frequency (remove NA) ####
setwd(ResultsFile)


#### Generating the appropriate dataframes for survival analyses (adapted from the linear regression code)  ##
## TCGA data
MergeChrmTCGA_PercentSplit<- data.frame(
  Sample = TCGA_Aneuploidy$Sample, 
  Chrm1 = paste0(TCGA_Aneuploidy$'1p', TCGA_Aneuploidy$'1q'),
  Chrm2 = paste0(TCGA_Aneuploidy$'2p', TCGA_Aneuploidy$'2q'),
  Chrm3 = paste0(TCGA_Aneuploidy$'3p', TCGA_Aneuploidy$'3q'),
  Chrm4 = paste0(TCGA_Aneuploidy$'4p', TCGA_Aneuploidy$'4q'),
  Chrm5 = paste0(TCGA_Aneuploidy$'5p', TCGA_Aneuploidy$'5q'),
  Chrm6 = paste0(TCGA_Aneuploidy$'6p', TCGA_Aneuploidy$'6q'),
  Chrm7 = paste0(TCGA_Aneuploidy$'7p', TCGA_Aneuploidy$'7q'),
  Chrm8 = paste0(TCGA_Aneuploidy$'8p', TCGA_Aneuploidy$'8q'),
  Chrm9 = paste0(TCGA_Aneuploidy$'9p', TCGA_Aneuploidy$'9q'),
  Chrm10 = paste0(TCGA_Aneuploidy$'10p', TCGA_Aneuploidy$'10q'),
  Chrm11 = paste0(TCGA_Aneuploidy$'11p', TCGA_Aneuploidy$'11q'),
  Chrm12 = paste0(TCGA_Aneuploidy$'12p', TCGA_Aneuploidy$'12q'),
  Chrm16 = paste0(TCGA_Aneuploidy$'16p', TCGA_Aneuploidy$'16q'),
  Chrm17 = paste0(TCGA_Aneuploidy$'17p', TCGA_Aneuploidy$'17q'),
  Chrm18 = paste0(TCGA_Aneuploidy$'18p', TCGA_Aneuploidy$'18q'),
  Chrm19 = paste0(TCGA_Aneuploidy$'19p', TCGA_Aneuploidy$'19q'),
  Chrm20 = paste0(TCGA_Aneuploidy$'20p', TCGA_Aneuploidy$'20q')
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
TCGA_LM.Split<- merge(TCGA_LM.Split, TCGA_Aneuploidy[,c(1,3,6)], by.x="Sample", by.y="Sample")




#### Plot TCGA Survival curve for pq split & MAWC frequncy #### 
# Calculate percent p-q splitting per samples

# Count aneuploidy 
# count split & whole chromosomes 

TCGA_NAMethod3<- merge(TCGA_LM.Split, TCGA_Sample[, c(1,2,4,13)], 
                                by.x= "Sample", by.y= "SAMPLE_ID")
TCGA_NAMethod3<- merge(y= TCGA_Patient, x= TCGA_NAMethod3, 
                                by.y= "PATIENT_ID", by.x= "PATIENT_ID")
TCGA_NAMethod3 <- TCGA_NAMethod3 %>%
  separate(col = OS_STATUS, into = c("OS_CENSOR", "OS_STATUS"), sep = ":") 


#Adding code to remove extra columns + rename
TCGA_NAMethod3[c("CANCER_TYPE.y", "SAMPLE_TYPE.y")] <- list(NULL)
colnames(TCGA_NAMethod3)[26] <- "CANCER_TYPE"
colnames(TCGA_NAMethod3)[28] <- "SAMPLE_TYPE"


TCGA_NAMethod3$SplitCategory<- NA
for (i in 1:length(TCGA_NAMethod3$SplitCategory)){
  if(TCGA_NAMethod3$PercentSplit[i] == 0){
    TCGA_NAMethod3$SplitCategory[i]<- "No pq split"
  } else if (TCGA_NAMethod3$PercentSplit[i] < 0.15){
    TCGA_NAMethod3$SplitCategory[i]<- "low pq split (0-15%)"
  } else if (TCGA_NAMethod3$PercentSplit[i] < 0.40){
    TCGA_NAMethod3$SplitCategory[i]<- "med pq split (15-40%)"
  } else{
    TCGA_NAMethod3$SplitCategory[i]<- "high pq split (>40%)"
  }
}

TCGA_NAMethod3$WholeCategory<- NA
for (i in 1:length(TCGA_NAMethod3$WholeCategory)){
  if(TCGA_NAMethod3$PercentWhole[i] == 0){
    TCGA_NAMethod3$WholeCategory[i]<- "No MAWC"
  } else if (TCGA_NAMethod3$PercentWhole[i] < 0.15){
    TCGA_NAMethod3$WholeCategory[i]<- "low MAWC (0-15%)"
  } else if (TCGA_NAMethod3$PercentWhole[i] < 0.40){
    TCGA_NAMethod3$WholeCategory[i]<- "med MAWC (15-40%)"
  } else{
    TCGA_NAMethod3$WholeCategory[i]<- "high MAWC (>40%)"
  }
}

table(TCGA_NAMethod3$WholeCategory)
#          No MAWC  low MAWC (0-15%) med MAWC (15-40%)  high MAWC (>40%) 
#             3500              2359              2821              1736
table(TCGA_NAMethod3$SplitCategory)
#          No pq split  low pq split (0-15%) med pq split (15-40%)  high pq split (>40%) 
#                 2823                  2820                  3132                  1641

TCGA_NAMethod3$SplitCategory <- factor(TCGA_NAMethod3$SplitCategory, 
                                       level = c("No pq split", "low pq split (0-15%)",
                                                 "med pq split (15-40%)", "high pq split (>40%)" ) ) 
TCGA_NAMethod3$WholeCategory <- factor(TCGA_NAMethod3$WholeCategory, 
                                       level = c("No MAWC", "low MAWC (0-15%)",
                                                 "med MAWC (15-40%)", "high MAWC (>40%)" ) ) 

# TCGA  Survival High vs low p-q splitting:
zzz <- survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
                 data = TCGA_NAMethod3) %>% 
  ggsurvfit() +
  scale_color_manual(values=c( "black", "#2297E6", "gold2",  "firebrick2"))+
  scale_fill_manual(values=c("black", "#2297E6", "gold2",  "firebrick2"))+
  add_confidence_interval() +
  labs(
    title = "TCGA survival:\n High vs low p-q split", 
    x = "Months",
    y = "Survival probability"
  ) 
zzz

ggsave("TCGA_Method3_survivalcurve.pqsplitCategory.pdf", 
       plot = zzz, width = 7, height = 5, units = "in")


survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ SplitCategory, 
         data = TCGA_NAMethod3)

survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ SplitCategory, 
          data = subset(TCGA_NAMethod3, SplitCategory %in% c("No pq split", "low pq split (0-15%)") ) )$pvalue*4
survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ SplitCategory, 
          data = subset(TCGA_NAMethod3, SplitCategory %in% c("low pq split (0-15%)", "med pq split (15-40%)") ) )$pvalue*4
survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ SplitCategory, 
          data = subset(TCGA_NAMethod3, SplitCategory %in% c("high pq split (>40%)", "med pq split (15-40%)") ) )$pvalue*4
survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ SplitCategory, 
          data = subset(TCGA_NAMethod3, SplitCategory %in% c("high pq split (>40%)", "No pq split") ) )$pvalue*4

# no to low: 0.01215698
# low to medium: 0.0004915987
# medium to high: 0.001469596
# high to no: 2.494898e-20


# TCGA  Survival High vs low WCA:
plot_y <- survfit2( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
                    data = TCGA_NAMethod3) %>% 
  ggsurvfit() +
  scale_color_manual(values=c( "black", "#2297E6", "gold2",  "firebrick2"))+
  scale_fill_manual(values=c("black", "#2297E6", "gold2",  "firebrick2"))+
  add_confidence_interval() +
  labs(
    title = "TCGA survival:\n High vs low Whole chrm aneuploidy", 
    x = "Months",
    y = "Survival probability"
  ) 
plot_y

ggsave("TCGA_Method3_survivalcurve.MAWCcategory.pdf", 
       plot = plot_y, width = 7, height = 5, units = "in")


survfit( Surv(OS_MONTHS, OS_CENSOR=="1")  ~ WholeCategory, 
         data = TCGA_NAMethod3)

#                                   n events median 0.95LCL 0.95UCL
#WholeCategory=No MAWC           3485    766  114.1    98.2   130.8
#WholeCategory=low MAWC (0-15%)  2344    872   64.9    57.2    72.0
#WholeCategory=med MAWC (15-40%) 2798   1099   52.6    48.8    57.1
#WholeCategory=high MAWC (>40%)  1712    617   69.2    59.1    84.3

survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ WholeCategory, 
           data = subset(TCGA_NAMethod3, WholeCategory %in% c("No MAWC", "low MAWC (0-15%)") ) )$pvalue*4
survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ WholeCategory, 
           data = subset(TCGA_NAMethod3, WholeCategory %in% c("low MAWC (0-15%)", "med MAWC (15-40%)") ) )$pvalue*4
survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ WholeCategory, 
           data = subset(TCGA_NAMethod3, WholeCategory %in% c("high MAWC (>40%)", "med MAWC (15-40%)") ) )$pvalue*4
survdiff(  Surv(OS_MONTHS, OS_CENSOR=="1")   ~ WholeCategory, 
           data = subset(TCGA_NAMethod3, WholeCategory %in% c("high MAWC (>40%)", "No MAWC") ) )$pvalue*4

# no to low: 7.881565e-38
# low to medium: 1.114467
# medium to high: 0.001116408
# high to no: 8.638637e-19


### plot frequency of aneuploidy: 
whole.pq.TCGA.melt<- melt(TCGA_NAMethod3[,c(2,24,25)]) #changed values here to get percentages
whole.pq.TCGA.melt$value[whole.pq.TCGA.melt$value > .75] <- .75 #changed the axis as well bc percentages
plot_z <- ggplot(whole.pq.TCGA.melt, aes(x=value, fill= variable))+
  geom_histogram(bins = 10, position = "dodge")+
  xlab("Number of aneuploid chromosomes per tumor (TCGA)")+
  theme_classic()

plot_z
ggsave("TCGA_Method3_AneuFreq.pdf", plot = plot_z, width = 7, height = 5, units = "in")




#### Hazard ratio (Cox model): TCGA ####

# Add TP53 mutation data, cancer type, genome doubling, percent pqSplit and percent WholeChrm into a file for TCGA

head(TCGA_NAMethod3) #split chromosome data, p53, genome doubling, cancer type. See above code.



### aneuploidy information for acrocentric chromosomes

# selecting only the acrocentric chromosomes and sample IDs
TCGA_Aneuploidy_acro <- TCGA_Aneuploidy[, c(1, 38, 39, 40, 51, 52)]


# Loop to create a df with acro aneuploidy counts (0 means neutral and -1 or 1 means aneuploid)

acro <- TCGA_Aneuploidy_acro

# 1 if the arm is altered (non-NA and non-zero), else 0
counts <- as.data.frame(lapply(acro[, -1], function(x) {
  x <- as.numeric(x)               # harmless if already numeric
  as.integer(!is.na(x) & x != 0)
}))

df_acro <- cbind(acro[, 1, drop = FALSE], counts)   # drop = FALSE keeps it a data frame

#getting the total acrocentric aneuploidy score
df_acro$Acro_ANEUscore <- rowSums(df_acro[, 2:6])

TCGA_Aneuploidy_acro<- merge(TCGA_Aneuploidy_acro, df_acro)

TCGA_Aneuploidy_acro$Num_nonNA_acro <- rowSums(!is.na(TCGA_Aneuploidy_acro[, 2:6]))
TCGA_Aneuploidy_acro$Acro_Ane_Freq <- TCGA_Aneuploidy_acro$Acro_ANEUscore/TCGA_Aneuploidy_acro$Num_nonNA_acro

TCGA_Aneuploidy_acro <- TCGA_Aneuploidy_acro[, c(1,14)]




# merging with the acrocentric aneuploidy dataframe
TCGA_NAMethod3<- merge(TCGA_NAMethod3, TCGA_Aneuploidy_acro, by="Sample") 

# TCGA Per Tumor type analysis: 
ignoreMutations <- c("Silent","Intron","5'UTR","3'Flank","5'Flank","3'UTR","IGR","RNA")

TCGA_TP53Mut<- unique(subset(TCGA_Mutation, Hugo_Symbol == "TP53" & !(Variant_Classification %in% ignoreMutations))$Tumor_Sample_Barcode)


TCGA_NAMethod3$TP53<- TCGA_NAMethod3$Sample %in% TCGA_TP53Mut
TCGA_NAMethod3$OS_CENSOR<- as.numeric(TCGA_NAMethod3$OS_CENSOR)

TCGA_NAMethod3$Age2<- TCGA_NAMethod3$AGE #factors are set from 0 to 1 or TRUE FALSE
TCGA_NAMethod3$GD<- TCGA_NAMethod3$Genome_doublings>0  #factors are set from 0 to 1 or TRUE FALSE
TCGA_NAMethod3$CANCER_TYPE<- factor(TCGA_NAMethod3$CANCER_TYPE, 
                                             levels= c("Bladder Cancer" , "Glioblastoma"  , "Ovarian Epithelial Tumor", "Non-Small Cell Lung Cancer"         
                                                       , "Prostate Cancer" ,"Endometrial Cancer","Seminoma"  , "Non-Seminomatous Germ Cell Tumor","Esophagogastric Cancer"             
                                                       , "Pancreatic Cancer" ,"Renal Non-Clear Cell Carcinoma","Hepatobiliary Cancer","Cervical Cancer" ,"Sarcoma" ,"Breast Cancer"                      
                                                       ,"Thymic Epithelial Tumor" ,"Pleural Mesothelioma","Colorectal Cancer" ,"Melanoma" , "Cholangiocarcinoma","Renal Clear Cell Carcinoma"         
                                                       ,"Thyroid Cancer" , "Head and Neck Cancer", "Leukemia" ,"Glioma" ,  "Mature B-Cell Neoplasms" ,"Adrenocortical Carcinoma" , "Pheochromocytoma" ,
                                                       "Miscellaneous Neuroepithelial Tumor", "Ocular Melanoma"  ))


TCGA_NAMethod3$SplitCategory<- NA
for (i in 1:length(TCGA_NAMethod3$SplitCategory)){
  if(TCGA_NAMethod3$PercentSplit[i] == 0){
    TCGA_NAMethod3$SplitCategory[i]<- "No pq split"
  } else if (TCGA_NAMethod3$PercentSplit[i] < 0.15){
    TCGA_NAMethod3$SplitCategory[i]<- "low pq split (0-15%)"
  } else if (TCGA_NAMethod3$PercentSplit[i] < 0.40){
    TCGA_NAMethod3$SplitCategory[i]<- "med pq split (15-40%)"
  } else{
    TCGA_NAMethod3$SplitCategory[i]<- "high pq split (>40%)"
  }
}

TCGA_NAMethod3$SplitCategory <- factor(TCGA_NAMethod3$SplitCategory, 
                                       level = c("No pq split", "low pq split (0-15%)",
                                                 "med pq split (15-40%)", "high pq split (>40%)" ) ) 


TCGA_NAMethod3$WholeCategory<- NA
for (i in 1:length(TCGA_NAMethod3$WholeCategory)){
  if(TCGA_NAMethod3$PercentWhole[i] == 0){
    TCGA_NAMethod3$WholeCategory[i]<- "No MAWC"
  } else if (TCGA_NAMethod3$PercentWhole[i] < 0.15){
    TCGA_NAMethod3$WholeCategory[i]<- "low MAWC (0-15%)"
  } else if (TCGA_NAMethod3$PercentWhole[i] < 0.40){
    TCGA_NAMethod3$WholeCategory[i]<- "med MAWC (15-40%)"
  } else{
    TCGA_NAMethod3$WholeCategory[i]<- "high MAWC (>40%)"
  }
}

TCGA_NAMethod3$WholeCategory <- factor(TCGA_NAMethod3$WholeCategory, level = c("No MAWC", "low MAWC (0-15%)","med MAWC (15-40%)", "high MAWC (>40%)" ) ) 


#remove NaN values in AcroAneu or replace with 0

TCGA_NAMethod3 <- subset(TCGA_NAMethod3, !is.na(Acro_Ane_Freq))


#adding a column for acrocentric categories

TCGA_NAMethod3$AcroCategory<- NA
for (i in 1:length(TCGA_NAMethod3$AcroCategory)){
  if(TCGA_NAMethod3$Acro_Ane_Freq[i] == 0){
    TCGA_NAMethod3$AcroCategory[i]<- "No Acro"
  } else if (TCGA_NAMethod3$Acro_Ane_Freq[i] < 0.40){
    TCGA_NAMethod3$AcroCategory[i]<- "low acro (0-40%)"
  } else{
    TCGA_NAMethod3$AcroCategory[i]<- "med acro (>40%)"
  }
}

TCGA_NAMethod3$AcroCategory <- factor(TCGA_NAMethod3$AcroCategory, level = c("No Acro", "low acro (0-40%)","med acro (>40%)" ) ) 


Cox_TCGA <- coxph(
  Surv(OS_MONTHS, OS_CENSOR) ~ SplitCategory + WholeCategory + AcroCategory + `AneuploidyScore(AS)` +GD + TP53 + Age2 + CANCER_TYPE,
  data = TCGA_NAMethod3)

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
#ggsave("TCGA_Method3_HRgraph.pdf", plot = plot_yyz, width = 5, height = 5, units = "in")


plot_xyz <- ggforest(Cox_TCGA, data = TCGA_NAMethod3) #hazard ratio plot

ggsave("TCGA_Method3_HazardRatio.pdf", plot = plot_xyz, width = 24, height = 12, units = "in")

