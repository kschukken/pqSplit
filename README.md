# pqSplit
Code and dependency files for unpublished work: 
Aneuploid pq split chromosomes are associated with worse prognosis in human cancer
Authors: Klaske M. Schukken1,2*, Tanuja S. Desai1,2, Barbara Hernando3, Jason M. Sheltzer4*, Sarah J. Aitken1,2*

"Code" folder contains current R code used to generate figures and calculate p-values. 
"Dependency" folder contains files needed to run R code. This includes MSK-MET data (cBioPortal), TCGA data (TCGA, cBioportal), and DepMap data (DepMap Public 26Q1), all of which fall under additional lisencing agreements. By downloading those files, you are agreeing to the corresponding lisencing agreements. These datasets are included for reproducibility purposes only. For academic use only.  Additional files include data from Alison Taylor et al. (2018) (TCGA aneuploidyu information), Girish V. et al. (2021) Science DOI: 10.1126/science.adg4521 (MSK-MET aneuploidy infromation) and Davoli T, et al. Cumulative Haploinsufficiency and Triplosensitivity Drive Aneuploidy Patterns and Shape the Cancer Genome Cell, 2013; 155, 948-962 (CHARM score data). 

##Data not included: Full MSK, DepMap and TCGA files containing all mutation information were not included in GitHub dependency files because they exceeded the maximum size for GitHub files. To download the full mutation files necessary to run pq splitting code, please download mutation files independently. However, a subset of the mutation files focusing on gene of interest and ignoring silent mutations was included.  
"CCLE_mutations.csv" from DepMap (https://www.kaggle.com/datasets/khushim10/ccle-mutation)
"TCGA-mutations.tsv" from TCGA 
"data_mutations.txt" from cBioportal (MSK-MET 2021). 
 
