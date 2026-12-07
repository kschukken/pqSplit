# pqSplit
Code and dependency files for unpublished work: 
"Aneuploid pq split chromosomes are associated with worse prognosis in human cancer"
Authors: Klaske M. Schukken1,2*, Tanuja S. Desai1,2, Barbara Hernando3, Jason M. Sheltzer4*, Sarah J. Aitken1,2*


"Code" folder contains current R code used to generate figures and calculate p-values. 

"Dependency" folder contains files needed to run R code. This includes MSK-MET data (MSK-MET, MSK-IMPACT, cBioPortal), and TCGA data (TCGA, cBioportal),  all of which fall under additional lisencing agreements. By downloading those files, you are agreeing to the corresponding lisencing agreements. These datasets are included for reproducibility and academic use only.  Additional files include data from Alison Taylor et al. (2018) (TCGA aneuploidy information), Girish V. et al. (2021) Science DOI: 10.1126/science.adg4521 (MSK-MET aneuploidy information) and Davoli T, et al.(2013) Cumulative Haploinsufficiency and Triplosensitivity Drive Aneuploidy Patterns and Shape the Cancer Genome Cell, 2013; 155, 948-962 (CHARM score data). 

"Old_Code" contains previous versions of the R Code. 

##Data not included: Full MSK, DepMap and TCGA mutation files containing all mutation information were not included in GitHub dependency files because they exceeded the maximum size for GitHub files. To download the full mutation files, please download mutation files independently. A subset of the mutation files focusing on gene of interest (30 genes) and ignoring silent or low impact mutations was included in the dependency folder. It is not necessary to download additional files to run code, all data needed to re-run code is included. Full mutation files are available at: 
"TCGA-mutations.tsv" from TCGA via cBioPortal (merge all TCGA project mutation files). 
"data_mutations.txt" from cBioportal (MSK-MET 2021). 
 
