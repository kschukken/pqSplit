# pqSplit
Code and dependency files for unpublished work: 
"Aneuploid pq split chromosomes are associated with worse prognosis in human cancer"
Authors: Klaske M. Schukken*, Tanuja S. Desai, Barbara Hernando, Jason M. Sheltzer*, Sarah J. Aitken*

To replicated figures and data analysis, download dependency files and code. Set "Dependency" to folder containing dependency files, and "ResultsFile" to where you want results to be saved. 


Code
---
Code folder contains current R code used to generate figures and calculate p-values. "pqsplit_2026.R" contains the code for the figures and p-values for the pq split manuscript. "TCGA_method2_noNAsample.R" and "TCGA_method3_noNAchrm.R" contain the code used to analyze TCGA aneuploidy data in two other ways as described in the supplementary methods. 


Dependency
--
Dependency folder contains files needed to run R code. This includes MSK-MET data (MSK-MET, MSK-IMPACT, cBioPortal) (Nguyen et al. 2022, Cheng et al. 2015), and TCGA data (TCGA, cBioportal)(Liu et al. 2018; Cancer Genome Atlas Research Network et al. 2013; Ellrott et al. 2018), all of which may fall under additional lisencing agreements, including non-commercial licenses. By downloading those files, you are agreeing to the corresponding lisencing agreements. These datasets are included for reproducibility and academic use. Additional files include data from Alison Taylor et al. (2018) (TCGA aneuploidy information), Shukla et al. (2020) (MSK-MET aneuploidy information), Girish V. et al. (2021) (MSK-MET aneuploidy information) and Davoli T, et al.(2013) (CHARM score data). 


Old_Code
--
"Old_Code" folder contains previous versions of the R Code. 



##Data not included: Full MSK, DepMap and TCGA mutation files containing all mutation information were not included in GitHub dependency files because they exceeded the maximum size for GitHub files. To download the full mutation files, please download mutation files independently. A subset of the mutation files focusing on gene of interest (30 genes) and ignoring silent or low impact mutations was included in the dependency folder. It is not necessary to download additional files to run code, all data needed to re-run code is included. Full mutation files are available at: 
"TCGA-mutations.tsv" from TCGA via cBioPortal (merge all TCGA project mutation files). 
"data_mutations.txt" from cBioportal (MSK-MET 2021). 
 
