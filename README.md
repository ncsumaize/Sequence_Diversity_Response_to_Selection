# Sequence_Diversity_Response_to_Selection
Scripts to analyze DNA sequence variation in maize populations subjected to directional selection for flowering time.  

Analyses conducted in this order:

1. Check sequencing depth on all samples with angsd:  
     [Step1_Exp56_all_depth.sh](Step1_Exp56_all_depth.sh) (batch job for NCSU HPC using LSF) 
2. Perform initial PCA on all samples, this was used to identify outliers and for QC. After QC filtering, this step was run again later using only the samples included in final analysis and also used to generate the genetic covariance matrix among samples:  
     [Step1_Exp56_all_PCA.sh](Step1_Exp56_all_PCA.sh) (batch job for NCSU HPC using LSF)
3. Plot PCA:
     [Step1_PCA.Rmd](Step1_PCA.Rmd) (R markdown script)
4. Compute pairwise sequence diversity statistics (thetas) for all sites in each population:  
     [Step2_gen_div_Thetas_Tuson.sh](Step2_gen_div_Thetas_Tuson.sh) (batch job for NCSU HPC using LSF, here we give example of the two generations for Tuson in one script. Other populations/generations used different scripts to use different sources of data)
5. Compute average pairwise sequence diversity statistics (thetas) for all sites in each population:  
     [Step2_gen_div_Thetas_means.sh](Step2_gen_div_Thetas_means.sh) (batch job for NCSU HPC using LSF)
6.  Create Granges objects from B73 annotation GFF:  
     [GFF_to_Granges.R](GFF_to_GRanges.R) (R script)
7. Create Granges only for candidate genes:  
     [Candidate_Gene_Granges.R](Candidate_Gene_Granges.R) (R script) 
8. Compute pairwise sequence diversity statistics (thetas) for candidate genes in each population:  
     [Thetas_Candidate_Genes.sh](Thetas_Candidate_Genes.sh) (bash shell script to loop over populations/generations and execute a separate batch job for each on USDA CERES slurm)  
     [Thetas_Candidate_Genes.slurm](Thetas_Candidate_Genes.slurm) (batch job file for a single population USDA CERES slurm)  
     [Thetas_Candidate_Genes.R](Thetas_Candidate_Genes.R) (R script executed with command line arguments for each population/generation to compute thetas for each gene)
9.  Create simplified vcf for all variant positions (but no snp calls) and augment with Variant Effect Predictor information to later separate results between synonymous and nonsynonymous coding variants:  
     [Create_vcf_template_file.Rmd](Create_vcf_template_file.Rmd) (Rscript to create the vcf template)  
     [run_VEP.sh](run_VEP.sh) (bash shell script to run VEP and output updated vcf with annotation information
10. Compute pairwise sequence diversity statistics (thetas) for coding sequences and separating results for synonymous and non-synonymous sites:  
     [tP_synonymous_vs_NS.sh](tP_synonymous_vs_NS.sh) (bash shell script to loop over populations/generations and execute a separate batch job for each on USDA CERES slurm)  
     [tP_synonymous_vs_NS.slurm](tP_synonymous_vs_NS.slurm) (batch job file for a single population USDA CERES slurm)  
     [theta_synonymous_vs_nonsynonymous.R](theta_synonymous_vs_nonsynonymous.R) (R script executed with command line arguments for each population/generation to compute thetas)  
11. Compute Fst at genic regions for each pair of generations within a population:  
     [Step2_gen_div_Fst_Tuson_outer.sh](Step2_gen_div_Fst_Tuson_outer.sh) (batch job script to loop over chromosomes and submit "inner" batch jobs for analysis for each chromosome using Tuson population as an example)  
     [Step2_gen_div_Fst_Tuson_inner.sh](Step2_gen_div_Fst_Tuson_inner.sh) (batch job for NCSU HPC using LSF, taking in chromosome number as argument and executing Fst analysis for a pair of generations within that population, using Tuson as example)
12. Summarize Fst at synonymous vs nonsynonymous genic regions for each for pair of generations within a population:  
     [fst_synonymous_vs_NS.sh](fst_synonymous_vs_NS.sh) (bash shell script to loop over populations/generations and execute a separate batch job for each on USDA CERES slurm)  
     [fst_synonymous_vs_NS.slurm](fst_synonymous_vs_NS.slurm) (batch job file for a single population USDA CERES slurm)  
     [fst_synonymous_vs_nonsynonymous.R](fst_synonymous_vs_nonsynonymous.R) (R script executed with command line arguments for each population/generation to compute thetas for each gene)
13. Summarize and plot Fst results
     [Step2_Fst_summary.Rmd](Step2_Fst_summary.Rmd) (R markdown script)
14. Compute growing degree days, line means per location and across environments.
     [Exp56_Analysis_Step1.Rmd](Exp56_Analysis_Step1.Rmd) (R markdown script)
15. Compute genotypic standard deviations for traits for each population/generation. Test significance of changes in population means over generations of selection
     [Exp56_Analysis_Step2.Rmd](Exp56_Analysis_Step2.Rmd) (R markdown script)
16. Connect phenotypic and genotypic information and plot changes in sequence variation along with changes in phenotypic variation due to selection.
     [Exp56_Step2_PhenoGeno.Rmd](Exp56_Step2_PhenoGeno.Rmd) (R markdown script)   
17. Fit GBLUP models to all populations together using estimated genetic covariance matrices output form angsd pca step and line means from each environment:  
     [All_pops_GBLUP multikernel.Rmd](All_pops_GBLUP multikernel.Rmd) (R markdown script, requires Asreml-R commercial package)
