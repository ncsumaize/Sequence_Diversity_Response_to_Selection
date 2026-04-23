# Sequence_Diversity_Response_to_Selection
Scripts to analyze DNA sequence variation in maize populations subjected to directional selection for flowering time.  

Analyses conducted in this order:

1. Check sequencing depth on all samples with angsd: [Step1_Exp56_all_depth.sh](Step1_Exp56_all_depth.sh) (batch job for NCSU HPC using LSF) (FILENAME.md)
2. Perform initial PCA on all samples, this was used to identify outliers and for QC. After QC filtering, this step was run again later using only the samples included in final analysis and also used to generate the genetic covariance matrix among samples: [Step1_Exp56_all_PCA.sh](Step1_Exp56_all_PCA.sh) (batch job for NCSU HPC using LSF)
3. Compute pairwise sequence diversity statistics (thetas) for each population: [Step2_gen_div_Thetas_Means.sh](Step2_gen_div_Thetas_Means.sh) (batch job for NCSU HPC using LSF)
