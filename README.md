# Sequence_Diversity_Response_to_Selection
Scripts to analyze DNA sequence variation in maize populations subjected to directional selection for flowering time.  

Analyses conducted in this order:

1. Check sequencing depth on all samples with angsd: [Step1_Exp56_all_depth.sh] (Step1_Exp56_all_depth.sh) (batch job for NCSU HPC using LSF) (FILENAME.md)
2. Perform initial PCA on all samples, this was used to identify outliers and for QC. After QC filtering, this step was run again later using only the samples included in final analysis: [Step1_EWxp56_all_PCA.sh] (Step1_EWxp56_all_PCA.sh) (batch job for NCSU HPC using LSF)
3. 
