#!/bin/bash
#BSUB -n 8
#BSUB -W 92:00
#BSUB -R "span[hosts=1]"
#BSUB -R "rusage[mem=700GB]"
#BSUB -q shared_memory
#BSUB -J Exp56_all
#BSUB -o Step1_Exp56_all_PCA_out.%J
#BSUB -e Step1_Exp56_all_PCA_err.%J

#Load the environment
#conda init bash
#conda activate /usr/local/usrapps/holland/ebutoto/env_biotools

###The goal here is to use calculate PCA using all samples sequenced for QC before delving into the downstream analysis

#Supply the reference and main folder
Ref="/rsstu/users/j/jholland/holland/ebutoto/Ref/Zm-B73-REFERENCE-NAM-5.0.fa"
chr="/rsstu/users/j/jholland/holland/ebutoto/chr_list.txt"

###Use ANGSD to estimate relationship matrix and use it for PCA
#angsd -b Exp56_all_list.txt -ref $Ref -anc $Ref -out Exp56_all -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
#-minMapQ 60 -minQ 30 -rf $chr -GL 2 -doMajorMinor 1 -doGlf 2 -doMaf 1 -SNP_pval 2e-6


#Use PCAngsd to calculate the covariance matrix
pcangsd -b Exp56_all.beagle.gz -o Exp56_all_pca --iter 500
