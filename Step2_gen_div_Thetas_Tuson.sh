#!/bin/bash
#BSUB -n 8
#BSUB -W 72:00
#BSUB -R "span[hosts=1]"
#BSUB -R "rusage[mem=700GB]"
#BSUB -q shared_memory
#BSUB -J Tuson_Thetas
#BSUB -o Step2_Tuson_Thetas_out.%J
#BSUB -e Step2_Tuson_Thetas_err.%J

#Load the environment
#conda init bash
#conda activate /usr/local/usrapps/holland/ebutoto/env_biotools

###The goal here is to use bam files to obtain site allele frequency (saf) on population the use to estimate nucleotide diversity

#Supply the reference and main folder
Ref="/rsstu/users/j/jholland/holland/ebutoto/Ref/Zm-B73-REFERENCE-NAM-5.0.fa"
file_1="/share/holland/ebutoto/Exp56/Step2_Diversity/Tuson/"
chr="/rsstu/users/j/jholland/holland/ebutoto/chr_list.txt"

###Step 1###
#Run the saf estimation for the various subpopulation.
#Restrict the analysis on chr, I don't need scaffolds. Reducing dim will help with computation speed.
#No filter on MAF as we want to analyze all the sites (variants and non-variants)

#Loop through the subpopulation.
for pop in Tuson_G0 Tuson_G10
do
#echo each pop
echo $pop
angsd -b "${file_1}"/$pop'_bam_list.txt' -ref $Ref -anc $Ref -out "${file_1}"/$pop -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
-minMapQ 60 -minQ 30 -rf $chr -GL 1 -doSaf 1 -doCounts 1

#Use saf output to calculate 1D sfs add fold as we do not ahve an outgroup
realSFS "${file_1}"/$pop'.saf.idx' -fold 1 -P 8 > "${file_1}"/$pop.sfs

###Step 2###
#Use the saf file to estimate thetas using folded
realSFS saf2theta "${file_1}"/$pop'.saf.idx' -fold 1 -outname "${file_1}"/$pop -sfs "${file_1}"/$pop'.sfs'

#Estimate theta in windows with window of 50000 and step of 10000
thetaStat do_stat "${file_1}"/$pop'.thetas.idx' -win 50000 -step 10000 -outnames "${file_1}"/$pop.thetasWindow.gz
done
