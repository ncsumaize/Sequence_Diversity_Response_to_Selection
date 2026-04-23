#!/bin/bash
#BSUB -n 8
#BSUB -W 72:00
#BSUB -R "span[hosts=1]"
#BSUB -q gage
#BSUB -J Exp56_all
#BSUB -o Step1_Exp56_all_depth_out.%J
#BSUB -e Step1_Exp56_all_depth_err.%J

#Load the environment
#conda init bash
#conda activate /usr/local/usrapps/holland/ebutoto/env_biotools

###The goal here is to get depth of these populations.

#Supply the reference and main folder
Ref="/rsstu/users/j/jholland/holland/ebutoto/Ref/Zm-B73-REFERENCE-NAM-5.0.fa"
file_1="/share/holland/ebutoto/Exp56/Step1_depth/"
chr="/rsstu/users/j/jholland/holland/ebutoto/chr_list.txt"

###Step 1###

#Loop through all the bam files
angsd -b Exp56_all_list.txt -out "${file_1}"/Exp56_all -rf $chr -doDepth 1 -doCounts 1



