#!/bin/bash

#SBATCH --job-name="Cand_thetas"    # name of the job submitted

#SBATCH --partition=ceres #deprecating short, medium, med

#SBATHC -n 2 #request 2 cores

#SBATCH --mem-per-cpu 24GB #12GB or lower request results in oom kill

#SBATCH --time=72:00:00 #request 72 hours max

#SBATCH --mail-user=james_holland@ncsu.edu  #enter your email address to receive emails

#SBATCH --mail-type=FAIL #will receive an email when job starts, ends or fails

#SBATCH -o stdout.thetas%j         # standard out %j adds job number to outputfile

                                  # name and %N adds the node name

#SBATCH -e stderr.thetas%j #optional but it prints our standard error

echo start time
echo `date`

# USDA scinet

#pop and chr are passed in as arguments on the sbatch command line
echo pop ${1}
echo gen ${2}

module load miniconda
source activate /project/holland/env_R_bioinf 

cd /90daydata/holland/ebutoto/Step2_Diversity/${1}/Thetas_Windows_Anno

Rscript Thetas_Candidate_Genes.R ${2}

echo end time
echo `date`



