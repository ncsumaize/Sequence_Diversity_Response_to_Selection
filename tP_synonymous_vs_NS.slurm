#!/bin/bash

#SBATCH --job-name="theta"    # name of the job submitted

#SBATCH --partition=ceres #deprecating short, medium, med

#SBATHC -n 8 #request 8 cores, 4 x 24GB failed

#SBATCH --mem-per-cpu 48GB #12GB or lower request results in oom kill

#SBATCH --time=72:00:00 #request 72 hours max

#SBATCH --mail-user=james_holland@ncsu.edu  #enter your email address to receive emails

#SBATCH --mail-type=FAIL #will receive an email when job starts, ends or fails

#SBATCH -o stdout.theta%j         # standard out %j adds job number to outputfile

                                  # name and %N adds the node name

#SBATCH -e stderr.theta%j #optional but it prints our standard error

echo start time
echo `date`

# USDA scinet

#pop and chr are passed in as arguments on the sbatch command line
echo pop ${1}
echo gen ${2}
echo root ${3}

module load miniconda
source activate /project/holland/env_R_bioinf 

Rscript theta_synonymous_vs_nonsynonymous.R ${1} ${2} ${3}

echo end time
echo `date`


