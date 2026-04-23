#!/bin/bash

#Load the environment
#conda init bash
#conda activate /usr/local/usrapps/holland/ebutoto/env_biotools/

###The goal here is to obtain pairwise Fst between the subpopulation
#Estimating Fst with all individuals and sites does not seem to converge.
#Here I will submit and run each chr at a time then average Fst values.
#So I will create an inner and outer loop.

#Supply the reference and main folders
Ref="/rsstu/users/j/jholland/holland/ebutoto/Ref/Zm-B73-REFERENCE-NAM-5.0.fa"
file_1="/share/holland/ebutoto/Exp56/Step2_Diversity/Tuson/"
file_2="/share/holland/ebutoto/Exp56/Step2_Diversity/"

#Make chr an argument
chr=$1

#Use the site frequency spectrum files to calculate Fst
#An important issue when doing this is to be sure that we are comparing the exactly same corresponding sites between populations.
#ANGSD does that automatically and considers only a set of overlapping sites.
#https://github.com/nt246/lcwgs-guide-tutorial/blob/main/tutorial4_summary_stats/markdowns/summary_stats.md
#We need a 2D-SFS and so pop1 vs pop2, pop1 vs pop3. Pairwise comparisons for each population.
#The 2D-SFS is used as prior info for the joint allele frequency probabilities at each site which is then used to calculate FST.

###Step 1###
#Run the saf estimation for the various subpopulation
#Restrict the analysis on chr and supply them with genic sites. Reducing dim will help with computation speed

#Loop through the subpopulation
#for pop in Tuson_G0 Tuson_G10
#do
#echo each pop
#echo "Processing population $pop"
#angsd -b "${file_1}/${pop}_bam_list.txt" -ref $Ref -anc $Ref -out "${file_1}/${pop}.chr${chr}.genic" -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \
#-minMapQ 60 -minQ 30 -r "chr${chr}" -sites "${file_2}/MaizeV5_genic_regions.txt" -GL 1 -doSaf 1 -doCounts 1
#done

#2D-SFS
#realSFS "${file_1}/Tuson_G0.chr${chr}.genic.saf.idx" "${file_1}/Tuson_G10.chr${chr}.genic.saf.idx" -fold 1 -r "chr${chr}" -P 8 > "${file_1}/Tuson_G0.Tuson_G10.chr${chr}.genic.sfs"

#Fst
realSFS fst index "${file_1}/Tuson_G0.chr${chr}.genic.saf.idx" "${file_1}/Tuson_G10.chr${chr}.genic.saf.idx" -sfs "${file_1}/Tuson_G0.Tuson_G10.chr${chr}.genic.sfs" \
-fstout "${file_1}/Tuson_G0.Tuson_G10.chr${chr}.genic.which1" -fold 1 -whichFst 1 -r "chr${chr}" -P 4

#Run it
realSFS fst stats2 "${file_1}/Tuson_G0.Tuson_G10.chr${chr}.genic.which1.fst.idx" -win 50000 -step 10000 -type 2 > "${file_1}/Tuson_G0.Tuson_G10.chr${chr}.genic.which1.fst.type2.Window.txt"
