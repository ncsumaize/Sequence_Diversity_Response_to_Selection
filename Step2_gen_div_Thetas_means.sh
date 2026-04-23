#!/bin/bash
#BSUB -n 4
#BSUB -W 2:00
#BSUB -R "span[hosts=1]"
#BSUB -J Thetas_mean
#BSUB -o Exp56_Thetas_mean_out.%J
#BSUB -e Exp56_Thetas_mean_err.%J


#I created an R script to get mean thetas for each subpopulation
#Here I will loop throug various populations and get means

#Rscript
file_1="/share/holland/ebutoto/Exp56/Step2_Diversity/Step2_Thetas.R"

#F252
#List the correct directories for each population
dir_1="/share/holland/ebutoto/Exp56/Step2_Diversity/F252/"
for pop in Early_G01 Early_G18 Early_G24 Late_G18 Late_G24
do
input_file="${dir_1}"/$pop'.thetasWindow.gz.pestPG'

#Run R
Rscript "${file_1}" "$input_file"
done

#MBS
#List the correct directories for each population
dir_2="/share/holland/ebutoto/Exp56/Step2_Diversity/MBS/"
for pop in Early_G01 Early_G18 Early_G24 Late_G18 Late_G24
do
input_file="${dir_2}"/$pop'.thetasWindow.gz.pestPG'
#Run R
Rscript "${file_1}" "$input_file"
done

#Suwan-1
#List the correct directories for each population
dir_3="/share/holland/ebutoto/Exp56/Step2_Diversity/Suwan-1/"
for pop in Suwan-1_G0 Suwan-1_G5
do
input_file="${dir_3}"/$pop'.thetasWindow.gz.pestPG'
#Run R
Rscript "${file_1}" "$input_file"
done

#TropicS
#List the correct directories for each population
dir_4="/share/holland/ebutoto/Exp56/Step2_Diversity/TropicS/"
for pop in TropicS_G0 TropicS_G3
do
input_file="${dir_4}"/$pop'.thetasWindow.gz.pestPG'
#Run R
Rscript "${file_1}" "$input_file"
done

#Tuson
#List the correct directories for each population
dir_5="/share/holland/ebutoto/Exp56/Step2_Diversity/Tuson/"
for pop in Tuson_G0 Tuson_G10
do
input_file="${dir_5}"/$pop'.thetasWindow.gz.pestPG'
#Run R
Rscript "${file_1}" "$input_file"
done

#K14xCML254
#List the correct directories for each population
dir_6="/share/holland/ebutoto/Exp56/Step2_Diversity/Ki14xCML254/"
for pop in Early_G1 Early_G3 Early_G5 Early_G9 Early_G11 Late_G1 Late_G3
do
input_file="${dir_6}"/$pop'.thetasWindow.gz.pestPG'
#Run R
Rscript "${file_1}" "$input_file"
done

