#!/bin/bash
# shell script to loop over populations and chromosomes
# submit a separate slurm job for each pop-generation

p=F252
for g in Early_G01 Early_G18 Early_G24 Late_G18 Late_G24
    do sbatch Thetas_Canidate_Genes.slurm $p $g
    done
done
