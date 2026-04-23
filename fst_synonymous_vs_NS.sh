#!/bin/bash
# shell script to loop over populations 
# submit a separate slurm job for each population

sbatch -A holland fst_synonymous_vs_NS.slurm Ki14xCML254 /90daydata/holland/ebutoto/Step2_Diversity/Ki14xCML254/Early_G1.Early_G11.chr

sbatch -A holland fst_synonymous_vs_NS.slurm Suwan-1 /90daydata/holland/ebutoto/Step2_Diversity/Suwan-1/Suwan-1_G0.Suwan-1_G5.chr

sbatch -A holland fst_synonymous_vs_NS.slurm TropicS /90daydata/holland/ebutoto/Step2_Diversity/TropicS/TropicS_G0.TropicS_G3.chr

sbatch -A holland fst_synonymous_vs_NS.slurm Tuson /90daydata/holland/ebutoto/Step2_Diversity/Tuson/Tuson_G0.Tuson_G10.chr
