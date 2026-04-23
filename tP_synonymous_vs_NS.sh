#!/bin/bash
# shell script to loop over populations 
# submit a separate slurm job for each population and generation

#sbatch -A holland tP_synonymous_vs_NS.slurm Ki14xCML254 Early_G1 /90daydata/holland/ebutoto/Step2_Diversity/Ki14xCML254/Thetas_Windows_Anno/Early_G1_chr

#sbatch -A holland tP_synonymous_vs_NS.slurm Ki14xCML254 Early_G11 /90daydata/holland/ebutoto/Step2_Diversity/Ki14xCML254/Thetas_Windows_Anno/Early_G11_chr

#sbatch -A holland tP_synonymous_vs_NS.slurm Suwan-1 G_0 /90daydata/holland/ebutoto/Step2_Diversity/Suwan-1/Thetas_Windows_Anno/Suwan-1_G0_chr

#sbatch -A holland tP_synonymous_vs_NS.slurm Suwan-1 G_5 /90daydata/holland/ebutoto/Step2_Diversity/Suwan-1/Thetas_Windows_Anno/Suwan-1_G5_chr

sbatch -A holland tP_synonymous_vs_NS.slurm TropicS G_0 /90daydata/holland/ebutoto/Step2_Diversity/TropicS/Thetas_Windows_Anno/TropicS_G0_chr

sbatch -A holland tP_synonymous_vs_NS.slurm TropicS G_3 /90daydata/holland/ebutoto/Step2_Diversity/TropicS/Thetas_Windows_Anno/TropicS_G3_chr

sbatch -A holland tP_synonymous_vs_NS.slurm Tuson G_0 /90daydata/holland/ebutoto/Step2_Diversity/Tuson/Thetas_Windows_Anno/Tuson_G0_chr

sbatch -A holland tP_synonymous_vs_NS.slurm Tuson G_10 /90daydata/holland/ebutoto/Step2_Diversity/Tuson/Thetas_Windows_Anno/Tuson_G10_chr
