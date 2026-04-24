#!/bin/bash
#BSUB -n 8
#BSUB -W 72:00
#BSUB -R "span[hosts=1]"
#BSUB -q gage
#BSUB -J Exp56_VEP
#BSUB -o Exp56_VEP_out.%J
#BSUB -e Exp56_VEP_err.%J

# NOTE! RUN THIS IN SHELL BEFORE SUBMITTING THE JOB!!
# conda activate /usr/local/usrapps/holland/jholland/perl_sort_naturally
# conda activate /usr/local/usrapps/holland/jholland/vep_env

cd /rsstu/users/j/jholland/holland/ebutoto/Step5_VEP

#sort the gff.gz file, convert the gff.gz file to bgzf format and make the index
#gunzip -k ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz
###bcftools sort ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3 -o ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.sort.gff3
###perl gff3sort.pl --precise ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3 > ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.sort.gff3
#sort -k1,1 -k4,4n ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3 > ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.sort.gff3
#bgzip -k ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.sort.gff3 -o ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.sort.gz
#zcat ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz  | bgzip -c > ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.bgz
#tabix  ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.sort.gz

vep -i Exp56_all_template.vcf.gz --fa ../Ref/Zm-B73-REFERENCE-NAM-5.0.fa  --gff  ../Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.sort.gz  -o Exp56_all_VEP.txt

