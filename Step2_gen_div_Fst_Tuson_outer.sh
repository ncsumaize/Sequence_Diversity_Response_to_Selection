#!/bin/bash

#Supply the main folder
file_1="/share/holland/ebutoto/Exp56/Step2_Diversity/Tuson/"

#For each value of chr
for chr in 1 2 3 4 5 6 7 8 9 10
do
echo "Processing chr${chr}"
bsub -n 4 -W 24:00 -R "span[hosts=1]" -q gage -o Step2_Fst_Ki14xCML254_chr${chr}.genic.which1.out.txt -e Step2_Fst_Ki14xCML254_chr${chr}.genic.which1.out.txt \
 "${file_1}/Step2_gen_div_Fst_Tuson_inner.sh" $chr
done
