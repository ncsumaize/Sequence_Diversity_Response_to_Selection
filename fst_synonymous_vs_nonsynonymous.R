# script to use previously created Rdata files with Granges objects
# containing candidate gene sites only, separated by annotation groups
# and previously created VEP file with annotations for mis-sense vs synonymous sites within coding regions for all genes
# read in per-site Fst values from one pop, looping through all chromosomes
# compute mean Fst values for mis-sense vs synonymous sites and for all genes vs candidate genes only
# also compute the ratio of mis-sense to synonymous sites in coding regions for each data subset
# output an Fst summary file for one population 
# this is set up to be executed on ceres cluster, each job run independently for each pop but looping over chromosomes within a pop (so it will be a bit slow)

#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("GenomicRanges")
#BiocManager::install("GenomicFeatures")
#BiocManager::install('genomation')

library(GenomicRanges)
library(data.table)
library(dplyr)
library(tidyr)

#read in arguments from the command line
args = commandArgs(trailingOnly=TRUE)
pop = args[1] #string pop name
fst_root = args[2] # root of fst filenames

###############################################
#READ IN GRANGES AND VEP DATA FILES
##############################################

#read in the Rdata with GRanges objects containing annotation ranges on current chromosome
load("/90daydata/holland/ebutoto/Ref/Granges.Candidate.Genes.Rdata")
#this will make available the following Granges objects:
#cds.cand.all, prom.cand.all, utr5.cand.all, utr3.cand.all, intron.cand.all

#Read in the VEP file
vep = read.csv("/90daydata/holland/ebutoto/Step5_VEP/Exp56_VEP_synon_missense.csv") |>
  separate_wider_delim(Location, delim = ":", names = c("chr", "pos"), too_few = "align_start", too_many = "merge", cols_remove = F) |>
  mutate(pos = as.numeric(pos))

###############################################
#DEFINE FUNCTIONS
##############################################

#Function to take in Fst per site for one chromosome and one population, subset to the genic sites, associate with mis-sense vs synonymous annotations, return a list with a data frame for all genes, and a separate data frame for candidate genes only.
annotate_fst = function(fst.fname, candidate.gr = cds.cand.all, vep = vep, pop){
  #fst.fname is a file name with path for per-site fst for one chromosome and one population
  #candidate.gr is genomic ranges object giving intervals for coding sequences of genic coding sequences
  #vep is variant effect predictor data frame
  #pop is character string with population name
  
  #get the annotations for all genic sites
 current.chr = fread(fst.fname)
 colnames(current.chr) = c("chr", "pos", "num", "denom")
 current.chr = merge(current.chr, vep, by = c("chr", "pos")) |>
   mutate(Pop = pop) |>
   select(Pop, chr, pos, num, denom, Consequence)
 
  #subset the sites in candidate genes
 current.gr = makeGRangesFromDataFrame(current.chr, keep.extra.columns = T, seqnames.field = "chr", start.field = "Pos", end.field = "Pos" )
 current.cand.df = as.data.frame(subsetByOverlaps(current.gr, candidate.gr))

 return(list(all = current.chr, cand = current.cand.df))
}


#Make a function to apply the annotate_fst function to all sites, looping over chromosomes, and summarizing the mean Fst values over whole genome for candidate genes and all genes separately. 
#Return a list with two components, a data frame of N and Fst values for gene group and variant group, and a data frame with nonsynonymous to synonymous counts ratio for gene groups.

summary_fst = function(rootname, pop){
  fst_list = list()
for (c in 1:10){
 fn = paste0(rootname,  c, ".genic.persite.fst")
 fst_list[[c]] = annotate_fst(fn, cds.cand.all, vep, pop = "Ki14xCML254")}

fst_all_list = lapply(fst_list, `[[`, 'all')
fst_all_df = do.call(rbind, fst_all_list)

fst_cand_list = lapply(fst_list, `[[`, 'cand')
fst_cand_df = do.call(rbind, fst_cand_list)

fst_all_summary = fst_all_df |> 
  group_by(Consequence) |>
  summarize(sumNum = sum(num, na.rm = T),
            sumDenom = sum(denom, na.rm = T),
            N = n()) |>
  mutate(Pop = pop,
         Genes = "All",
         meanFst = sumNum/sumDenom) |>
  select(Pop, Genes, Consequence, N, meanFst)


fst_cand_summary = fst_cand_df |>
    group_by(Consequence) |>
  summarize(sumNum = sum(num, na.rm = T),
            sumDenom = sum(denom, na.rm = T),
            N = n()) |>
  mutate(Pop = pop,
         Genes = "Candidates",
         meanFst = sumNum/sumDenom) |>
  select(Pop, Genes, Consequence, N, meanFst)

fst_summary = bind_rows(fst_all_summary, fst_cand_summary)

return(fst_summary)
}

###############################################
#RUN FUNCTIONS
##############################################

fst_results = summary_fst(fst_root, pop)

write.csv(fst_results, paste0("/90daydata/holland/ebutoto/Step5_VEP/", pop, "_Fst_summary.csv"), row.names = F, quote = F)
