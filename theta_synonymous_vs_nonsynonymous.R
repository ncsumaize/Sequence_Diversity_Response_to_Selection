# script to use previously created Rdata files with Granges objects
# containing candidate gene sites only, separated by annotation groups
# and previously created VEP file with annotations for mis-sense vs synonymous sites within coding regions for all genes
# read in per-site theta pairwise values from one pop and generation, looping through all chromosomes
# compute mean (unscaled!) theta values for mis-sense vs synonymous sites and for all genes vs candidate genes only
# output a theta summary file for one population/generation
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
gen = args [2] #STRING NAME OFGENERATION
tp_root = args[3] # root of theta filenames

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

#Function to take in Fst per site for one chromosome and one population, subset to the genic sites, associate with mis-sense vs synonymous annotations, 
#return a data frame for summaries grouped by all genes/candidate genes and mis-sense/synonymous.
annotate_thetas = function(theta.fname, candidate.gr = cds.cand.all, vep = vep, pop, gen){
  #fst.fname is a file name with path for per-site thetas for one population and generation
  #candidate.gr is genomic ranges object giving intervals for coding sequences of genic coding sequences
  #vep is variant effect predictor data frame
  #pop is character string with population name
  #gen is character string with generation name
  
  current.chr = fread(theta.fname)
  colnames(current.chr)[1:4] = c("chr", "pos", "logW", "logP")
  current.chr = current.chr |>
  mutate(Pairwise = exp(logP),
         Pop = pop,
         Gen = gen) |>
  select(Pop, Gen, chr, pos, Pairwise)
  
  thetas.all = merge(vep, current.chr, by = c("chr", "pos"))
  
    #subset the sites in candidate genes
  current.gr = makeGRangesFromDataFrame(thetas.all, keep.extra.columns = T, seqnames.field = "chr", start.field = "Pos", end.field = "Pos" )
  current.cand.df = as.data.frame(subsetByOverlaps(current.gr, candidate.gr))

  return(list(all = thetas.all, cand = current.cand.df))
}

#Make a function to apply the annotate_thetas function to all sites, looping over chromosomes, and summarizing the mean theta pairwise values over whole genome for candidate genes and all genes separately. 
#Return a data frame of N and mean theta values for gene group and variant group

summary_tP = function(rootname, pop, gen){
  tP_list = list()
for (c in 1:10){
 fn = paste0(rootname,  c, ".thetas.txt.gz")
 tP_list[[c]] = annotate_thetas(fn, cds.cand.all, vep, pop = pop, gen = gen)}

tP_all_list = lapply(tP_list, `[[`, 'all')
tP_all_df = do.call(rbind, tP_all_list)

tP_cand_list = lapply(tP_list, `[[`, 'cand')
tP_cand_df = do.call(rbind, tP_cand_list)

tP_all_summary = tP_all_df |> 
  group_by(Consequence) |>
  summarize(mean_tP = mean(Pairwise, na.rm = T),
            N = n()) |>
  mutate(Pop = pop,
         Gen = gen,
         Genes = "All") |>
  select(Pop, Gen, Genes, Consequence, N, mean_tP)


tP_cand_summary = tP_cand_df |>
    group_by(Consequence) |>
  summarize(mean_tP = mean(Pairwise, na.rm = T),
            N = n()) |>
  mutate(Pop = pop,
         Gen = gen,
         Genes = "Candidates") |>
  select(Pop, Gen, Genes, Consequence, N, mean_tP)

tP_summary = bind_rows(tP_all_summary, tP_cand_summary)

return(tP_summary)
}

###############################################
#RUN FUNCTIONS
##############################################

tP_results = summary_tP(tp_root, pop, gen)

write.csv(tP_results, paste0("/90daydata/holland/ebutoto/Step5_VEP/", pop, "_", gen, "thetaP_summary.csv"), row.names = F, quote = F)
