# script to use previously created Rdata files with Granges objects
# containing candidate gene sites only, separated by annotation groups
# read in per-site thetas from angsd from one pop and one chromosome (specified in command-line arguments)
# keep only sites in candidate gene ranges
# partition sites into annotation groups and compute summary theta statistics for each gene and annotation group
# input are log-scaled thetas, output are UNSCALED theta means
# output a single summary file with gene and annotation group
# and also a mean value over all candidate genes
# this is set up to be executed on ceres cluster, each job run independently for each pop and chromosome

#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("GenomicRanges")
#BiocManager::install("GenomicFeatures")
#BiocManager::install('genomation')

library(genomation)
library(data.table)
library(GenomicRanges)
library(dplyr)
library(ggplot2)
library(tidyr)

#read in arguments from the command line
args = commandArgs(trailingOnly=TRUE)
pop = args[1]

#read in the Rdata with GRanges objects containing annotation ranges on current chromosome
load("/90daydata/holland/ebutoto/Ref/Granges.Candidate.Genes.Rdata")
#this will make available the following Granges objects:
#cds.cand.all, prom.cand.all, utr5.cand.all, utr3.cand.all, intron.cand.all


###############################################
#DEFINE FUNCTIONS
##############################################

#getThetasByRegion takes in the subset of theta values within a window and returns a data frame of results
#this will be theta summaries by gene/promoter/inter-genic regions within the window
getThetasInCandidates = function(chr, pop){
  
  #read in the theta values for each site in current pop and chr
  input_file = paste0(pop, "_chr", chr, ".thetas.txt.gz")
  thetas = fread(input_file)
  
  #turn thetas df into a genomic Ranges object
  #first drop the extra columns not computed because we don't have outgroup
  thetas = thetas[, 1:4]
  #convert thetas from log scale to unscaled
  thetas$Watterson = exp(thetas$Watterson)
  thetas$Pairwise = exp(thetas$Pairwise)
  
  all.thetas = makeGRangesFromDataFrame(thetas, keep.extra.columns = T, seqnames.field = "#Chromo", start.field = "Pos", end.field = "Pos" )

  #get thetas and number of sites within coding sequences
  thetas.cds = subsetByOverlaps(all.thetas, cds.cand.all)
  
  #get thetas and number of sites in promoters
  thetas.proms = subsetByOverlaps(all.thetas, prom.cand.all)

  #get thetas and number of sites within 5' UTRs
  thetas.utr5 = subsetByOverlaps(all.thetas, utr5.cand.all)
  
  #get thetas and number of sites within 3' UTRs
  thetas.utr3 = subsetByOverlaps(all.thetas, utr3.cand.all)
  
  #get thetas and number of sites within introns
  thetas.intron = subsetByOverlaps(all.thetas,intron.cand.all)
  
  return (list(cds= thetas.cds, prom = thetas.prom, utr5 = thetas.utr5, utr3 = thetas.utr3, intron = thetas.intron))
 }

###############################################

results.list = lapply(1:10, getThetasInCandidates) #this will generate a list of 10 (chrom), each with 5 elements which are the 5 annotation genomicRanges

#extract all genomicRanges of a particular annotation group into a new list by itself
cds.list = sapply(results.list, "[[", "cds")
prom.list = sapply(results.list, "[[", "prom")
utr3.list = sapply(results.list, "[[", "utr3")
utr5.list = sapply(results.list, "[[", "utr5")
intron.list = sapply(results.list, "[[", "intron")

#now combine over chromosomes each annotation region ranges for candidate genes 
cds.cand.all = do.call('c',cds.list)
cds.cand.df = as.data.frame(cds.cand.all)
cds.cand.df$Region = "cds"

prom.cand.all = do.call('c', prom.list)
prom.cand.df = as.data.frame(prom.cand.all)
prom.cand.df$Region = "prom"

utr3.cand.all = do.call('c', utr3.list)
utr3.cand.df = as.data.frame(utr3.cand.all)
utr3.cand.df$Region = 'utr3'

utr5.cand.all = do.call('c', utr5.list)
utr5.cand.df = as.data.frame(utr5.cand.all)
utr5.cand.df$Region = 'utr5'

intron.cand.all = do.call('c', intron.list)
intron.cand.df = as.data.frame(intron.cand.all)
intron.cand.df$Region = 'intron'


results.df = bind_rows(cds.cand.df, prom.cand.df, utr3.cand.df, utr5.cand.df, intron.cand.df)

summary.df = results.df |>
  group_by(Region) |>
  summarize(mean.Watterson = mean(Watterson, na.rm = T), mean.Pairwise = mean(Pairwise, na.rm = T), N = n())
summary.all.df = results.df |>
  summarize(mean.Watterson = mean(Watterson, na.rm = T), mean.Pairwise = mean(Pairwise, na.rm = T), N = n()) |>
  mutate(Region = "all")
final.df = rbind(summary.df, summary.all.df)

write.csv(results.df, file = paste0("Thetas_Candidate_Genes_", pop, ".csv"),
          row.names = F, quote = F)

write.csv(final.df, file = paste0("Theta_Summary_Candidate_Genes_", pop, ".csv"),
          row.names = F, quote = F)
}