# script to use previously created Rdata files with Granges objects
# containing sites separated by annotation groups
# read in per-site thetas from angsd from one popo and one chromosome (specified in command-line arguments)
# step through 50kb windows by 10kb each time
# partition sites into annotation groups and compute summary theta statistics for each window and annotation group
# output a summary file by window and annotation group
# input are log-scaled thetas, output are UNSCALED theta means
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

read in arguments from the command line
args = commandArgs(trailingOnly=TRUE)
pop = args[1]
chr = args[2]


#read in the Rdata with GRanges objects containing annotation ranges on current chromosome
load(paste0("/90daydata/holland/ebutoto/Ref/Granges.Annos.Chr", chr, ".Rdata"))

#set the window size in bp
win = 50000
# set the window step size in bp
step = 10000

###############################################
#DEFINE FUNCTIONS
##############################################
#main function is to generate the window range, subset the thetas to that window, then call the theta by Region summary function
window.summary = function(start.pos, win.size){
  thetas.win = thetasGR[start(thetasGR) >= start.pos & start(thetasGR) < start.pos + win.size]
  current.results = getThetasByRegion(thetas.win, start.pos)
}

#getThetasByRegion takes in the subset of theta values within a window and returns a data frame of results
#this will be theta summaries by gene/promoter/inter-genic regions within the window
getThetasByRegion = function(thetas.win, start.pos){
  
  #get thetas and number of sites within coding sequences
  thetas.cds = subsetByOverlaps(thetas.win, cds.annos.curr)
  Watterson.cds = mean(mcols(thetas.cds)$Watterson)
  Pairwise.cds = mean(mcols(thetas.cds)$Pairwise)
  N.sites.cds = length(thetas.cds)
  
  #get thetas and number of sites in promoters
  thetas.proms = subsetByOverlaps(thetas.win, prom.annos.curr)
  Watterson.proms = mean(mcols(thetas.proms)$Watterson)
  Pairwise.proms = mean(mcols(thetas.proms)$Pairwise)
  N.sites.proms = length(thetas.proms)

  #get thetas and number of sites within 5' UTRs
  thetas.utr5 = subsetByOverlaps(thetas.win, utr5.annos.curr)
  Watterson.utr5 = mean(mcols(thetas.utr5)$Watterson)
  Pairwise.utr5 = mean(mcols(thetas.utr5)$Pairwise)
  N.sites.utr5 = length(thetas.utr5)
  
  #get thetas and number of sites within 3' UTRs
  thetas.utr3 = subsetByOverlaps(thetas.win, utr3.annos.curr)
  Watterson.utr3 = mean(mcols(thetas.utr3)$Watterson)
  Pairwise.utr3 = mean(mcols(thetas.utr3)$Pairwise)
  N.sites.utr3 = length(thetas.utr3)
  
  #get thetas and number of sites within introns
  thetas.intron = subsetByOverlaps(thetas.win, intron.annos.curr)
  Watterson.intron = mean(mcols(thetas.intron)$Watterson)
  Pairwise.intron = mean(mcols(thetas.intron)$Pairwise)
  N.sites.intron = length(thetas.intron)
  
  #get thetas and number of sites OUTSIDE genes and promoters ('intergenic')
  thetas.inter = subsetByOverlaps(thetas.win, gene.prom.annos.curr, invert = T)
  Watterson.inter = mean(mcols(thetas.inter)$Watterson)
  Pairwise.inter = mean(mcols(thetas.inter)$Pairwise)
  N.sites.inter = length(thetas.inter)
  
  #add results into data.frame
  current.results = data.frame(Pop = pop, Chr = chr, Window_start = start.pos, Region = c("prom", "utr5", "cds", "utr3", "intron", "inter"),
                               Watterson = c(Watterson.proms, Watterson.utr5, Watterson.cds, Watterson.utr3, Watterson.intron, Watterson.inter),
                               Pairwise = c(Pairwise.proms, Pairwise.utr5, Pairwise.cds, Pairwise.utr3, Pairwise.intron, Pairwise.inter),
                               N.sites = c(N.sites.proms, N.sites.utr5, N.sites.cds, N.sites.utr3, N.sites.intron,N.sites.inter))
  }

###############################################


###############################################
# APPLY SUMMARY FUNCTION TO WINDOWS
###############################################
# make empty list to collect results
thetas.by.region.list = list()

#read in the theta values for each site in current pop and chr
input_file = paste0(pop, "_chr", chr, ".thetas.txt.gz")
thetas = fread(input_file)
     
#turn thetas df into a genomic Ranges object
#first drop the extra columns not computed because we don't have outgroup
thetas = thetas[, 1:4]
#convert thetas from log scale to unscaled
thetas$Watterson = exp(thetas$Watterson)
thetas$Pairwise = exp(thetas$Pairwise)
    
thetasGR = makeGRangesFromDataFrame(thetas, keep.extra.columns = T, seqnames.field = "#Chromo", start.field = "Pos", end.field = "Pos" )

#identify max position on current chromosome
max.pos = max(thetas$Pos)
#generate vector of window start positions
starts = seq.int(1, max.pos, by = step)
 
#apply main function to the starting positions indicated in starts
thetas.by.region.list[[paste0(pop, "_chr", chr)]] = lapply(starts, FUN = function(x) window.summary(x, win.size = win))

###############################################
    
###############################################
# PUT RESULTS INTO A DATA FRAME AND WRITE OUT
###############################################

# do.call rbind of all the data frames within the list
results.df = do.call(rbind, thetas.by.region.list[[1]])

write.csv(results.df, file = "Thetas_by_chrom_region_", pop, "_", chr, ".csv",
         row.names = F, quote = F)

