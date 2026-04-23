#script to take previously existing genomic ranges objects created for all maize genes
#read in candidate gene info
#subset the genomic ranges to only the candidate genes
#output R objects with the candidate genomic ranges only

#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("GenomicRanges")
#BiocManager::install("GenomicFeatures")
#BiocManager::install('genomation')

library(GenomicRanges)

#read in the candidate gene info, convert to genomicRanges
candy = read.csv("Z:/ebutoto/Ref/Flowering_genes_list.csv", header = T)
candRanges = makeGRangesFromDataFrame(candy, keep.extra.columns = T)

# function to read in the existing genomicRanges for all genes and subset to only those ranges overlapping the candidate genes
subset.thetas = function(c, candidate.ranges = candRanges){
  #c is a chromosome number 1 to 10
  #candidate.ranges is a genomicRanges object for candidate genes only
  
  #read in the genomic ranges for all genes on chromosome c 
  load(paste0("Z:/ebutoto/Ref/Granges.Annos.Chr", c, ".Rdata"))
  #this will bring into memory Granges objects for current chromosome partitioned by annotation
  #cds.annos.curr, prom.annos.curr, utr5.annos.curr, utr3.annos.curr, intron.annos.curr
  
  #keep only the genomic ranges on current chromosome overlapping the candidate genes
  cds.cand = subsetByOverlaps(cds.annos.curr, candidate.ranges, ignore.strand = T)
  prom.cand = subsetByOverlaps(prom.annos.curr, candidate.ranges, ignore.strand = T)
  utr5.cand = subsetByOverlaps(utr5.annos.curr, candidate.ranges, ignore.strand = T)
  utr3.cand = subsetByOverlaps(utr3.annos.curr, candidate.ranges, ignore.strand = T)
  intron.cand = subsetByOverlaps(intron.annos.curr, candidate.ranges, ignore.strand = T)
  
  return (list(cds= cds.cand, prom = prom.cand, utr5 = utr5.cand, utr3 = utr3.cand, intron = intron.cand))
}

results.list = lapply(1:10, subset.thetas) #this will generate a list of 10 (chrom), each with 5 elements which are the 5 annotation genomicRanges

#extract all genomicRanges of a particular annotation group into a new list by itself
cds.list = sapply(results.list, "[[", "cds")
prom.list = sapply(results.list, "[[", "prom")
utr3.list = sapply(results.list, "[[", "utr3")
utr5.list = sapply(results.list, "[[", "utr5")
intron.list = sapply(results.list, "[[", "intron")

#now combine over chromosomes each annotation region ranges for candidate genes 
cds.cand.all = do.call('c',cds.list) 
prom.cand.all = do.call('c', prom.list)
utr3.cand.all = do.call('c', utr3.list)
utr5.cand.all = do.call('c', utr5.list)
intron.cand.all = do.call('c', intron.list)

save(cds.cand.all, prom.cand.all, utr5.cand.all, utr3.cand.all, intron.cand.all, file = "Z:/ebutoto/Ref/Granges.Candidate.Genes.Rdata")


  
