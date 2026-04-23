#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("GenomicRanges")
#BiocManager::install("GenomicFeatures")
#BiocManager::install('genomation')

library(genomation)
library(GenomicRanges)

#read the maize B73 v5 annotations
annos = gffToGRanges("Z:/ebutoto/Ref/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz")

#make disjoint annotation Granges objects
#each position can be included in only one annotation class. 
#If they are included in more than one in the original GFF,
#Assign them to a single class in priority order:
#1. CDS, 2. promoter, 3. 5' utr, 4. 3' utr, 5. intron, 6. intergenic
cds.annos = annos[mcols(annos)$type == "CDS",]

gene.annos = annos[mcols(annos)$type == "gene",]
prom.annos = promoters(gene.annos, upstream=2000, downstream=0, use.names=TRUE)
prom.annos = GenomicRanges::setdiff(prom.annos, cds.annos, ignore.strand = F)

utr5.annos = annos[mcols(annos)$type == "five_prime_UTR",]
utr5.annos = GenomicRanges::setdiff(utr5.annos, cds.annos, ignore.strand = F)
utr5.annos = GenomicRanges::setdiff(utr5.annos, prom.annos, ignore.strand = F)

utr3.annos = annos[mcols(annos)$type == "three_prime_UTR",]
utr3.annos = GenomicRanges::setdiff(utr3.annos, cds.annos, ignore.strand = F)
utr3.annos = GenomicRanges::setdiff(utr3.annos, prom.annos, ignore.strand = F)
utr3.annos = GenomicRanges::setdiff(utr3.annos, utr5.annos, ignore.strand = F)

exon.annos = annos[mcols(annos)$type == "exon",]
intron.annos = GenomicRanges::setdiff(gene.annos, exon.annos, ignore.strand = F)
intron.annos = GenomicRanges::setdiff(intron.annos, cds.annos, ignore.strand = F)
intron.annos = GenomicRanges::setdiff(intron.annos, prom.annos, ignore.strand = F)
intron.annos = GenomicRanges::setdiff(intron.annos, utr5.annos, ignore.strand = F)
intron.annos = GenomicRanges::setdiff(intron.annos, utr3.annos, ignore.strand = F)

#make gene.prom.annos which will include both gene and promoter regions
#will use this in the Thetas_Windows_Anno_regions.R script to define intergenic sites 
#as any sites not in the gene.prom.annos Granges
gene.prom.annos = GenomicRanges::union(gene.annos,prom.annos)


#Loop over chromosomes, subsetting the Granges objects and saving all of them to an Rda for that chromosome
for (c in 1:10){
  chr = paste0("chr", c)
  cds.annos.curr = cds.annos[seqnames(cds.annos) == chr,]
  prom.annos.curr = prom.annos[seqnames(prom.annos) == chr,]
  utr5.annos.curr = utr5.annos[seqnames(utr5.annos) == chr,]
  utr3.annos.curr = utr3.annos[seqnames(utr3.annos)== chr,]
  intron.annos.curr = intron.annos[seqnames(intron.annos)== chr,]
  gene.prom.annos.curr = gene.prom.annos[seqnames(gene.prom.annos) == chr,]
  save(cds.annos.curr, prom.annos.curr, utr5.annos.curr, utr3.annos.curr, intron.annos.curr, gene.prom.annos.curr, file = paste0("Z:/ebutoto/Ref/Granges.Annos.Chr", c, ".Rdata"))
  rm(prom.annos.curr, cds.annos.curr, utr5.annos.curr, utr3.annos.curr, intron.annos.curr, gene.prom.annos.curr)
  }


