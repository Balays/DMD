
## Import Libraries

library(tidyverse)
library(ggpubr)
library(factoextra)
library(FactoMineR)
library(ggrepel)
library(phyloseq, quietly = T)
library(DESeq2)
library(data.table)
library(ggsci)
library(hrbrthemes)
library(ggh4x)
library(RColorBrewer)
library(stringr); library(stringi)
library("ape")
library("ggtree")
library(Biostrings)
library(dplyr)
library(UpSetR)
library(ComplexHeatmap)
library(genefilter)
library(viridis)

## Import own functions -->> SET PATH !!!
misc.dir    <- 'C:/GitHub/Rlyeh/R'
minitax.dir <- 'C:/GitHub/minitax/R'

if (.Platform$OS.type!="windows") {

  misc.dir  <- paste0('/mnt/', gsub(':', '/', tolower(gsub('/.*', '', misc.dir))),
                      stri_replace_first_regex(misc.dir, '.*:\\/', '')
  )

  minitax.dir  <- paste0('/mnt/', gsub(':', '/', tolower(gsub('/.*', '', minitax.dir))),
                         stri_replace_first_regex(minitax.dir, '.*:\\/', '')
  )

}

for(f in list.files(misc.dir,    '*.R', full.names = T)) { try({message(f); source(f)}) }
for(f in list.files(minitax.dir, '*.R', full.names = T)) { try({message(f); source(f)}) }

bam.flags           <- fread(paste0(misc.dir, '/bam.flags.tsv'))
gff_compare_classes <- fread(paste0(misc.dir, '/gff_compare.txt'))
nproc <- 32


#### IMPORT KRAKEN2 OUTPUTS #####

ranks <- c('superkingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species')

#krona.files <- list.files('sourmash_NCBI', '.k31.kreport.txt', full.names = T)

sampdat.all = data.frame(#platform=c('MySeq', 'NovaSeq', 'ONT'),
                         #host ='',
                         Vregion='WGS',
                         workflow='kraken2',
                         #method='k31',
                         db='kraken2_standard')

indir <- 'D:/data/Gemini/DMD/DMD_Illumina_WGS/DMD_WGS_merged_trimmed_host_filtered_kraken2'
#krona.files <- 'D:/data/Gemini/DMD/DMD_Illumina_WGS/DMD_WGS_merged_trimmed_host_filtered_kraken2_ViralDB/DMD_0_AF1_201015_krona.txt'; i <- 1
krona.files  <- list.files(indir, pattern = '*_krona.txt', full.names = T, recursive = T)
krona.files  <- grep('all_ranks', krona.files, value = T, invert = T)

#i <- 1
#krona <- read_lines(krona.files[i])
#krona <- fread(krona.files[i], fill=TRUE, na.strings = '')
#kreport <- fread('D:/data/Gemini/DMD/DMD_Illumina_WGS/DMD_WGS_merged_trimmed_host_filtered_kraken2/DMD_0_AF1_201015_unmapped_kreport.tsv', fill=TRUE, na.strings = '')

ps  <- import.krona.files(indir = indir, krona.files = krona.files, sampdat.all = sampdat.all, ranks = ranks)

taxtab  <- data.frame(ps@tax_table)
otutab  <- data.frame(ps@otu_table)
sampdat <- data.frame(ps@sam_data)


## FORMATTING ---

### Fix sample names
sampdat$sample <- gsub('_unmapped', '', sampdat$sample)
rownames(sampdat) <- sampdat$sample
ps@sam_data <- sample_data(sampdat)
sample_names(ps) <- sampdat$sample

taxtab  <- data.frame(ps@tax_table)
otutab  <- data.frame(ps@otu_table)
sampdat <- data.frame(ps@sam_data)

### Fix rank order -->> should be in import.krona.files function!
taxtab  <- taxtab[, ranks]

ps <- phyloseq(otu_table(as.matrix(otutab), taxa_are_rows = T),
               tax_table(as.matrix(taxtab)),
               sample_data(sampdat))



ps.kraken2 <- ps

ps.data <- dt.from.ps(ps,
                      glom_taxa=F, i=NA, t=NA, ignore_lineage = T, keep.all=T,
                      melt = T, glom_samples = F, summarise.samples = NULL, by.var = 'sample')

#### SAVE KRAKEN2 OUTPUTS #####

saveRDS(ps.kraken2, 'DMD_Illumina_WGS_kraken2_standard_PS.rds')







