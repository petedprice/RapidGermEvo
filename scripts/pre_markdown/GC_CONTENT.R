rm(list = ls())
library(seqinr)
library(tidyverse)
library(rtracklayer)
library(ggpubr)
library(lme4)
library(coRdon)
trans=read.fasta("data/genom_files/Anas_platyrhynchos.cds_longest.fna")
z_tmp <- import('data/gffs/Anas_platyrhynchos.gff') %>% as.data.frame() 
load("data/DGE_data_har.RData")
chr <- z_tmp %>% dplyr::select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
z <- z_tmp %>% 
  dplyr::select(ID, gene, seqnames, start, end, protein_id) %>% 
  group_by(gene, seqnames, ID) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(length = end-start) %>% 
  dplyr::select(gene, ID, chr, chromosome) %>% unique()

bt <- z_tmp %>% 
  dplyr::select(gene, gene_biotype) %>% unique() %>% 
  filter(!is.na(gene_biotype))
z <- merge(z, bt)

check_cds <- function(x){
  x <- tolower(x)
  length=length(x)%%3==0
  start= paste(x[1:3], collapse = "") == "atg"
  tmpl = length(x)
  stop=paste(x[(tmpl-2):tmpl], collapse = "") %in% c("taa", "tag", "tga")
  return(length*start*stop ==1)
}
keep <- lapply(trans, check_cds)
trans = trans[unlist(keep)]

trans_lengths <- lapply(trans, length) %>% 
  as.data.frame() %>% t() %>% as.data.frame() %>% 
  mutate(ID = gsub("rna.", "rna-", row.names(.))) %>% 
  mutate(ID = gsub("id.", "id-", ID)) %>% 
  dplyr::rename(length = V1)

codons <- expand.grid(rep(list(c("a", "t", "c", "g")), 3)) %>% 
  do.call(paste0, .)

GC_content = lapply(trans, function(x){
  tmp <- table(x)
  third_pos_tmp <- table(x[seq(3,length(x),3)])
  GC = sum(tmp[c("g", "c")])/sum(tmp)
  GC3 = sum(third_pos_tmp[c("g", "c")])/sum(third_pos_tmp)
  
  return(data.frame(GC = GC, GC3 = GC3, ID = attr(x, "name")))
}) %>% bind_rows() %>% 
  merge(z, by = 'ID', all.x = T)


##ENC##
cT <- codonTable(readSet(file = "data/genom_files/Anas_platyrhynchos.cds_longest.fna"))

encs<- ENC(cT)
seqs <- cT@ID

ENC <- data.frame(ENC = encs, seq = seqs) %>% 
  mutate(ID = str_split(seq, " ", simplify = T)[,1])
head(ENC)
head(GC_content)

CAI <- CAI(cT, ref)

CAI

GC_content <- merge(GC_content, ENC)


save(GC_content, file = 'data/GC_content.RData')

##########################################################################




