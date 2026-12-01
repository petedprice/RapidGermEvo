#Packages#
library(vcfR)
library(tidyverse)
library(igraph)
library(gplots)
library(ggpubr)
library(boot)
library(Seurat)
library(edgeR)
library(colorspace)
library(cowplot)
library(glmmTMB)
library(GenomicRanges)
library(GenomicFeatures)
library(rtracklayer)
library(fitdistrplus)
library(univariateML)
library(lme4)
library(emmeans)
rm(list = ls())

load("data/popgen_stats.RData")
omegas <- read.csv("data/all_sp_omega_genes.csv") %>% 
  filter(species == 'duck')
#MKT test#
z_tmp <- import('data/genome_files/gffs/Anas_platyrhynchos.gff') %>% as.data.frame() 
chr <- z_tmp %>% dplyr::select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
z <- z_tmp %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(length = end-start) 

grz <- GRanges(seqnames = z$chromosome,
               ranges = IRanges(start = z$start, end = z$end),
               gene = z$gene)



read_pop_gen_func <- function(folder, path = 'data/pixy/'){
  splits =str_split(folder, "_") %>% .[[1]]
  fold = splits[1]
  contig = paste0(splits[2], "_", splits[3])
  
  pi <- read.table(paste0(path, folder, "/", 'pixy_pi.txt'), header = T)
  tajD <- read.table(paste0(path, folder, "/", 'pixy_tajima_d.txt'), header = T)
  wattheta <- read.table(paste0(path, folder, "/", 'pixy_watterson_theta.txt'), header = T)
  
  out <- merge(pi, tajD) %>% 
    merge(wattheta) %>% 
    mutate(site = fold)
  return(out)
}

popgen_stats <- lapply(list.files("data/pixy/"), read_pop_gen_func) %>% 
  bind_rows() %>% 
  dplyr::rename(seqnames = chromosome, 
                start = window_pos_1,
                end = window_pos_2) %>% 
  merge(z) %>% 
  group_by(gene) %>% 
  mutate(n = sum(site %in% c("zfold", "ffold"))) %>% 
  mutate(piNpiS = ifelse(
    n == 2, avg_pi[site == 'zfold']/avg_pi[site == 'ffold'], NA)) 











x <- list.files("data/SNPEFF_PC/", full.names = T)[1]





MKTs <- lapply(list.files("data/SNPEFF_PC/", full.names = T), function(x){
  print(x)
  vcf <- read.vcfR(x)
  
  class <- lapply(vcf@fix[,8], function(x){
    x %>% str_split("\\|", simplify = T) %>% .[,2] %>% 
      return()
  }
  ) %>% unlist()
  
  pos <- vcf@fix[,2] %>% as.numeric()
  chr = vcf@fix[1,1] %>% gsub("chr", "", .)
  gt <- extract.gt(vcf) %>% as.data.frame()
  gt$missing <- rowSums(is.na(gt))/ncol(gt)
  status <- gt$missing >= 0.1
  table(status)
  status[status == T] <- "Remove"
  status[status == F] <- "Keep"
  names(status) <- NULL
  biallelic <- !grepl(",", vcf@fix[,5]) 
  
  maf <- maf(vcf)
  
  print(chr)
  chrs <- rep(chr, length(biallelic))
  names(chrs) <- NULL
  data = data.frame(pos = pos, chromosome = chrs, class = class, missing_data = status, MAF = maf[,'Frequency'], 
                    biallelic = biallelic) %>% 
    filter(missing_data == "Keep") %>% 
    filter(MAF >= 0.05) %>% 
    filter(biallelic == T) %>% 
    filter(grepl('missense_variant', class) | grepl('synonymous_variant', class))
  gr1 <- GRanges(seqnames = data$chromosome,
                 ranges = IRanges(start = data$pos, end = data$pos),
                 class = data$class)
  
  hits <- findOverlaps(gr1, grz)
  result <- cbind(data[queryHits(hits), ],
                  z[subjectHits(hits), ])
  
  MKT1 <- result[,-2] %>% 
    group_by(gene) %>% 
    reframe(Pn = sum(grepl('missense_variant', class)), 
            Ps = sum(grepl('synonymous_variant', class))) %>% 
    merge(omegas, by = 'gene') %>% 
    mutate(NI = (Pn/Ps)/(NdN/SdS)) %>% 
    group_by(gene)
  if(nrow(MKT1) > 0){
    MKT2 <- MKT1 %>% 
      mutate(fisherp = fisher.test(matrix(data = c(Pn,Ps,NdN,SdS), nrow = 2))$p.value, 
             cont_count = min(c(colSums(matrix(data = c(Pn,Ps,NdN,SdS), nrow = 2)), 
                                rowSums(matrix(data = c(Pn,Ps,NdN,SdS), nrow = 2)))))
    return(MKT2)
    print("done")
  } else {
    MKT2 <- MKT1 %>% 
      mutate(fisherp = NA)
    print('done')
    return(MKT2)
  }
  
}) %>% 
  bind_rows()

MKTs <- MKTs %>% 
  ungroup() %>% 
  mutate(DoS = (NdN/(NdN+SdS)) - (Pn/(Pn+Ps))) %>% 
  mutate(fisherp_fdr = p.adjust(fisherp), method = 'fdr') %>% 
  mutate(sel = 
           ifelse(DoS <= -0.1, "relaxed selection", 
                  ifelse(DoS > 0.1, "positive selection", 'neutral')))


popgen_mkt <- merge(MKTs, popgen_stats, all = T, by = 'gene')




save(file = 'data/POPGEN_MKT.RData', popgen_mkt, MKTs, popgen_mkt)




