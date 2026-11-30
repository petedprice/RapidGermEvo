library(seqinr)
library(tidyverse)
library(rtracklayer)
library(ggpubr)
library(lme4)
library(coRdon)
library(GenomicRanges)


#Annotation data 
#Mallard
z_tmpm_gr <- import('data/genome_files/gffs/Anas_platyrhynchos.gff')
z_tmpm <- z_tmpm_gr %>% as.data.frame()
chr <- z_tmpm %>% select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
z_tmp2 <- z_tmpm %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(chr = ifelse(chromosome %in% c(11:100), "microA", chr)) %>% 
  mutate(length = end-start)


#Guineafowl
z_tmpn_gr <- import('data/genome_files/gffs/Numida_meleagris.gff') 
z_tmpn <-  z_tmpn_gr %>% as.data.frame()
chr <- z_tmpn %>% select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
zn_tmp2 <- z_tmpg %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(chr = ifelse(chromosome %in% c(11:100), "microA", chr)) %>% 
  mutate(length = end-start)

#Pheasant
z_tmpp_gr <- import('data/genome_files/gffs/Phasianus_colchicus.gff') 
z_tmpp <-  z_tmpp_gr %>% as.data.frame()
chr <- z_tmpp %>% select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
zp_tmp2 <- z_tmpp %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(chr = ifelse(chromosome %in% c(11:100), "microA", chr)) %>% 
  mutate(length = end-start)

z_tmps <- list(duck = z_tmpm, 
               guineafowl = z_tmpn, 
               pheasant = z_tmpp)

z_tmps_gr <- list(duck = z_tmpm_gr, 
               guineafowl = z_tmpn_gr, 
               pheasant = z_tmpp_gr)

species <- c("Anas_platyrhynchos", "Numida_meleagris", "Phasianus_colchicus")
names(species) <- c("duck", "guineafowl", 'pheasant')
### GC content 

GC_ENC_all <- lapply(names(species), function(sp){
  
  fasta_file = paste0("data/genome_files/fastas/", species[sp], ".cds_longest.fna")
  trans=read.fasta(fasta_file)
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
    dplyr::rename(longest_trans_length = V1)
  
  GC_content = lapply(trans, function(x){
    tmp <- table(x)
    third_pos_tmp <- table(x[seq(3,length(x),3)])
    GC = sum(tmp[c("g", "c")])/sum(tmp)
    GC3 = sum(third_pos_tmp[c("g", "c")])/sum(third_pos_tmp)
    
    return(data.frame(GC = GC, GC3 = GC3, ID = attr(x, "name")))
  }) %>% bind_rows() %>% 
    merge(z_tmps[[sp]][,c("ID", "gene")] %>% unique(), by = 'ID', all.x = T)
  
  ##ENC##
  cT <- codonTable(readSet(file = fasta_file))
  
  encs<- ENC(cT)
  seqs <- cT@ID
  
  ENC <- data.frame(ENC = encs, seq = seqs) %>% 
    mutate(ID = str_split(seq, " ", simplify = T)[,1])
  
  GC_ENC <- merge(GC_content, ENC) %>% 
    mutate(species = sp) %>% 
    merge(trans_lengths)
  return(GC_ENC)
}) %>% bind_rows()


##########################################################################


get_gene_exon_stats <- function(sp){
  gr <- z_tmps_gr[[sp]]
  ex <- gr[gr$type == "exon"]
  ex$gene <- unlist(ex$gene)   # in case gene is a CharacterList; drop if already atomic
  
  # split exons by gene, collapse overlaps within each gene, independently per gene
  by_gene <- split(ex, ex$gene)
  reduced <- reduce(by_gene)   # GRangesList, one reduced (non-overlapping) set per gene
  
  data.frame(
    gene          = names(reduced),
    n_exons       = elementNROWS(reduced),        # count AFTER collapsing overlaps
    exonic_length = sum(width(reduced)), 
    species = sp# width() is already end-start+1, no off-by-one
  )
}


exons_lengths <- lapply(names(z_tmps_gr), get_gene_exon_stats) %>% 
  bind_rows()
row.names(exons_lengths) <- NULL

#########################################################################

GC_cols <- c("GC", "GC3", 'gene', "ENC", "species", "longest_trans_length")
z <- z_tmp2 %>% merge(exons_lengths[exons_lengths$species == 'duck',]) %>% 
  merge(GC_ENC_all[GC_ENC_all$species == 'duck',GC_cols], all.x = T)
zp <- zp_tmp2 %>% merge(exons_lengths[exons_lengths$species == 'pheasant',]) %>% 
  merge(GC_ENC_all[GC_ENC_all$species == 'pheasant',GC_cols], all.x = T)
zn <- zn_tmp2 %>% merge(exons_lengths[exons_lengths$species == 'guineafowl',]) %>% 
  merge(GC_ENC_all[GC_ENC_all$species == 'guineafowl',GC_cols], all.x = T)

z_all <- rbind(z,zp,zn)

save(z_all, z, zn, zp, GC_ENC_all, exons_lengths, file = 'data/annotation_data.RData')
######################



