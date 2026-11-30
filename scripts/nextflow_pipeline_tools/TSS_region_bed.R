rm(list = ls())

library(tidyverse)

gffs <- list.files('data/genome_files/gffs/', full.names = T)
names(gffs) <- c("Mallard", "Guineafowl", "Pheasant")

rm(gff)
tss_func <- function(gff){
  z_tmp <- import(gff) %>% as.data.frame() 
  chrs = z_tmp %>% 
    filter(type == 'region') %>% 
    dplyr::select(start, end, seqnames) %>% 
    unique() %>% 
    dplyr::rename(chr_start = start, 
                  chr_end = end)
  head(z_tmp)
  tmp <- z_tmp %>% 
    dplyr::select(gene, start, end, type, strand, seqnames, ID) %>% 
    filter(type %in% c('pseudogene', 'gene', 'lnc_RNA')) %>% 
    unique() %>% 
    group_by(gene, seqnames, ID) %>% 
    reframe(
      TSS = ifelse(strand == "+", min(start), 
                   ifelse(strand == "-", max(end), NA)),
      strand = strand, 
      start = min(start), 
      end = max(end), 
      chr = seqnames
    ) %>% unique() %>% 
    mutate(up = ifelse(strand == "+", start - 5000, end -1000), 
           down = ifelse(strand == "+", start + 1000, end+5000)) %>% 
    merge(chrs) %>% 
    mutate(
      up = ifelse(up < chr_start, 0, ifelse(
        up > chr_end, chr_end, up
      )), 
      down = ifelse(down < chr_start, 0, ifelse(
        down > chr_end, chr_end, down)
      )) %>% 
    mutate(length = abs(up-down))
  
  out <- tmp %>% 
    dplyr::select(seqnames, up, down, gene)
  
  out <- out %>% 
    group_by(gene) %>% 
    dplyr::slice(1)
  return(out)
  
}

tss_dfs <- lapply(gffs, tss_func)
names(tss_dfs) <- names(gffs)

lapply(names(tss_dfs), function(sp){
  write.table(file = paste0("data/", sp, "_TSS_regions.bed"), tss_dfs[[sp]], sep = '\t', col.names = F, quote = F, row.names = F)
})
