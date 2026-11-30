### PACKAGES ###
library(tidyverse)
library(igraph)
library(gplots)
library(ggpubr)
library(rtracklayer)
library(boot)
library(Seurat)
library(scuttle)
library(feather)

### SET UP ###
setwd("/Users/bi1pp/Documents/Science/PostDoc2025/Projects/2025/Network_analyses")
rm(list= ls())

### DATA ###
# Regulon data #
regulons <- list.files("data/regulons/", full.names = T, pattern = "_ED_") %>% 
  lapply(., function(file){
    bits <- strsplit(file,  "_")[[1]]
    reg_tmp1 <- read.csv(file)
    r_ss <- reg_tmp1[3:nrow(reg_tmp1),c(1,9)]
    colnames(r_ss) <- c("TF", "Target")
    edgelist <- apply(r_ss, 1, function(x){
      out <- x[2] %>% 
        gsub("\\[|\\)|\\]", "", .) %>% 
        gsub("\\)", "", .) %>% 
        str_split("\\(") %>% 
        unlist() %>% 
        stringr::str_split(",", simplify = T) %>% 
        .[2:nrow(.),1:2] %>% 
        gsub("'| ", "", .) %>% matrix(ncol = 2) %>%  as.data.frame()
      out[,2] <- as.numeric(out[,2])
      out <- cbind(rep(x[1]), out)
      colnames(out) <- c("TF", "Target", "weight")
      return(out)
    }
    ) %>% bind_rows() %>% unique()
    edgelist$sex = bits[2]
    edgelist$species = strsplit(bits[1], "/")[[1]][4]
    edgelist$stage = bits[3]
    if (is.na(edgelist$stage[1])){
      edgelist$stage <- "Both"
      edgelist$sex <- "Both"
    }
    dim(edgelist)
    #edgelist <- edgelist[edgelist$weight > 1,]
    #keep_TFs <- table(edgelist$TF) > 10
    #edgelist <- filter(edgelist, edgelist$TF %in% names(keep_TFs[keep_TFs == T]))
    return(edgelist)
  })

names(regulons) <- lapply(regulons, function(x)(return(paste(x$sex[1], x$species[1], x$stage[1], sep= "_"))))

#annotations
gff <- list.files("data/genome_files/gffs", full.names = T, pattern = ".gff") %>% 
  .[grep("Anas", .)]
z <- import(gff) %>% as.data.frame()
chr <- z[,c("seqnames", 'chromosome')] %>% 
  filter(!is.na(chromosome)) %>% 
  unique()
z2 <- z[,c("gene", "protein_id", "seqnames", "start", "end")]
z3 <- z2 %>% as.data.frame() %>% 
  group_by(gene, protein_id, seqnames) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  left_join(chr, by = "seqnames") %>% ungroup() %>% 
  dplyr::select(gene, chromosome) %>% unique()

# igraph data 
graph_data <- lapply(
  regulons, 
  function(x){
    TFs <- x$TF %>% unique()
    Targets <- x$Target %>% unique()
    # x <- filter(x, weight >10)
    g <- graph_from_data_frame(x)
    cw <- cluster_walktrap(g)
    mod_df <- data.frame(Gene = cw$names, 
                         membership = cw$membership)
    mod_df2 <- table(cw$membership) %>% as.data.frame() %>% 
      dplyr::rename(membership = Var1, 
                    module_size = Freq)
    modularity <- modularity(g, membership = cw$membership)
    
    centrality_summary <- data.frame(
      node = as.character(V(g)),
      degree = igraph::degree(g),
      closeness = closeness(g, normalized=F),
      betweenness = betweenness(g),
      eigenvector = eigen_centrality(g)$vector,
      harmonic = harmonic_centrality(g), 
      strength = strength(g)
    ) %>% 
      mutate(Gene = rownames(.)) %>% 
      mutate(sex = x$sex[1], 
             stage = x$stage[1], 
             species = x$species[1], 
             gene_class = ifelse(Gene %in% TFs, "TF", "Target")) %>% 
      merge(mod_df) %>% merge(mod_df2)
    row.names(centrality_summary) <- NULL
    
    
    return(list(summary = centrality_summary, graph = g, modularity = modularity, cw = cw))
  }
)

graph_data_sum <- lapply(names(graph_data), function(x){
  stage = str_split(x, pattern = "_", simplify = T)[,1]
  out <- graph_data[[x]]$summary %>% 
    dplyr::select(Gene, degree, eigenvector)
  colnames(out) <- c("gene", paste0(stage, '_degree'), paste0(stage, "_eigenvector"))
  return(out)
}) %>% purrr::reduce(full_join, by = c("gene"))



save(file = 'data/graph_data.RData', graph_data, graph_data_sum, regulons)


feather_file1 <- "data/cistargetdb_length_cont//Mallard_motif_db.motifs_vs_regions.scores.feather"
feather_file2 <- "data/cistargetdb_length_cont//Mallard_motif_db.regions_vs_motifs.scores.feather"
map <- read.table("~/Documents/Science/PostDoc2025/Projects/2025/SexNetworkEyes/data/SCENIC/v10nr_clust_public/snapshots/motifs-v10-nr.chicken-m0.00001-o0.0.tbl", sep = '\t')
colnames(map) <- c(
  'motif_id',	'motif_name',	'motif_description',	'source_name',	'source_version',	'gene_name',	'motif_similarity_qvalue',	'similar_motif_id',	'similar_motif_description',	'orthologous_identity',	'orthologous_gene_name',	'orthologous_species',	'description'
)

feather1 <- read_feather(feather_file1)
feather2 <- read_feather(feather_file2)

outsum <- list()
c=1
i=1

while(c < ncol(feather2)){
  print(c)
  print(i)
  gcols = c(c:(c+10))
  if (c+10 > (ncol(feather2)-1)){
    gcols = c:(ncol(feather2)-1)
  }
  
  feather_ss1 <- feather1[gcols,-ncol(feather1)] 
  feather_ss2 <- feather2[,gcols] 
  
  
  feather_long <- feather_ss1 %>% as.data.frame() %>% 
    mutate(target_gene = colnames(feather_ss2)) %>%
    pivot_longer(names_to = "motif_id", cols = colnames(.)[-ncol(.)]) %>% 
    merge(map[,c("motif_name", "motif_id", "gene_name")]) %>% 
    dplyr::rename(TF = gene_name)
  
  feather_sum <- feather_long %>% 
    group_by(target_gene, TF) %>% 
    reframe(
      score = mean(value), 
      score2 = sum(value)) %>% 
    group_by(target_gene) %>% 
    reframe(
      TF_n10 = sum(score > 10),
      TF_n1 = sum(score > 1),
      TF_n5 = sum(score > 5),
      TF_n100 = sum(score > 100),
      TF_strength = mean(score),
      TF_total = sum(score))
  
  outsum[[i]] <- feather_sum
  i=i+1
  c=c+10
}


TFD_sum <- outsum %>% 
  bind_rows() %>% unique()


save(TFD_sum, file = 'data/TF_density_length_cont.RData')










############### delete 
#####

a <- DGE_sum %>% 
  filter(species == 'duck') %>% 
  filter(stage != "all") %>% 
  filter(celltype == 'Germ')

b <- regulons$M_Mallard_ED %>% 
  #filter(weight > 1) %>% 
  group_by(Target) %>% reframe(
    n = n(), 
    mn = mean(weight)
  ) %>% 
  mutate(gene = Target) %>% 
  merge(a)
head(b)


b %>% 
  ggplot(aes(x = sig, y = log(mn), fill = stage)) + geom_boxplot()
