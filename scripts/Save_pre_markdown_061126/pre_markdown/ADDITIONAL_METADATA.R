### PACKAGES ###
library(tidyverse)
library(Seurat)
library(GenomicRanges)
library(rtracklayer)
library(ggpubr)

rm(list = ls())

### Functions ###
CustomNFeature <- function(obj, features, assay = "RNA", layer = "counts") {
  counts <- GetAssayData(obj, assay = assay, layer = layer)
  features_present <- intersect(features, rownames(counts))
  if (length(features_present) == 0) {
    warning("None of the feature sin the obj")
    return(rep(0, ncol(counts)))
  }
  sub_counts <- counts[features_present, , drop = FALSE]
  n_detected <- Matrix::colSums(sub_counts > 0)
  
  n_detected
}

##########

load('data/POPGEN_MKT.RData')
load("data/TF_density_length_cont.RData")
load("data/graph_data.RData")

gd <- graph_data_sum[,c("gene", "F_eigenvector", "M_eigenvector")] %>% 
  pivot_longer(cols = c("F_eigenvector", "M_eigenvector"), 
               names_to = 'Sex', 
               values_to = 'Centrality') %>% 
  mutate(Sex = ifelse(Sex == "F_eigenvector", "Fnet", "Mnet")) %>% 
  group_by(Sex) %>% 
  mutate(scldc = scale(log(Centrality))) %>%
  mutate(scldc = as.numeric(scldc))


TFD_sum <- TFD_sum %>% 
  mutate(gene = str_split(target_gene, ":", simplify = T)[,1])


## orphan genes from OF 
N0 <- read.table("data/omegas/N0.tsv", sep = '\t', header = T) %>% 
  dplyr::select(OG, HOG, `Anas_platyrhynchos.protein_longest`, 
                `Numida_meleagris.protein_longest`, 
                `Phasianus_colchicus.protein_longest`, 
                `Taeniopygia_guttata.protein_longest`)

sps <- c('Anas_platyrhynchos.protein_longest', 'Numida_meleagris.protein_longest', 'Phasianus_colchicus.protein_longest', 'Taeniopygia_guttata.protein_longest')
species <- c("duck", "guineafowl", "pheasant", 'zebrafinch')
names(species) <- sps
sp = 'Anas_platyrhynchos.protein_longest'


orphans <- lapply(sps[1:3], function(sp){
  print(sp)
  nsps <- sps[sps != sp]
  tmp1 <- N0[N0[,sp] != "" & N0[,nsps[1]] == "" & N0[,nsps[2]] == "" & N0[,nsps[3]] == "",]
  
  trans <- tmp1[,sp] %>% str_split(., ',') %>% 
    unlist() %>% 
    gsub(" ", "", .)
  file = paste0('data/genome_files/gffs/', gsub(".protein_longest", ".gff", sp))
  gff <- import(file) %>% as.data.frame() %>% 
    dplyr::select(gene, ID) %>% 
    unique() 
  
  tmp2 <- data.frame(ID = trans, spc = sp, species = species[sp])
  out <- merge(tmp2, gff, by = 'ID')
  return(out)
}) %>% bind_rows()



######## read in omegas ########

all_omegas <- read.table("data/all_sp_omega_genes.csv", sep = ",", header = T) %>% 
  filter(dS > 0, 
         dS < 2,
         dN > 0, 
         dNdS < 5,
         dNdS > 0.00001)

#####

####### annotation data and phylostraigraphy ##########
load("data/annotation_data.RData")
z_tmp <-   gff <- import('data/genome_files/gffs/Anas_platyrhynchos.gff') %>% as.data.frame() %>% 
  dplyr::select(gene, ID)

ga <- read.table("data/genera/8839_gene_ages.tsv", sep = '\t', comment.char = '!', header = T) %>% 
  dplyr::rename(ID = X.gene) %>% 
  merge(z_tmp) 


############ DGE and tau data ############
load('data/DGE_data_har.RData')
tau_DGE <- merge(tau_sum, DGE_sum, by = c("species", "gene"), all = T)


##############seurat objects #############
load('data/phe_gui_harmony_objects.RData')
load("data/gui_phe_metadatas_celltypes_harmony.RData")

objs <- lapply(names(objs), function(x){
  obj <- objs[[x]]
  obj <- AddMetaData(obj, mds[[x]])
  DefaultAssay(obj) <- "RNA"
  obj[['SCT']] <- NULL
  obj[['integrated']] <- NULL
  obj <- JoinLayers(obj)
  return(obj)
})

names(objs) <- names(mds)

load("data/seurat_objects/Integrated_harmony_objects.RData")
load("data/MF_metadatas_celltypes_harmony.RData")

int_objs <- sapply(names(int_objs), function(x){
  obj <- int_objs[[x]]
  obj <- AddMetaData(obj, mds[[x]])
  DefaultAssay(obj) <- "RNA"
  obj[["SCT"]] <- NULL
  obj[['integrated']] <- NULL
  obj = subset(obj, subset = (!grepl("Unknown", celltype)))
  Idents(obj) <- "celltype"
  obj <- JoinLayers(obj)
  print(paste0("done", x))
  return(obj)
})

names(int_objs) <- c("DuckF", "DuckM")


int_objs <- c(objs,int_objs)
int_objs$DuckF$species <- "duck"
int_objs$DuckM$species <- "duck"
rm(objs)


load("data/intergenic_reads.RData")
rownames(igrs) <- igrs$cells
int_objs <- 
  lapply(int_objs, function(x){
    obj <- AddMetaData(x, igrs)
    return(obj)
  })



#obj <- int_objs$DuckF
int_objs_tmp <- lapply(int_objs, function(obj){
  if (tolower(obj$species[1]) == 'mallard'){
    obj$species <- "duck"
  }
  
  DefaultAssay(obj) <- "RNA"
  sp = obj$species[1] %>% tolower()
  print(sp)
  counts <- obj$RNA$counts
  genes  <- rownames(counts)
  
  
  #### dnds calcs ####
  sp_omegas <- all_omegas %>% 
    filter(species == sp)
  spz <- filter(z_all, species == sp)
  
  idx  <- match(genes, sp_omegas$gene)
  dnds <- sp_omegas$dNdS[idx]
  keep <- !is.na(dnds)
  counts_sub <- counts[keep, , drop = FALSE]
  dnds_sub   <- dnds[keep]
  AE <- log1p(counts_sub)
  col_totals <- Matrix::colSums(AE)
  weighted_sum <- as.numeric(Matrix::crossprod(AE, dnds_sub))
  mean_dnds <- weighted_sum / col_totals
  
  var_dnds <- data.frame(
    mean_dnds = mean_dnds,
    cells = colnames(counts_sub))
    
  row.names(var_dnds) <- var_dnds$cells
  obj <- AddMetaData(obj, var_dnds)  
  print('celltype dNdS')
  
  
  lncrna <- filter(spz, gene_biotype == 'lncRNA') %>% dplyr::select(gene) %>% 
    unique()
  obj@meta.data$lncrna_exp <- PercentageFeatureSet(obj, features = lncrna$gene)
  obj@meta.data %>% ggplot(aes(x = celltype, y = (lncrna_exp))) + geom_boxplot()
  
  print("lncRNA")
  
  
  ######### average tau ###########
  tau_tmp <-tau_sum[tolower(tau_sum$species) == sp, c('gene', 'tau')]

  idx  <- match(genes, tau_tmp$gene)
  taus <- tau_tmp$tau[idx]
  keep <- !is.na(taus)
  counts_sub <- counts[keep, , drop = FALSE]
  taus_sub   <- taus[keep]
  AE <- log1p(counts_sub)
  col_totals <- Matrix::colSums(AE)
  weighted_sum <- as.numeric(Matrix::crossprod(AE, taus_sub))
  mean_tau <- weighted_sum / col_totals
  
  var_tau <- data.frame(
    mean_tau = mean_tau,
    cells = colnames(counts_sub))
  
  row.names(var_tau) <- var_tau$cells
  obj <- AddMetaData(obj, var_tau)
  print('done tau')
  
  #### Orphan gene from orthofinder ####
  obj@meta.data$pct_OF_orphan <- PercentageFeatureSet(obj, features = orphans$gene[orphans$species == sp])
  obj@meta.data$n_OF_orphan <- CustomNFeature(obj, features = orphans$gene[orphans$species == sp])
  print('done OF orphans')
  
  ### strata_genes from phylostraitography ###
  if (sp == 'duck'){
    obj_bg <- subset(obj, features = ga$gene)
    gass <- ga %>% filter(gene %in% rownames(obj))
    strata = c(0,1,2,15:23)
    for (rnk in strata){
      print(rnk)
      newer_genes <- gass %>% 
      filter(rank > rnk)
      pct <- PercentageFeatureSet(obj_bg, features = newer_genes$gene)
      no_gene <- CustomNFeature(obj_bg, features = newer_genes$gene)
      obj <- AddMetaData(obj, pct, col.name = paste0('pct_phy_rank_', rnk+1))
      obj <- AddMetaData(obj, no_gene, col.name = paste0('n_phy_rank_', rnk+1))
    }
    print('done phylostrat')
    
    idx  <- match(genes, gass$gene)
    ages <- gass$rank[idx]
    keep <- !is.na(ages)
    counts_sub <- counts[keep, , drop = FALSE]
    ages_sub   <- ages[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, ages_sub))
    mean_ages <- weighted_sum / col_totals
    
    var_ages <- data.frame(
      tai = mean_ages,
      cells = colnames(counts_sub))
    
    row.names(var_ages) <- var_ages$cells
    obj <- AddMetaData(obj, var_ages)
    print('done tai')
    
    
    #do piNpiS
    popgen <- filter(popgen_mkt, site == 'all') %>% 
      filter(!is.na(piNpiS)) %>% 
      filter(piNpiS != Inf)
    idx  <- match(genes, popgen$gene)
    pinpiss <- popgen$piNpiS[idx]
    keep <- !is.na(pinpiss)
    counts_sub <- counts[keep, , drop = FALSE]
    pinpis_sub   <- pinpiss[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, pinpis_sub))
    mean_pinpis <- weighted_sum / col_totals
    
    var_piNpiS <- data.frame(
      mean_piNpiS = mean_pinpis,
      cells = colnames(counts_sub))
    
    row.names(var_piNpiS) <- var_piNpiS$cells
    obj <- AddMetaData(obj, var_piNpiS)
    print('done piNpiS')
    
    
    #Do TF density
    TFD <- filter(TFD_sum) %>% 
      filter(!is.na(TF_strength)) %>% 
      filter(TF_strength != Inf)
    idx  <- match(genes, TFD$gene)
    TFDss <- TFD$TF_strength[idx]
    keep <- !is.na(TFDss)
    counts_sub <- counts[keep, , drop = FALSE]
    TFD_ss   <- TFDss[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, TFD_ss))
    mean_TFD <- weighted_sum / col_totals
    
    var_TFD <- data.frame(
      mean_TFD = mean_TFD,
      cells = colnames(counts_sub))
    
    row.names(var_TFD) <- var_TFD$cells
    obj <- AddMetaData(obj, var_TFD)
    print('done TFD')
    
    #TFD, n of TFs > 10 strength
    TFDss10 <- TFD$TF_n10[idx]
    keep <- !is.na(TFDss10)
    counts_sub <- counts[keep, , drop = FALSE]
    TFD_ss   <- TFDss10[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, TFD_ss))
    mean_TFD10 <- weighted_sum / col_totals
    
    var_TFD10 <- data.frame(
      mean_TFD_n10 = mean_TFD10,
      cells = colnames(counts_sub))
    
    row.names(var_TFD10) <- var_TFD10$cells
    obj <- AddMetaData(obj, var_TFD10)
    print('done TFD_n10')
    
    #Centrality Male
    gd_ss <- gd[gd$Sex == "Mnet",]
    idx  <- match(genes, gd_ss$gene)
    cents <- gd_ss$scldc[idx]
    keep <- !is.na(cents)
    counts_sub <- counts[keep, , drop = FALSE]
    cents_ss   <- cents[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, cents_ss))
    mean_Mnet <- weighted_sum / col_totals
    
    var_cents <- data.frame(
      mean_Mnet = mean_Mnet,
      cells = colnames(counts_sub))
    
    row.names(var_cents) <- var_cents$cells
    obj <- AddMetaData(obj, var_cents)
    print('done M cent')
    
    #Centrality Female
    gd_ss <- gd[gd$Sex == "Fnet",]
    idx  <- match(genes, gd_ss$gene)
    cents <- gd_ss$scldc[idx]
    keep <- !is.na(cents)
    counts_sub <- counts[keep, , drop = FALSE]
    cents_ss   <- cents[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, cents_ss))
    mean_Fnet <- weighted_sum / col_totals
    
    var_cents <- data.frame(
      mean_Fnet = mean_Fnet,
      cells = colnames(counts_sub))
    
    row.names(var_cents) <- var_cents$cells
    obj <- AddMetaData(obj, var_cents)
    print('done F cent')
    
    #Centrality mean
    gd_ss <- gd %>% 
      group_by(gene) %>% 
      reframe(scldc = mean(scldc))
    idx  <- match(genes, gd_ss$gene)
    cents <- gd_ss$scldc[idx]
    keep <- !is.na(cents)
    counts_sub <- counts[keep, , drop = FALSE]
    cents_ss   <- cents[keep]
    AE <- log1p(counts_sub)
    col_totals <- Matrix::colSums(AE)
    weighted_sum <- as.numeric(Matrix::crossprod(AE, cents_ss))
    mean_MFnet <- weighted_sum / col_totals
    
    var_cents <- data.frame(
      mean_MFnet = mean_MFnet,
      cells = colnames(counts_sub))
    
    row.names(var_cents) <- var_cents$cells
    obj <- AddMetaData(obj, var_cents)
    print('done combo cent')
    
    
    
    
    
  }
  
  ## GC3 ##
  idx  <- match(genes, spz$gene)
  GC3s <- spz$GC3[idx]
  keep <- !is.na(GC3s)
  counts_sub <- counts[keep, , drop = FALSE]
  GC3s_sub   <- GC3s[keep]
  AE <- log1p(counts_sub)
  col_totals <- Matrix::colSums(AE)
  weighted_sum <- as.numeric(Matrix::crossprod(AE, GC3s_sub))
  mean_GC3 <- weighted_sum / col_totals
  
  var_GC3 <- data.frame(
    mean_GC3 = mean_GC3,
    cells = colnames(counts_sub))
  
  row.names(var_GC3) <- var_GC3$cells
  obj <- AddMetaData(obj, var_GC3)
  print('done GC3')
  
  ## ENC ##
  idx  <- match(genes, spz$gene)
  ENCs <- spz$ENC[idx]
  keep <- !is.na(ENCs)
  counts_sub <- counts[keep, , drop = FALSE]
  ENCs_sub   <- ENCs[keep]
  AE <- log1p(counts_sub)
  col_totals <- Matrix::colSums(AE)
  weighted_sum <- as.numeric(Matrix::crossprod(AE, ENCs_sub))
  mean_ENC <- weighted_sum / col_totals
  
  var_ENC <- data.frame(
    mean_ENC = mean_ENC,
    cells = colnames(counts_sub))
  
  row.names(var_ENC) <- var_ENC$cells
  obj <- AddMetaData(obj, var_ENC)
  print('done ENC')
  

  
  return(obj)
  
})


names(int_objs_tmp) <- names(int_objs)

add_meta_list <- lapply(int_objs_tmp, function(obj){
  md <- obj@meta.data
  cols1 = colnames(md[grepl("phy", colnames(md))])
  cols2 = colnames(md[grepl('tai', colnames(md))])
  cols3 = colnames(md[grepl('piNpiS', colnames(md))])
  cols4 = colnames(md[grepl('TFD', colnames(md))])
  cols5 = colnames(md[grepl("net", colnames(md))])
  cols <- c(cols1,cols2,cols3,cols4, cols5)
  out <- md[,c("celltype","mitoRatio", 'nFeature_RNA', 'nUMI', "species", "pct_OF_orphan", 'n_OF_orphan', 'mean_ENC', 'mean_GC3',
               'stage', "mean_tau", "mean_dnds", 'lncrna_exp', 'frac_intergenic', 'frac_exonic','frac_intronic',  'sex', cols, 'cells')]
  return(out)
})

names(add_meta_list) <- names(int_objs)


add_meta_datas_df <- lapply(int_objs_tmp, function(obj){
  md <- obj@meta.data
  cols = colnames(md[grepl("phy", colnames(md))])
  out <- md[,c("celltype", "species", "pct_OF_orphan", 'n_OF_orphan', 'mean_ENC', 'mean_GC3', 
               'stage', "mean_tau", "mean_dnds", 'lncrna_exp', 'frac_intergenic', 'frac_exonic','frac_intronic',  'sex', 'cells')]
  return(out)
}) %>% bind_rows()


save(file = 'data/additional_metadata.RData', add_meta_list, add_meta_datas_df)


###################################

