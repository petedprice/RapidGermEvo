library(tidyverse)
library(Seurat)
library(Seurat)
library(tidyverse)
library(RColorBrewer)
library(ggpubr)
library(SCENIC)
library(GenomicRanges)
library(GenomicFeatures)
library(rtracklayer)

select <- dplyr::select
rename <- dplyr::rename

rm(list = ls())
markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes") 

load('data/phe_gui_harmony_objects.RData')
load("data/gui_phe_metadatas_celltypes_harmony.RData")


#Mallard
z_tmp <- import('data/gffs/Anas_platyrhynchos.gff') %>% as.data.frame()
chr <- z_tmp %>% select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
z <- z_tmp %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(chr = ifelse(chromosome %in% c(11:100), "microA", chr)) %>% 
  mutate(length = end-start) %>% 
  mutate(species = 'duck')


#Guineafowl
z_tmp <- import('data/gffs/Numida_meleagris.gff') %>% as.data.frame()
chr <- z_tmp %>% select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
zn <- z_tmp %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(chr = ifelse(chromosome %in% c(11:100), "microA", chr)) %>% 
  mutate(length = end-start) %>% 
  mutate(species = 'guineafowl')

#Pheasant
z_tmp <- import('data/gffs/Phasianus_colchicus.gff') %>% as.data.frame()
chr <- z_tmp %>% select(chromosome, seqnames) %>% 
  filter(!is.na(chromosome) & !is.na(seqnames)) %>% 
  unique()
zp <- z_tmp %>% 
  dplyr::select(seqnames, gene, seqnames, start, end, protein_id, gene_biotype) %>% 
  filter(!is.na(gene_biotype)) %>% 
  group_by(gene, seqnames, gene_biotype) %>% 
  summarise(start = min(start), end = max(end)) %>% 
  merge(chr) %>% 
  mutate(chr = ifelse(chromosome %in% c(1:100), "A", chromosome)) %>% 
  mutate(chr = ifelse(chromosome %in% c(11:100), "microA", chr)) %>% 
  mutate(length = end-start) %>% 
  mutate(species = 'pheasant')

all_z <- rbind(z, zn, zp)

all_omegas <- read.table("data/all_sp_omega_genes.csv", sep = ",", header = T) %>% 
  filter(dS > 0, 
         dS < 2,
         dN > 0, 
         dNdS < 5,
         dNdS > 0.00001)


objs <- lapply(names(objs), function(x){
  objs[[x]] <- AddMetaData(objs[[x]], mds[[x]])
})
load("data/intergenic_reads.RData")
rownames(igrs) <- igrs$cells
names(objs) <- names(mds)
load("data/seurat_objects/Integrated_harmony_objects.RData")
load("data/MF_metadatas_celltypes_harmony.RData")
int_objs <- sapply(names(int_objs), function(x){
  obj <- AddMetaData(int_objs[[x]], mds[[x]])
  obj = subset(obj, subset = (!grepl("Unknown", celltype)))
  Idents(obj) <- "celltype"
  print(paste0("done", x))
  return(obj)
})

names(int_objs) <- c("DuckF", "DuckM")
objs <- c(objs,int_objs)
objs$DuckF$species <- "Duck"
objs$DuckM$species <- "Duck"
rm(int_objs)


objs <- 
  lapply(objs, function(x){
    obj <- AddMetaData(x, igrs)
    return(obj)
  })


ortho_table <- read.csv("data/ortho_table.csv")

N0 <- read.table("data/omegas/agat_N0.tsv", sep = '\t', header = T) %>% 
  dplyr::select(OG, HOG) 

shared_genes <- lapply(list(objs$GuineafowlF, objs$PheasantF, objs$DuckF), 
                       function(obj){
                         DefaultAssay(obj) <- "RNA"
                         if (obj$species[1] == "Mallard"){
                           species = 'duck'
                         } else{ species = obj$species[1] %>% tolower()}
                         return(
                           ortho_table[ortho_table[,paste0(species, "_gene")] %in% rownames(obj),'HOG'])
                       }
) %>% unlist() %>% c() %>% table() %>% .[.==3] %>% names()
shared_genes

ortho_table <- ortho_table %>% 
  #filter(HOG %in% shared_genes) %>% 
  group_by(HOG) %>% 
  mutate(newname = {
    tab <- table(c(duck_gene, guineafowl_gene, pheasant_gene))
    if(max(tab)>=2) names(tab[which.max(tab)])[1] else HOG
  },
  count = {
    tab <- table(c(duck_gene, guineafowl_gene, pheasant_gene))
    max(tab)
  }
  )
dim(ortho_table)


############# Data read ######################

########## subset to granulosa #################

gobjs <- lapply(list(objs$GuineafowlF, objs$DuckF, objs$PheasantF), function(obj){
  obj <- subset(obj, celltype %in% c("Theca", "Granulosa", "Pre-theca"))
  if (obj$species[1] == 'Mallard'){
    species = "duck"
  } else { 
    species = tolower(obj$species[1])
  }
  return(obj)
})

#rm(objs)

# remove clusters plots #
#Pheasant and duck hav some weird extra clusters that may need pruning


names(gobjs) <- c("GuineafowlF", "DuckF", "PheasantF")


###### re-integrate ###########
re_int_func <- function(obj, cluster_filt = NA, rm_cluster = NA){
  DefaultAssay(obj) <- "RNA"
  obj[["pca"]] <- NULL
  obj[["tsne"]] <- NULL
  obj[["umap"]] <- NULL
  obj[["harmony"]] <- NULL
  obj[["umap.int.harmony"]] <- NULL
  obj[['SCT']] <- NULL 
  VariableFeatures(obj) <- NULL
  # ## Re clustering ##
  
  obj[["RNA"]] <- as(obj[["RNA"]], Class = "Assay5")
  
  
  obj <- SCTransform(obj, vars.to.regress = 'mitoRatio')
  print('SCT transformed')
  obj <- RunPCA(obj, npcs = 50)
  obj <- IntegrateLayers(object = obj, method = HarmonyIntegration, normalization.method = "SCT", verbose = F,
                         new.reduction = 'germ_harmony')
  
  EP <- ElbowPlot(obj, ndims = 40)
  pct <- obj[["pca"]]@stdev / sum(obj[["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1 <- which(cumu > 90 & pct < 5)[1]
  co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
  pcs <- min(co1, co2)
  
  obj <- RunUMAP(obj, reduction = 'germ_harmony', dims = 1:pcs, reduction.name = 'germ_umap')
  obj <- FindNeighbors(obj, reduction = "germ_harmony", dims = 1:pcs,  graph.name = "germ_harmony_snn")
  obj <- FindClusters(obj, resolution = c(0.1, 0.2, 0.3, 0.4, 0.5,
                                          0.75, 1, 1.25, 1.5, 1.75, 2,
                                          2.5, 3), graph.name = "germ_harmony_snn")
  DimPlot(obj, reduction = 'germ_umap')
  DefaultAssay(obj) <- "RNA"
  return(obj)  
}


gobjs_ri <- lapply(gobjs, re_int_func)
names(gobjs_ri) <- c("GuineafowlF", "DuckF", "PheasantF")
gobjs_ri <- lapply(gobjs_ri, function(obj){
  Idents(obj) <- 'germ_harmony_snn_res.0.75'
  return(obj)
  })

#Add log nUMI


gobjs_ri$DuckF@meta.data$lUMI <- log(gobjs_ri$DuckF@meta.data$nUMI)
gobjs_ri$PheasantF@meta.data$lUMI <- log(gobjs_ri$PheasantF@meta.data$nUMI)
gobjs_ri$GuineafowlF@meta.data$lUMI <- log(gobjs_ri$GuineafowlF@meta.data$nUMI)

gobjs_ri$DuckF@meta.data$lnf <- log(gobjs_ri$DuckF@meta.data$nFeature_RNA)
gobjs_ri$PheasantF@meta.data$lnf <- log(gobjs_ri$PheasantF@meta.data$nFeature_RNA)
gobjs_ri$GuineafowlF@meta.data$lnf <- log(gobjs_ri$GuineafowlF@meta.data$nFeature_RNA)

#mms <- c("frac_intergenic","MSH4", "NME8", 'MLH3', 'SGO2', 'lUMI', 'MEIOC', 'PIWIL1', 'RAD21L1', "FIGLA", "SYCP1", "STRA8", "SYCP3", "SPO11", "DAZL", 'CDK1', 'ZP2')
mms <- c("frac_intergenic", 'lnf', "lUMI", "POSTN", "DCN", "TAGLN", "AMH", "COL1A1", 'CYP19A1')



### clean up any rogue clusters ###
ggarrange((DotPlot(gobjs_ri$GuineafowlF, features = markers$Guineafowl) + coord_flip()),
          DimPlot(gobjs_ri$GuineafowlF, label = T), DimPlot(gobjs_ri$GuineafowlF, split.by = 'ed'))

ggarrange((DotPlot(gobjs_ri$PheasantF, features = markers$Pheasant) + coord_flip()),
          DimPlot(gobjs_ri$PheasantF, label = T), DimPlot(gobjs_ri$PheasantF, split.by = 'ed'))


mms <- c("frac_intergenic", 'lnf', "lUMI", "POSTN", "DCN", "TAGLN", "AMH", "COL1A1", 'LOC101792920', 
         'LOC101796693', 'CYP19A1', 'STAR', 'LOC101791068',
         'DMRT1','OSR1','PAX2', 'WNT4')

ggarrange((DotPlot(gobjs_ri$DuckF, features = mms) + coord_flip()),
          DimPlot(gobjs_ri$DuckF, label = T), DimPlot(gobjs_ri$DuckF, split.by = 'celltype'), 
          DimPlot(gobjs_ri$DuckF, split.by = 'stage'))


fndmks <- function(obj){
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  mks <- FindAllMarkers(obj, group.by = 'celltype')
}


mks <- fndmks(gobjs_ri$DuckF)

mks %>% 
  filter(!grepl("LOC", gene)) %>% 
  group_by(cluster) %>% 
  filter(p_val_adj < 0.000001 & pct.1 > 0.25) %>% 
  top_n(avg_log2FC, n = 10) %>% View()

mks_all <- fndmks(objs$DuckF)
mks_all %>% 
  filter(!grepl("LOC", gene)) %>% 
  group_by(cluster) %>% 
  filter(p_val_adj < 0.000001 & pct.1 > 0.25) %>% 
  top_n(avg_log2FC, n = 10) %>% View()
###############
gobjs_ri2 <- gobjs_ri
# gobjs_ri2$GuineafowlF <- subset(gobjs_ri2$GuineafowlF, subset= (!germ_harmony_snn_res.3 %in%  c(21)))
# gobjs_ri2$DuckF <- subset(gobjs_ri2$DuckF, subset= (!germ_harmony_snn_res.3 %in%  c(10,22,28)))
# gobjs_ri2$PheasantF <- subset(gobjs_ri2$PheasantF, germ_harmony_snn_res.3 != 22)
# gobjs_ri2 <- lapply(gobjs_ri2, re_int_func)

######### bad clusters removed and re-integrated again 



a <- mks %>% 
  merge(all_omegas[all_omegas$species == 'duck',], by = 'gene') %>% 
  group_by(cluster) %>% 
  filter(p_val_adj < 0.00000000001 & pct.1 > 0.25 & avg_log2FC > 1) %>% 
  top_n(avg_log2FC, n = 100)


a %>% 
  ggplot(aes(x = cluster, y = dNdS)) + geom_boxplot()
