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

rm(list = ls())
markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes") 

load('data/phe_gui_harmony_objects.RData')
load("data/gui_phe_metadatas_celltypes_harmony.RData")

cellcycle <- read.csv('data/chicken_cellcycle.csv', header = F)
colnames(cellcycle) <- c("gene", "phase")
load("data/annotation_data.RData")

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
objs$DuckF$species <- "Duck"
rm(int_objs)


objs <- 
  lapply(objs, function(x){
    obj <- AddMetaData(x, igrs)
    return(obj)
  })


ortho_table <- read.csv("data/ortho_table.csv")

N0 <- read.table("data/omegas/N0.tsv", sep = '\t', header = T) %>% 
  dplyr::select(OG, HOG) 

shared_genes <- lapply(list(objs$GuineafowlM, objs$PheasantM, objs$DuckM), 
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

########## subset to germline #################

gobjs <- lapply(list(objs$GuineafowlM, objs$DuckM, objs$PheasantM), function(obj){
  obj <- subset(obj, celltype == 'Germ')
  if (obj$species[1] == 'Mallard'){
    species = "duck"
  } else { 
    species = tolower(obj$species[1])
  }
  return(obj)
})

rm(objs)

# remove clusters plots #
#Pheasant and duck hav some weird extra clusters that may need pruning


names(gobjs) <- c("GuineafowlM", "DuckM", "PheasantM")


###### re-integrate ###########
re_int_func <- function(obj, cluster_filt = NA, rm_cluster = NA){
  if(!is.na(cluster_filt)){
    obj <- subset(obj, germ_harmony_snn_res.0.2 != rm_cluster)
  }
  obj <- subset(obj, celltype == 'Germ')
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
names(gobjs_ri) <- c("GuineafowlM", "DuckM", "PheasantM")

#Add log nUMI
gobjs_ri$DuckM@meta.data$lUMI <- log(gobjs_ri$DuckM@meta.data$nUMI)
gobjs_ri$PheasantM@meta.data$lUMI <- log(gobjs_ri$PheasantM@meta.data$nUMI)
gobjs_ri$GuineafowlM@meta.data$lUMI <- log(gobjs_ri$GuineafowlM@meta.data$nUMI)

gobjs_ri$DuckM@meta.data$lnf <- log(gobjs_ri$DuckM@meta.data$nFeature_RNA)
gobjs_ri$PheasantM@meta.data$lnf <- log(gobjs_ri$PheasantM@meta.data$nFeature_RNA)
gobjs_ri$GuineafowlM@meta.data$lnf <- log(gobjs_ri$GuineafowlM@meta.data$nFeature_RNA)
gobjs_ri <- lapply(gobjs_ri, function(obj){
  Idents(obj) <- 'germ_harmony_snn_res.0.5'
  return(obj)
})


mms <- c("frac_intergenic", 'lnf', "lUMI", "DAZL", "DDX4", "CDK1", "SYCP3", "SYCP2", "MKI67", "WEE1", "NFIC", "ID1",
         "HDAC2", "DNMT3B", "HELLS")
mms <- c("DAZL", "NANOG", "SOX2", "CFC1", "TFAP2C", 'CXCR4', "TOP2A", "IL34", 'CDK1')
mms <- c("frac_intergenic", 'lnf', "lUMI", "DAZL", "MKI67", "CDK1", "SYCP3", "ID1", "ID4", 
         "NOG", "NBL1", "SMAD6")

#mms <- c("RHAG")
### clean up any rogue clusters ###
DotPlot(gobjs_ri$GuineafowlM, features = mms) + coord_flip() + 
  DimPlot(gobjs_ri$GuineafowlM, label = T) + 
  DimPlot(gobjs_ri$GuineafowlM, group.by = 'stage') + 
#  FeaturePlot(gobjs_ri$GuineafowlM, features = c('S.Score', 'G2M.Score'))
  DimPlot(gobjs_ri$GuineafowlM, group.by = 'Phase')


DotPlot(gobjs_ri$DuckM, features = mms) + coord_flip() + 
  DimPlot(gobjs_ri$DuckM, label = T) + 
  DimPlot(gobjs_ri$DuckM, group.by = 'stage') + 
#  FeaturePlot(gobjs_ri$DuckM, features = c('S.Score', 'G2M.Score'))
  DimPlot(gobjs_ri$DuckM, group.by = 'Phase')

table(gobjs_ri$DuckM$germ_harmony_snn_res.0.5, gobjs_ri$DuckM$stage)
DotPlot(gobjs_ri$PheasantM, features = mms) + coord_flip() + 
  DimPlot(gobjs_ri$PheasantM, label = T) + 
  DimPlot(gobjs_ri$PheasantM, group.by = 'stage') + 
#  FeaturePlot(gobjs_ri$PheasantM, features = c('S.Score', 'G2M.Score'))
  DimPlot(gobjs_ri$PheasantM, group.by = 'Phase')

gobjs_ri <- lapply(gobjs_ri, function(obj){
  obj <- JoinLayers(obj)
  obj <- CellCycleScoring(obj, s.features = cellcycle$gene[cellcycle$phase == 'S'], g2m.features =  cellcycle$gene[cellcycle$phase == 'G2/M'], set.ident = FALSE)
})

sperm_objs <- gobjs_ri
save(file = "data/sperm_objs.RData", sperm_objs)

sperm_md <- lapply(sperm_objs, function(obj) return(obj@meta.data))
save(file = "data/sperm_mds.RData", sperm_md)

###############
# 
# obj <- sperm_objs$DuckM
# FeaturePlot(obj, features = 'DDX4')
# DimPlot(obj, label = T)
# obj <- JoinLayers(obj)
# mks <- FindAllMarkers(obj)
# mks_filt <- mks %>% 
#   filter(avg_log2FC > 0 & p_val_adj < 0.05) %>% 
#   group_by(cluster) %>% 
#   filter(!grepl("LOC", gene)) %>% 
#   slice_max(avg_log2FC, n = 10)
# 
# 
# mks_filt %>% View()
# 
# 
# #########
# germ <- sperm_objs$DuckM
# germ <- CellCycleScoring(germ, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)
# germ$cycling <- pmax(germ$S.Score, germ$G2M.Score)
# germ$arrest  <- ifelse(germ$Phase == "G1", "arrested", "cycling")
# table(germ$seurat_clusters, germ$arrest)
# table(germ$stage, germ$arrest)                       # HH41 vs HH45
# VlnPlot(germ, c("S.Score", "G2M.Score"), group.by = "seurat_clusters", pt.size = 0)
# table(germ$seurat_clusters, germ$Phase)       # arrested = mostly G1
# 
# 
# germ <- sperm_objs$DuckM
# germ <- JoinLayers(germ)
# a <- DimPlot(germ, group.by = "Phase")
# germ2 <- CellCycleScoring(germ, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)
# b <- DimPlot(germ2, group.by = "Phase")
# 
# a+b
# 
# 
# Male <- int_objs$DuckM
# c <- DimPlot(Male, group.by = "Phase", label = T, reduction = 'umap.int.harmony')
# Male2 <- CellCycleScoring(Male, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)
# d <- DimPlot(Male2, group.by = 'Phase', label = T, reduction = 'umap.int.harmony')
# c+d
# 
# germ3 <- subset(Male, celltype == 'Germ')
# DimPlot(germ3, group.by = 'Phase', reduction = 'umap.int.harmony')
# germ4 <- CellCycleScoring(germ3, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)
# DimPlot(germ4, group.by = 'Phase', reduction = 'umap.int.harmony')
# 
# 
# germ4@meta.data %>% 
#   ggplot(aes(x = G2M.Score, y = S.Score, colour = Phase)) + geom_point() + 
#   facet_wrap(~celltype)
# VlnPlot(germ4, features = mms, group.by = "Phase")
