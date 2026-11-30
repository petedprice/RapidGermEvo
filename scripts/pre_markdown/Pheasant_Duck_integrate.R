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

load("data/germ_stage.RData")


options(future.globals.maxSize = 3000 * 1024^2)

ortho_table <- read.csv("data/ortho_table.csv")

shared_genes <- lapply(list(germ_stages_objs$PheasantF, germ_stages_objs$DuckF), 
                       function(obj){
                         DefaultAssay(obj) <- "RNA"
                         if (obj$species[1] == "Mallard"){
                           species = 'duck'
                         } else{ species = obj$species[1] %>% tolower()}
                         return(
                           ortho_table[ortho_table[,paste0(species, "_gene")] %in% rownames(obj),'HOG'])
                       }
) %>% unlist() %>% c() %>% table() %>% .[.==2] %>% names()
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

objs_nn <- lapply(list(germ_stages_objs$DuckF, germ_stages_objs$PheasantF), function(obj){
  obj <- subset(obj, germ_stage != 'Diplotene')
  if (obj$species[1] == 'Mallard'){
    species = "duck"
  } else { 
    species = tolower(obj$species[1])
  }
  gns <- ortho_table[,paste0(species, "_gene")] %>% unlist()
  obj <- subset(obj, features = gns)
  DefaultAssay(obj) <- "RNA"
  obj[["integrated"]] <- NULL
  obj[["pca"]] <- NULL
  obj[["tsne"]] <- NULL
  obj[["umap"]] <- NULL
  obj[["harmony"]] <- NULL
  obj[["umap.int.harmony"]] <- NULL
  obj[['SCT']] <- NULL 
  VariableFeatures(obj) <- NULL
  rnm <- ortho_table$newname
  names(rnm) <- gns
  rownames(obj) <- rnm[rownames(obj)]
  return(obj)
} )

objs_nn <- lapply(objs_nn, function(obj){
  Idents(obj) <- "sample"
  return(obj)
})

big_obj <- merge((objs_nn[[1]]), 
                 (objs_nn[[2]]))

big_obj <- JoinLayers(big_obj)
big_obj[["RNA"]] <- split(big_obj[["RNA"]], f = big_obj$sample)

big_obj <- SCTransform(big_obj, vars.to.regress = c('mitoRatio'))
print('SCT transformed')
big_obj <- RunPCA(big_obj, npcs = 50)
big_obj <- IntegrateLayers(object = big_obj, method = HarmonyIntegration, normalization.method = "SCT", verbose = F,
                           new.reduction = 'germ_harmony')

EP <- ElbowPlot(big_obj, ndims = 40)
pct <- big_obj[["pca"]]@stdev / sum(big_obj[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
pcs <- min(co1, co2)

big_obj <- RunUMAP(big_obj, reduction = 'germ_harmony', dims = 1:pcs, reduction.name = 'germ_umap')
big_obj <- FindNeighbors(big_obj, reduction = "germ_harmony", dims = 1:pcs,  graph.name = "germ_harmony_snn")
big_obj <- FindClusters(big_obj, resolution = c(0.1, 0.2, 0.3, 0.4, 0.5,
                                                0.75, 1, 1.25, 1.5, 1.75, 2,
                                                2.5, 3), graph.name = "germ_harmony_snn")

DefaultAssay(big_obj) <- "RNA"

save(file = "data/phe_apl_germ_integrated.RData", big_obj)



