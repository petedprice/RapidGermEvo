library(tidyverse)
library(Seurat)

rm(list = ls())
files = list.files("data/gui_phe_objs/", full.names = T)
objs <- list()

for (obj_name in files){
  load(obj_name)
  obj <- seurat_integrated
  rm(seurat_integrated)
  DefaultAssay(obj) <- "RNA"
  sample_info <- read.csv("data/metadata_full.csv", header = F, 
                          col.names = c('sample', "species", "ed", "sex", "folder", 'ref', "mito")) %>% 
    mutate(stage = ifelse(ed %in% c("ED18", "ED19", "ED17"), "Early", "Late"))
  
  markers <- read.csv("data/markers.csv") %>% 
    filter(Use == "Yes") %>% 
    filter(!is.na(Mallard))
  
  new_md <- filter(sample_info, sample %in% unique(obj@meta.data$sample)) %>% 
    dplyr::select(sample, species, ed, sex, stage) %>% 
    plyr::join(obj@meta.data)
  row.names(new_md) <- new_md$cells
  obj <- AddMetaData(obj, new_md)
  
  ## Re clustering ##
  obj[['SCT']] <- NULL
  obj[["RNA"]] <- as(obj[["RNA"]], Class = "Assay5")
  obj[['RNA']] <- split(obj[['RNA']], f = obj$sample)
  
  obj <- SCTransform(obj, vars.to.regress = 'mitoRatio')
  print('SCT transformed')
  obj <- RunPCA(obj)
  #Check number of PCs
  EP <- ElbowPlot(obj, ndims = 40)
  pct <- obj[["pca"]]@stdev / sum(obj[["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1 <- which(cumu > 90 & pct < 5)[1]
  co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
  pcs <- min(co1, co2)
  
  #obj <- RunUMAP(obj, dims = 1:pcs)
  
  obj <- IntegrateLayers(object = obj, method = HarmonyIntegration, normalization.method = "SCT", verbose = F,
                         new.reduction = 'harmony')
  print('integrated with harmony')
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:pcs,  graph.name = "harmony_snn")
  obj <- FindClusters(obj, resolution = c(0.1, 0.2, 0.3, 0.4, 0.5,
                                          0.75, 1, 1.25, 1.5, 1.75, 2,
                                          2.5, 3), graph.name = "harmony_snn")
  obj <- RunUMAP(obj, dims = 1:pcs, reduction = "harmony", reduction.name = 'umap.int.harmony')
  print('UMAP run')
  DefaultAssay(obj) <- "RNA"
  #obj[['SCT']] <- NULL
  #obj[['integrated']] <- NULL
  objs[[paste0(obj@meta.data$species[1], obj@meta.data$sex[1])]] <- obj
  rm(obj)
}

save(objs, file = 'data/phe_gui_harmony_objects.RData')
######################