library(Seurat)
library(tidyverse)
library(RColorBrewer)
library(ggpubr)
rm(list = ls())
options(future.globals.maxSize = Inf)


sample_info <- read.csv("data/metadata_full.csv", header = F, 
                        col.names = c('sample', "species", "ed", "sex", "folder", 'ref', "mito")) %>% 
  mutate(stage = ifelse(ed == "ED17", "Early", "Late")) %>% 
  filter(species == "Mallard")

markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes") %>% 
  filter(!is.na(Mallard))

cellcycle <- read.csv('data/chicken_cellcycle.csv', header = F)
colnames(cellcycle) <- c("gene", "phase")

load_or_new = 'load'
if (load_or_new == 'new'){
  combns <- c("F", "M")
  int_objs <- lapply(combns, function(x){
    samples <- filter(sample_info, sex == x)$sample
    
    objs <- lapply(samples, function(smp){
      data <- list.files("data/seurat_objects/Mallard_doublet/", pattern = paste0(smp, "_"), full.names = T)
      load(data)
      DefaultAssay(doublet_seurat) <- "RNA"
      doublet_seurat[['SCT']] <- NULL
      return(doublet_seurat)
    })
    obj <- merge(objs[[1]], y = c(objs[[2]], objs[[3]], objs[[4]], objs[[5]], objs[[6]], objs[[7]], objs[[8]]))
    
    print('objects merged')
    new_md <- filter(sample_info, sample %in% unique(obj@meta.data$sample)) %>% 
      dplyr::select(sample, species, ed, sex, stage) %>% 
      plyr::join(obj@meta.data)
    row.names(new_md) <- new_md$cells
    rm(objs)
    obj <- AddMetaData(obj, new_md)
    
    obj[["RNA"]] <- as(obj[["RNA"]], Class = "Assay5")
    obj[['RNA']] <- split(obj[['RNA']], f = obj$sample)
    
    obj <- CellCycleScoring(obj, 
                            g2m.features = cellcycle$gene[cellcycle$phase == "G2/M"],
                            s.features = cellcycle$gene[cellcycle$phase == "S"])
    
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
    
    obj <- RunUMAP(obj, dims = 1:pcs)
    
    obj <- IntegrateLayers(object = obj, method = HarmonyIntegration, normalization.method = "SCT", verbose = F,
                           new.reduction = 'harmony')
    print('integrated with harmony')
    obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:pcs,  graph.name = "harmony_snn")
    obj <- FindClusters(obj, resolution = c(0.1, 0.2, 0.3, 0.4, 0.5,
                                            0.75, 1, 1.25, 1.5, 1.75, 2,
                                            2.5, 3, 5), graph.name = "harmony_snn")
    obj <- RunUMAP(obj, dims = 1:pcs, reduction = "harmony", reduction.name = 'umap.int.harmony')
    print('UMAP run')
    return(obj)
  })
  names(int_objs) <- c("F", "M")
  save(int_objs, file = 'data/seurat_objects/Integrated_harmony_objects.RData')
} else if (load_or_new == 'load'){
  load("data/seurat_objects/Integrated_harmony_objects.RData")
}

## EXTRA RESOLUTION ##
int_objs <- lapply(int_objs, function(x){
  x <- FindClusters(x, resolution = 5, graph.name = "harmony_snn")
  return(x)
})



##CELLTYPE ID 3##
lapply(int_objs, function(x){
  DefaultAssay(x) <- "RNA"
  x@meta.data$harmony_snn_res.3 <-
    factor(x@meta.data$harmony_snn_res.3, levels =
             factor(0:(length(unique(x$harmony_snn_res.3))-1)))
  Idents(x) <- "harmony_snn_res.3"
  cells_shuffled <- sample(colnames(x))
  
  a <- DimPlot(x[,cells_shuffled],label = T,reduction = 'umap.int.harmony', group.by = c('Phase', 'ident', 'stage', 'sample'))
  b <- DotPlot(x, features = c("mitoRatio", "nFeature_RNA", unique(markers$Mallard)), assay = 'RNA', group.by = 'harmony_snn_res.3') + 
    RotatedAxis() + 
    scale_color_gradientn(colors = rev(brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    theme(legend.position = 'none')
  c <- x@meta.data %>% 
    ggplot(aes(x = harmony_snn_res.3, fill = stage)) + 
    geom_bar(position = 'dodge')
  out <- ggarrange(a,b,c, widths = c(1, 1,1), ncol = 3, 
                   labels = c("A", "B"))
  
  ggsave(paste0("plots/", x@meta.data$sex[1], "_Mallard_celltype_id.pdf"), out, width = 45, height = 13)
  celltypes <- data.frame(harmony_snn_res.3 = factor(0:(length(unique(x$harmony_snn_res.3))-1)), celltype = factor(0:(length(unique(x$harmony_snn_res.3))-1)))
  out_file = paste0("data/celltype_", x@meta.data$sex[1], "har.csv")
  if (!file.exists(out_file)){
    write.csv(celltypes, file = out_file, row.names = F,  quote = F)
  }
})


mds <- lapply(int_objs, function(x){
  
  x@meta.data$celltype <- NULL
  in_file = read.csv(paste0("data/celltype_", x@meta.data$sex[1], "har.csv"))
  new_md <- merge(x@meta.data, in_file, by = 'harmony_snn_res.3')
  row.names(new_md) <- new_md$cells
  x <- AddMetaData(x, new_md)
  DefaultAssay(x) <- "RNA"
  if (x@meta.data$sex[1] == "M"){
    x@meta.data$celltype[x@meta.data$harmony_snn_res.5 == 63] <- "Erythrocytes"
  }
  a <- DimPlot(x,label = T, reduction = 'umap.int.harmony', group.by = c('Phase', 'celltype'), split.by = 'stage')
  b <- DotPlot(x, features = markers$Mallard, group.by = 'celltype') + 
    RotatedAxis() + 
    scale_color_gradientn(colors = rev(brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    theme(legend.position = 'none')
  
  out <- ggarrange(a,b, widths = c(1, 1), ncol = 2, 
                   labels = c("A", "B"))
  ggsave(paste0("plots/", x@meta.data$sex[1], "_Mallard_celltyped_id.pdf"), out, width = 30, height = 13)
  return(x@meta.data)
})

save(mds, file = 'data/MF_metadatas_celltypes_harmony.RData')


