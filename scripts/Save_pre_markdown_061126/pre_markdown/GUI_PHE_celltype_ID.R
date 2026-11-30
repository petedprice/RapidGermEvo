## EXTRA RESOLUTION ##
library(tidyverse)
library(Seurat)
library(Seurat)
library(tidyverse)
library(RColorBrewer)
library(ggpubr)
library(SCENIC)

rm(list = ls())
load('data/phe_gui_harmony_objects.RData')
markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes") 

##CELLTYPE ID 3##
x <- objs$GuineafowlF
lapply(objs, function(x){
  species = x@meta.data$species[1]
  DefaultAssay(x) <- "RNA"
  x@meta.data$harmony_snn_res.2 <-
    factor(x@meta.data$harmony_snn_res.2, levels =
             factor(0:(length(unique(x$harmony_snn_res.2))-1)))
  Idents(x) <- "harmony_snn_res.2"
  cells_shuffled <- sample(colnames(x))
  
  a <- DimPlot(x[,cells_shuffled],label = T,reduction = 'umap.int.harmony', group.by = c('Phase', 'ident', 'stage', 'sample'))
  b <- DotPlot(x, features = c("mitoRatio", "nFeature_RNA", unique(markers[,species])), assay = 'RNA', group.by = 'harmony_snn_res.2') + 
    RotatedAxis() + 
    scale_color_gradientn(colors = rev(brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    theme(legend.position = 'none')
  c <- x@meta.data %>% 
    ggplot(aes(x = harmony_snn_res.2, fill = stage)) + 
    geom_bar(position = 'dodge')
  d <- x@meta.data %>% 
    ggplot(aes(x = harmony_snn_res.2, fill = stage, y = nFeature_RNA)) + 
    geom_boxplot()
  plots <- list(a,b,c,d)
  out <- ggarrange(plotlist = plots, widths = c(1, 1,1,1), ncol = 4)
  
  
  ggsave(paste0("plots/", x@meta.data$sex[1], species, "_celltype_id.pdf"), out, width = 40.9, height = 13)
  celltypes <- data.frame(harmony_snn_res.2 = factor(0:(length(unique(x$harmony_snn_res.2))-1)), celltype = factor(0:(length(unique(x$harmony_snn_res.2))-1)))
  out_file = paste0("data/celltype_", x@meta.data$sex[1], species, "har.csv")
  if (!file.exists(out_file)){
    write.csv(celltypes, file = out_file, row.names = F,  quote = F)
  }
})


mds <- lapply(objs, function(x){
  x@meta.data$celltype <- NULL
  species = x@meta.data$species[1]
  in_file = read.csv(paste0("data/celltype_", x@meta.data$sex[1], species, "har.csv"))
  new_md <- merge(x@meta.data, in_file, by = 'harmony_snn_res.2')
  row.names(new_md) <- new_md$cells
  x <- AddMetaData(x, new_md)
  DefaultAssay(x) <- "RNA"
  a <- DimPlot(x,label = T, reduction = 'umap.int.harmony', group.by = c('Phase', 'celltype', 'harmony_snn_res.2'))
  b <- DotPlot(x, features = markers[,species], group.by = 'celltype') + 
    RotatedAxis() + 
    scale_color_gradientn(colors = rev(brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    theme(legend.position = 'none')
  
  out <- ggarrange(a,b, widths = c(1, 1), ncol = 2, 
                   labels = c("A", "B"))
  ggsave(paste0("plots/", x@meta.data$sex[1], species,"_celltyped_id.pdf"), out, width = 30, height = 13)
  return(x@meta.data)
})

save(mds, file = 'data/gui_phe_metadatas_celltypes_harmony.RData')



