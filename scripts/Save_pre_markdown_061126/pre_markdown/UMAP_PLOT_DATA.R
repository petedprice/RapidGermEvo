### PACKAGES ###
library(tidyverse)
library(Seurat)

#rm(list = ls())
markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes")
sample_info <- read.csv("data/metadata_full.csv", header = F, 
                        col.names = c('sample', "species", "ed", "sex", "folder", 'ref', "mito")) %>% 
  mutate(stage = ifelse(ed == "ED17", "Early", "Late")) %>% 
  filter(species == "Mallard")

load('data/phe_gui_harmony_objects.RData')
load("data/gui_phe_metadatas_celltypes_harmony.RData")
objs <- lapply(names(objs), function(x){
  objs[[x]] <- AddMetaData(objs[[x]], mds[[x]])
})
names(objs) <- names(mds)

load("data/seurat_objects/Integrated_harmony_objects.RData")
load("data/MF_metadatas_celltypes_harmony.RData")

int_objs <- sapply(names(int_objs), function(x){
  obj <- AddMetaData(int_objs[[x]], mds[[x]])
  #obj = subset(obj, subset = (!grepl("Unknown", celltype)))
  Idents(obj) <- "celltype"
  print(paste0("done", x))
  return(obj)
})

names(int_objs) <- c("DuckF", "DuckM")


int_objs <- c(objs,int_objs)
int_objs$DuckF$species <- "Duck"
int_objs$DuckM$species <- "Duck"
rm(objs)

plot_data <- lapply(int_objs, function(obj){
  sp <- obj$species[[1]]
  obj@meta.data$lnf <- log(obj@meta.data$nFeature_RNA)
  obj@meta.data$lnUMI <- log(obj@meta.data$nUMI)
  
  if (sp == 'Duck'){
    sp = "Mallard"
  }
  DefaultAssay(obj) <- "RNA"
  MAP <- obj@reductions$umap.int.harmony@cell.embeddings %>% 
    merge(obj@meta.data, by = "row.names")
  label_data <- DimPlot(obj, label = T, reduction = 'umap.int.harmony', group.by = 'celltype')[[1]]$layers[[2]]$data
  mks_tmp <- markers[!is.na(markers[,sp]),]
  mks_tmp_ss <- mks_tmp %>% filter(Key == "Yes")
  
  DP_full_tmp <- DotPlot(obj, features = c('lnUMI', 'mitoRatio', "lnf", mks_tmp[,sp]), group.by = 'celltype') + 
    RotatedAxis() + 
    coord_flip() + 
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(legend.position = 'none') + 
    labs(x = "", y = "") + 
    scale_x_discrete(labels = setNames(mks_tmp$marker, mks_tmp[,sp]))
  DP_subset_tmp <- DotPlot(obj, features = mks_tmp_ss[,sp], group.by = 'celltype') + 
    RotatedAxis() + 
    coord_flip() + 
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(legend.position = 'none') + 
    labs(x = "", y = "") + 
    scale_x_discrete(labels = setNames(mks_tmp_ss$marker, mks_tmp_ss[,sp]))
  
  DP_full <- DP_full_tmp$data
  DP_subset <- DP_subset_tmp$data
  
  ########## for cluster number ############
  DP_full_tmp_so <- DotPlot(obj, features = c('lnUMI', 'mitoRatio', "lnf", mks_tmp[,sp]), group.by = 'harmony_snn_res.3') + 
    RotatedAxis() + 
    coord_flip() + 
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(legend.position = 'none') + 
    labs(x = "", y = "") + 
    scale_x_discrete(labels = setNames(mks_tmp$marker, mks_tmp[,sp]))
  DP_subset_tmp_so <- DotPlot(obj, features = mks_tmp_ss[,sp], group.by = 'harmony_snn_res.3') + 
    RotatedAxis() + 
    coord_flip() + 
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(legend.position = 'none') + 
    labs(x = "", y = "") + 
    scale_x_discrete(labels = setNames(mks_tmp_ss$marker, mks_tmp_ss[,sp]))
  
  DP_full_so <- DP_full_tmp_so$data
  DP_subset_so <- DP_subset_tmp_so$data
  
  
  
  out <- list(UMAP = MAP, LD = label_data, DP_full = DP_full, DP_subset = DP_subset, 
              mks_full = mks_tmp, mks_ss = mks_tmp_ss, 
              DP_full_so = DP_full_so, DP_subset_so = DP_subset_so)
  
})

##########

save(file = 'data/UMAP_PLOT_DATA.RData', plot_data)
rm(list = ls())
