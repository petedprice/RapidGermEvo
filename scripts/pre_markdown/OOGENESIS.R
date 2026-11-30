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
library(slingshot)


rm(list = ls())
markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes") 

load('data/phe_gui_harmony_objects.RData')
load("data/gui_phe_metadatas_celltypes_harmony.RData")
cellcycle <- read.csv('data/chicken_cellcycle.csv', header = F)
colnames(cellcycle) <- c("gene", "phase")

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




############# Data read ######################

########## subset to germline #################

gobjs <- lapply(list(objs$GuineafowlF, objs$DuckF, objs$PheasantF), function(obj){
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


names(gobjs) <- c("GuineafowlF", "DuckF", "PheasantF")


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
names(gobjs_ri) <- c("GuineafowlF", "DuckF", "PheasantF")

#Add log nUMI
gobjs_ri$DuckF@meta.data$lUMI <- log(gobjs_ri$DuckF@meta.data$nUMI)
gobjs_ri$PheasantF@meta.data$lUMI <- log(gobjs_ri$PheasantF@meta.data$nUMI)
gobjs_ri$GuineafowlF@meta.data$lUMI <- log(gobjs_ri$GuineafowlF@meta.data$nUMI)

gobjs_ri$DuckF@meta.data$lnf <- log(gobjs_ri$DuckF@meta.data$nFeature_RNA)
gobjs_ri$PheasantF@meta.data$lnf <- log(gobjs_ri$PheasantF@meta.data$nFeature_RNA)
gobjs_ri$GuineafowlF@meta.data$lnf <- log(gobjs_ri$GuineafowlF@meta.data$nFeature_RNA)

#mms <- c("frac_intergenic","MSH4", "NME8", 'MLH3', 'SGO2', 'lUMI', 'MEIOC', 'PIWIL1', 'RAD21L1', "FIGLA", "SYCP1", "STRA8", "SYCP3", "SPO11", "DAZL", 'CDK1', 'ZP2')
mms <- c("frac_intergenic", 'lnf', "lUMI", "DAZL", "DDX4", "CDK1", "STRA8", "MEIOC", "SYCP3", "SYCP2", "SYCE3", 
         "SPO11", "MEIOB", "RAD51AP2", "MSH4", "MSH5", "MLH3", "YBX2", "SYCP2L", 
         "SPDYA", "DMC1", "SYCP1", 'FIGLA', "ZP2", "MAPK8", 'ACTB', 'ATF4')
mms <- c("DAZL", 'RAD21L1', "SYCP1", "SYCP2", "SYCP3", "STRA8", "SPO11", "SGO2","FIGLA", "SPDYA", 'POU5F3', "DMC1", 
         "SPDYA", 'M1AP', "NME8")
mms <- c("SYCP1", "PIWIL1", "STRA8", "JUND", "PIWIL1", 'MEIOB', "SPDYA")

### clean up any rogue clusters ###
VlnPlot(gobjs_ri$DuckF, features = mms)
FeaturePlot(gobjs_ri$DuckF, features = 'NME8')
gobjs_ri <- lapply(gobjs_ri, function(obj){
  obj <- JoinLayers(obj)
  obj <- CellCycleScoring(obj, s.features = cellcycle$gene[cellcycle$phase == 'S'], g2m.features =  cellcycle$gene[cellcycle$phase == 'G2/M'], set.ident = FALSE)
})

ggarrange((DotPlot(gobjs_ri$DuckF, features = markers$Mallard) + coord_flip()),
          (DotPlot(gobjs_ri$DuckF, features = mms) + coord_flip()))
DimPlot(gobjs_ri$DuckF, label = T, group.by = "germ_stage")


ggarrange((DotPlot(gobjs_ri$GuineafowlF, features = mms) + coord_flip()),
          (DotPlot(gobjs_ri$GuineafowlF, features = mms) + coord_flip()))
DimPlot(gobjs_ri$GuineafowlF, label = T)

ggarrange((DotPlot(gobjs_ri$DuckF, features = markers$Mallard) + coord_flip()),
          (DotPlot(gobjs_ri$DuckF, features = mms) + coord_flip()))
DimPlot(gobjs_ri$DuckF, label = T)

ggarrange((DotPlot(gobjs_ri$PheasantF, features = markers$Pheasant) + coord_flip()),
          (DotPlot(gobjs_ri$PheasantF, features = mms) + coord_flip()))
DimPlot(gobjs_ri$PheasantF, label = T)






###############
gobjs_ri2 <- gobjs_ri
gobjs_ri2$GuineafowlF <- subset(gobjs_ri2$GuineafowlF, subset= (!germ_harmony_snn_res.3 %in%  c(21)))
gobjs_ri2$DuckF <- subset(gobjs_ri2$DuckF, subset= (!germ_harmony_snn_res.3 %in%  c(10,22,28)))
gobjs_ri2$PheasantF <- subset(gobjs_ri2$PheasantF, germ_harmony_snn_res.3 != 22)
gobjs_ri2 <- lapply(gobjs_ri2, re_int_func)

######### bad clusters removed and re-integrated again 
fps <- lapply(gobjs_ri2, DotPlot, features = mms,  group.by = 'germ_harmony_snn_res.1') 
dps <- lapply(gobjs_ri2, DimPlot, group.by = 'germ_harmony_snn_res.1', label = T)

fps$DuckF + coord_flip() + dps$DuckF

gc_colours = 
  list(Mitotic = 'yellow3', 
       Leptotene= 'orange',
       Zygotene = 'orange4',
       Pachytene = 'brown3',
       Diplotene = 'brown4')


## Duck cell type assignment ## Resolution = germ_harmony_snn_res.1
duck_celltypes = 
  list(Mitotic = c(2,10), 
       Leptotene = c(4,5,6,9), 
       Zygotene = c(8,3,7),
       Pachytene = c(0,1,12), 
       Diplotene = c(11))

duck_cluster_lookup <- setNames(
  rep(names(duck_celltypes), lengths(duck_celltypes)),
  unlist(duck_celltypes)
)
gobjs_ri2$DuckF@meta.data$germ_stage <- gobjs_ri2$DuckF@meta.data$germ_harmony_snn_res.1
gobjs_ri2$DuckF@meta.data$germ_stage <- factor(
  duck_cluster_lookup[as.character(gobjs_ri2$DuckF@meta.data$germ_harmony_snn_res.1)],
  levels = names(duck_celltypes)
)
gobjs_ri2$DuckF <- JoinLayers(gobjs_ri2$DuckF)
ducks_mks_tmp <- FindAllMarkers(gobjs_ri2$DuckF, group.by = 'germ_stage', assay = 'RNA') %>% 
  mutate(species = 'duck')
Idents(gobjs_ri2$DuckF) <- "germ_stage"

ggarrange(DimPlot(gobjs_ri2$DuckF, label = T, group.by = 'germ_harmony_snn_res.1'), dps$DuckF, 
          DotPlot(gobjs_ri2$DuckF, features = mms, group.by = 'germ_stage') + coord_flip(), 
          fps$DuckF + coord_flip())

## Pheasant cell type assignment ## Resolution = germ_harmony_snn_res.1.5
pheasant_celltypes = 
  list(Mitotic = c(9,13), 
       Leptotene = c(1,12,14,4,7,8), 
       Zygotene = c(5,6,0,15),
       Pachytene = c(2,3,10,11), 
       Diplotene = c(), 
       Dicytate = c())

pheasant_cluster_lookup <- setNames(
  rep(names(pheasant_celltypes), lengths(pheasant_celltypes)),
  unlist(pheasant_celltypes)
)

gobjs_ri2$PheasantF@meta.data$germ_stage <- gobjs_ri2$PheasantF@meta.data$germ_harmony_snn_res.1.5
gobjs_ri2$PheasantF@meta.data$germ_stage <- factor(
  pheasant_cluster_lookup[as.character(gobjs_ri2$PheasantF@meta.data$germ_harmony_snn_res.1.5)],
  levels = names(pheasant_celltypes)
)

Idents(gobjs_ri2$PheasantF) <- "germ_stage"


ggarrange(DimPlot(gobjs_ri2$PheasantF, label = T, group.by = 'germ_harmony_snn_res.1.5'), 
          DimPlot(gobjs_ri2$PheasantF, label = T),
          DotPlot(gobjs_ri2$PheasantF, group.by = 'germ_harmony_snn_res.1.5', features = mms) + coord_flip(), 
          DotPlot(gobjs_ri2$PheasantF, features = mms, group.by = 'germ_stage') + coord_flip())


gobjs_ri2$PheasantF <- JoinLayers(gobjs_ri2$PheasantF)
pheasant_mks_tmp <- FindAllMarkers(gobjs_ri2$PheasantF, group.by = 'germ_stage', assay = 'RNA') %>% 
  mutate(species = 'pheasant')

## Guineafowl cell type assignment ## resolution = germ_harmony_snn_res.1.25

guineafowl_celltypes = 
  list(Mitotic = c(0,1), 
       Leptotene = c(5,6,10,11), 
       Zygotene = c(2,3,7,8,12,4),
       Pachytene = c(9))

guineafowl_cluster_lookup <- setNames(
  rep(names(guineafowl_celltypes), lengths(guineafowl_celltypes)),
  unlist(guineafowl_celltypes)
)

gobjs_ri2$GuineafowlF@meta.data$germ_stage <- gobjs_ri2$GuineafowlF@meta.data$germ_harmony_snn_res.1.25
gobjs_ri2$GuineafowlF@meta.data$germ_stage <- factor(
  guineafowl_cluster_lookup[as.character(gobjs_ri2$GuineafowlF@meta.data$germ_harmony_snn_res.1.25)],
  levels = names(guineafowl_celltypes)
)

Idents(gobjs_ri2$GuineafowlF) <- "germ_stage"
ggarrange(DimPlot(gobjs_ri2$GuineafowlF, label = T, group.by = 'germ_harmony_snn_res.1.25'), 
              DimPlot(gobjs_ri2$GuineafowlF, label = T),
              DotPlot(gobjs_ri2$GuineafowlF, group.by = 'germ_harmony_snn_res.1.25', features = mms) + coord_flip(), 
              DotPlot(gobjs_ri2$GuineafowlF, features = mms, group.by = 'germ_stage') + coord_flip())
  


gobjs_ri2$GuineafowlF <- JoinLayers(gobjs_ri2$GuineafowlF)
guineafowl_mks_tmp <- FindAllMarkers(gobjs_ri2$GuineafowlF, group.by = 'germ_stage', assay = 'RNA') %>% 
  mutate(species = 'guineafowl')
guineafowl_mks <- guineafowl_mks_tmp %>% 
  filter(!grepl("LOC", gene)) %>% 
  filter(p_val_adj < 0.00000000001 & 
           avg_log2FC > 0 & 
           pct.1 > 0.25) %>% 
  merge(all_omegas[all_omegas$species == 'guineafowl',]) %>% 
  group_by(cluster) 


guineafowl_mks %>% 
  top_n(avg_log2FC, n = 100) %>% 
  group_by(cluster) %>% 
  reframe(
    mean_dnds = mean(dNdS),
    lower_dnds = Rmisc::CI(dNdS, 0.99)[3],
    upper_dnds = Rmisc::CI(dNdS, 0.99)[1]
  ) %>% 
  ggplot(aes(x = cluster, y = mean_dnds, ymin = lower_dnds, ymax = upper_dnds, colour = cluster)) +
  geom_pointrange() + theme_classic() + 
  scale_colour_manual(values = gc_colours) + 
  theme(legend.position = 'none') + 
  (DimPlot(gobjs_ri2$GuineafowlF) + scale_colour_manual(values = gc_colours)) +
  gobjs_ri2$GuineafowlF@meta.data %>% 
  ggplot(aes(x = germ_stage, y = frac_intergenic, fill = germ_stage)) + 
  geom_boxplot() + theme_classic() + 
  scale_fill_manual(values = gc_colours) + theme(legend.position = 'none')


###############################

germ_stages_objs <- gobjs_ri2

##############################
#Add lncRNA and celltype selection levels to tables
load('data/DGE_data_har.RData')
tau_DGE <- merge(tau_sum, DGE_sum, by = c("species", "gene"), all = T)

z <- import('data/gffs/Anas_platyrhynchos.gff') %>% as.data.frame() %>% 
  dplyr::select(gene, ID) %>% 
  unique() 

N0 <- read.table("data/omegas/agat_N0.tsv", sep = '\t', header = T) %>% 
  dplyr::select(OG, HOG, `Anas_platyrhynchos.protein_longest`, 
                `Numida_meleagris.protein_longest`, 
                `Phasianus_colchicus.protein_longest`, 
                `Taeniopygia_guttata.protein_longest`)

sps <- c('Anas_platyrhynchos.protein_longest', 'Numida_meleagris.protein_longest', 'Phasianus_colchicus.protein_longest', 'Taeniopygia_guttata.protein_longest')
sp = 'Anas_platyrhynchos.protein_longest'
#for (sp in sps){
nsps <- sps[sps != sp]
out <- N0[N0[,sp] != "" & N0[,nsps[1]] == "" & N0[,nsps[2]] == "" & N0[,nsps[3]] == "",]

trans <- out$Anas_platyrhynchos.protein_longest %>% str_split(., ',') %>% 
  unlist() %>% 
  gsub(" ", "", .)

orphans <- filter(z, ID %in% trans)



germ_stages_objs <- lapply(germ_stages_objs, function(obj){
  if(obj$species[1] == "Mallard"){
    sp = 'duck'
  } else {
    sp = tolower(obj$species[1])
  }
  print(sp)
  sp_omegas <- all_omegas %>% 
    filter(species == sp)
  spz <- filter(all_z, species == sp)
  AE <- obj$RNA$counts %>% as.array() %>% log1p()
  wAE <- AE %>% 
    as.data.frame() %>% 
    mutate(gene = row.names(.)) %>% 
    merge(sp_omegas[,c('gene', 'dNdS')])
  
  gene_cols <- setdiff(colnames(wAE), c("gene", "dNdS"))
  col_totals <- colSums(wAE[, gene_cols], na.rm = TRUE)
  wAE[, gene_cols] <- sweep(wAE[, gene_cols], 2, col_totals, "/")
  
  var_dnds <- lapply(colnames(wAE)[-c(1, ncol(wAE))], function(y){
    data = wAE[,y]
    wdnds <- data* wAE$dNdS
    mean_dnds <- sum(wdnds)
    out <- data.frame(mean_dnds = mean_dnds, 
                      lower_dnds = 1, 
                      upper_dnds = 1, 
                      cells = y)
  }) %>% 
    bind_rows()
  row.names(var_dnds) <- var_dnds$cells
  obj <- AddMetaData(obj, var_dnds)  
  print('celltype dNdS')
  lncrna <- filter(spz, gene_biotype == 'lncRNA') %>% dplyr::select(gene) %>% 
    unique()
  obj@meta.data$lncrna_exp <- PercentageFeatureSet(obj, features = lncrna$gene)
  
  print("lncRNA")
  tAE <- AE %>% 
    as.data.frame() %>% 
    mutate(gene = row.names(.)) %>% 
    merge(tau_sum[tolower(tau_sum$species) == sp, c('gene', 'tau')], by = 'gene')
  
  gene_cols <- setdiff(colnames(tAE), c("gene", "tau"))
  col_totals <- colSums(tAE[, gene_cols], na.rm = TRUE)
  tAE[, gene_cols] <- sweep(tAE[, gene_cols], 2, col_totals, "/")
  
  var_tau <- lapply(colnames(tAE)[-c(1, ncol(tAE))], function(y){
    data = tAE[,y]
    wtau <- data* tAE$tau
    mean_tau <- sum(wtau)
    out <- data.frame(mean_tau = mean_tau, 
                      cells = y)
  }) %>% 
    bind_rows()
  
  row.names(var_tau) <- var_tau$cells
  
  obj <- AddMetaData(obj, var_tau)
  print('tau')
  
  obj@meta.data$orphan_exp <- PercentageFeatureSet(obj, features = orphans$gene)
  
  return(obj)
  
})























###############################

germ_mks <- rbind(guineafowl_mks_tmp, pheasant_mks_tmp, ducks_mks_tmp)

save(germ_stages_objs, germ_mks, file = "data/germ_stage.RData")

#plot_data
germ_plot_data <- lapply(germ_stages_objs, function(obj){
  sp <- obj$species[[1]]
  if (sp == 'Duck'){
    sp = "Mallard"
  }
  MAP <- obj@reductions$germ_umap@cell.embeddings %>% 
    merge(obj@meta.data, by = "row.names")
  label_data <- DimPlot(obj, label = T, reduction = 'germ_umap', group.by = 'germ_stage')[[1]]$layers[[2]]$data
  mks_tmp <- markers[!is.na(markers[,sp]),]
  mks_tmp_ss <- mks_tmp %>% filter(Key == "Yes")
  DP_full_tmp <- DotPlot(obj, features = mms, group.by = 'germ_stage') + 
    RotatedAxis() + 
    coord_flip() + 
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(n = 11, name = "RdYlBu"))) +
    theme(legend.position = 'none') + 
    labs(x = "", y = "") + 
    scale_x_discrete(labels = setNames(mks_tmp$marker, mks_tmp[,sp]))
  
  DP_full <- DP_full_tmp$data
  
  out <- list(UMAP = MAP, LD = label_data, DP_full = DP_full)
  
})

save(germ_plot_data, mms, germ_mks, file = 'data/germ_stage_umap.RData')



###################

## Integrate all species together ##

####################
options(future.globals.maxSize = 3000 * 1024^2)

ortho_table <- read.csv("data/ortho_table.csv")

N0 <- read.table("data/omegas/agat_N0.tsv", sep = '\t', header = T) %>% 
  dplyr::select(OG, HOG) 

shared_genes <- lapply(list(germ_stages_objs$GuineafowlF, germ_stages_objs$PheasantF, germ_stages_objs$DuckF), 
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

objs_nn <- lapply(list(germ_stages_objs$GuineafowlF, germ_stages_objs$DuckF, germ_stages_objs$PheasantF), function(obj){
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
                 (objs_nn[[2]])) %>% 
  merge(., (objs_nn[[3]])) 
big_obj <- JoinLayers(big_obj)
big_obj[["RNA"]] <- split(big_obj[["RNA"]], f = big_obj$sample)

big_obj <- SCTransform(big_obj, vars.to.regress = 'mitoRatio')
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

save(file = "data/all_species_integrated.RData", big_obj)

######################### trajectoy analysis ####################

get_pcs <- function(obj) {
  # same rule as your integration code
  pct  <- obj[["pca"]]@stdev / sum(obj[["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1  <- which(cumu > 90 & pct < 5)[1]
  co2  <- sort(which((pct[-length(pct)] - pct[-1]) > 0.1), decreasing = TRUE)[1] + 1
  min(co1, co2, na.rm = TRUE)
}

stages = c("Mitotic", "Leptotene", "Zygotene", "Pachytene")
pt_func <- function(obj) {
  # only the shared stages (drops Diplotene/Dicytate from Duck/Pheasant)
  obj <- subset(obj, germ_stage %in% stages)
  obj$germ_stage <- droplevels(factor(obj$germ_stage, levels = stages))
  
  pcs <- get_pcs(obj)
  emb <- Embeddings(obj, "germ_harmony")[, 1:pcs]
  
  sl <- slingshot(emb,
                  clusterLabels = obj$germ_stage,
                  start.clus = "Mitotic",
                  end.clus   = "Pachytene")
  
  pt <- slingPseudotime(sl)[, 1]
  obj$pseudotime <- (pt - min(pt, na.rm = TRUE)) / diff(range(pt, na.rm = TRUE))
  obj@misc$slingshot <- sl
  obj
}

pt_objs <- lapply(germ_stages_objs, pt_func)
as_pt_obj <- pt_func(big_obj)

plots <- lapply(pt_objs, function(obj){
  FeaturePlot(obj, features = 'pseudotime')
})
plots[[4]] <- FeaturePlot(as_pt_obj, features = 'pseudotime')
ggarrange(plotlist = plots)


cor_stages <- lapply(unique(big_obj$germ_stage), function(stage){
  print(stage)
  ss = big_obj[,big_obj$germ_stage == stage]
  species_cor <- lapply(unique(ss$species), function(sp){
    ss_sp <- subset(ss, species == sp)
    avg_exp <- AverageExpression(ss_sp, assays = "RNA", slot = "data", group.by = 'germ_stage')$RNA
    avg_exp_df <- as.data.frame(avg_exp)
    avg_exp_df$gene <- rownames(avg_exp_df)
    avg_exp_df$species <- sp
    return(avg_exp_df)
  }) %>% bind_rows()
  
  cor <- species_cor %>% 
    pivot_wider(values_from = V1, names_from = species)
  head(cor)
  
  cors <- cor %>% 
    dplyr::select(-gene) %>% 
    cor(use = "pairwise.complete.obs")
  
  out <- list(
    data = cor, 
    cors = cors, 
    stage = stage
  )
  return(out)
})

names(cor_stages) <- unique(big_obj$germ_stage)

cor_stages$Zygotene$cors

av_cors_stage <- lapply(cor_stages, function(x){
  cors <- x$cors
  cors[upper.tri(cors)] <- NA
  cors_df <- as.data.frame(cors) %>% 
    rownames_to_column("species1") %>% 
    pivot_longer(-species1, names_to = "species2", values_to = "cor") %>% 
    filter(!is.na(cor)) %>% 
    mutate(stage = x$stage)
  return(cors_df)
}) %>% bind_rows()


av_cors_stage %>% 
  mutate(stage = factor(stage, levels = c(
    "Mitotic", "Leptotene", "Zygotene", "Pachytene"
  ))) %>% 
  filter(species1 != species2) %>% 
  ggplot(aes(x = stage, y = cor, color = interaction(species1, species2))) +
  geom_line() + geom_point()

#hetamap of pheasant and mallrd cross stages 
tmp <- lapply(cor_stages, function(x){
  cor <- x$data
  colnames(cor) <- c("gene", paste0(x$stage, colnames(cor)[-1]))
  return(cor)
})

tmp2 <- merge(tmp[[1]], tmp[[2]]) %>% 
  merge(tmp[[3]]) %>%
  merge(tmp[[4]])

cor(tmp[[4]][,-1]) %>% 
  pheatmap()
av_cors_stage %>%
  filter(species1 != species2) %>%
  mutate(
    pair = paste(sort(c(as.character(species1),
                        as.character(species2))),
                 collapse = "–"),
    stage = factor(
      stage,
      levels = c("Mitotic", "Leptotene", "Zygotene", "Pachytene")
    )
  ) %>%
  ggplot(aes(stage, cor, group = pair, colour = pair)) +
  geom_line() +
  geom_point(size = 3) +
  theme_classic()pheatmap::pheatmap(tmp2[,-1])
