gc_colours = 
  list(Mitotic = 'yellow3', 
       Leptotene= 'orange',
       Zygotene = 'orange4',
       Pachytene = 'brown3',
       Diplotene = 'purple4', 
       Soma = 'grey40')

gc_colours_abrv = 
  list(M = 'yellow3', 
       L= 'orange',
       Z = 'orange4',
       P = 'brown3',
       D = 'purple4', 
       S = 'grey40', 
       SpC       = '#56B4E9',  # sky blue
       SpA       = 'darkblue'   # dark blue
  )
#########
load("data/germ_stage_pseudotime.RData")

umap_curve <- function(obj, nbins = 40) {
  um <- Embeddings(obj, "germ_umap")[, 1:2]
  d  <- data.frame(x = um[, 1], y = um[, 2], pt = obj$pseudotime) %>%
    filter(!is.na(pt)) %>%
    mutate(bin = cut(pt, breaks = quantile(pt, seq(0, 1, length.out = nbins + 1)),
                     include.lowest = TRUE, labels = FALSE)) %>%
    group_by(bin) %>%
    summarise(x = median(x), y = median(y), .groups = "drop") %>%
    arrange(bin)
  d$x <- predict(loess(x ~ bin, d, span = 0.4))
  d$y <- predict(loess(y ~ bin, d, span = 0.4))
  d
}

traj_exp <- function(gene = 'DAZL', obj = pt_objs$DuckF){
  
  data <- obj@meta.data %>% 
    mutate(germ_stage = as.character(germ_stage)) %>% 
    mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
    mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
    mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == 'M', cl_abrv2, cl_abrv)) %>% 
    mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", "SpC","SpA", 'Soma'))) %>% 
    #mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', "MG", 'MGE', "MGL"))) %>% 
    mutate(germ_stage = ifelse(is.na(germ_stage), celltype, germ_stage)) %>% 
    mutate(gene_exp = obj@assays$RNA$counts[gene,])
    
  
  plot <- data %>% 
    ggplot(aes(x = pseudotime, y = gene_exp, colour = cl_abrv)) + 
    geom_point(alpha = 0.2) + 
    theme_classic() + 
    scale_colour_manual(values = gc_colours_abrv) + 
    theme(legend.position = 'none', 
          axis.title.y = element_text(size = 20),
          axis.title.x = element_text(size = 20)) +
    labs(x = 'Pseudotime', y = paste0(gene)) + 
    geom_smooth(colour = 'black')
  return(plot)
}

mms <- c("DAZL", "CDK1", "STRA8", "SYCP1", "SYCP2", "SYCP3", "PIWIL1", 'MEIOB', "SPDYA")

species_plot_func <- function(all_obj, pt_obj, labels = LETTERS[1:3]){
  crv <- umap_curve(pt_obj)
  A <- lapply(mms, traj_exp, obj = pt_obj) %>% 
    ggarrange(plotlist = .)
  B <- VlnPlot(all_obj, features = mms, group.by = 'germ_stage') & scale_fill_manual(values = gc_colours) & 
    labs(x = "", y = "Exp")
  C <- DimPlot(all_obj, group.by = 'germ_stage') + scale_colour_manual(values = gc_colours) +
    labs(title = '', colour = 'Cell type', x = 'UMAP-1', y = "UMAP-2") 
  D <- FeaturePlot(pt_obj, features = 'pseudotime', reduction = "germ_umap") + 
    scale_colour_viridis_c() +
    labs(title = '', colour = 'Pseudotime') + 
    geom_path(data = crv, aes(x = x, y = y), inherit.aes = FALSE,
              colour = "black", linewidth = 1.2,
              arrow = arrow(length = unit(0.15, "inches"), type = "closed")) + 
    labs(x = 'UMAP-1', y = "UMAP-2")
  
  ggarrange(plotlist = list(A,B,C, D), nrow = 1, labels = labels, widths = c(2,2,2,2), 
            font.label=list(color="black",size=25))
}
 

duck_germ <- species_plot_func(all_obj = germ_stages_objs$DuckF, pt_obj = pt_objs$DuckF, labels = LETTERS[1:4])
guineafowl_germ <- species_plot_func(all_obj = germ_stages_objs$GuineafowlF, pt_obj = pt_objs$GuineafowlF, labels = LETTERS[5:8])
pheasant_germ <- species_plot_func(all_obj = germ_stages_objs$PheasantF, pt_obj = pt_objs$PheasantF, labels = LETTERS[9:12])


all_germ <- 
  ggarrange(duck_germ, 
            guineafowl_germ, 
            pheasant_germ, nrow = 3)
ggsave(all_germ, file = 'plots/manuscript/female_germ_atlas.pdf', height = 30, width = 35)
system("open plots/manuscript/female_germ_atlas.pdf")
### clean up any rogue clusters ###


B <- VlnPlot(germ_stages_objs$DuckF, features = mms, group.by = 'germ_stage') & scale_fill_manual(values = gc_colours)

ggarrange(A,B, labels = LETTERS)

##########################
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
