load("data/germ_stage_pseudotime.RData")
load("data/sperm_objs.RData")

pt <- pt_objs$DuckF@meta.data[,c("cells", "pseudotime")]

new_phase <- sperm_md$DuckM[,c("cells", "Phase")] %>% 
  rename(germ_Phase = Phase) %>% 
  mutate(cl_abrv2 = ifelse(germ_Phase == 'G1', "SpA", "SpC"))

germ_pd <- germ_plot_data$DuckF$UMAP %>% dplyr::select(germ_stage, cells, sex, stage, mitoRatio) %>% 
  merge(add_meta_list$DuckF, all = T) %>% 
  merge(add_meta_list$DuckM, all = T) %>% 
  merge(new_phase, all = T) %>% 
  merge(pt, all = T) %>% 
  mutate(sample = str_split(cells, "_", simplify = T)[,1]) %>% 
  mutate(germ_stage = as.character(germ_stage)) %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == 'M', cl_abrv2, cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", "SpC","SpA", 'Soma'))) %>% 
  #mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', "MG", 'MGE', "MGL"))) %>% 
  mutate(germ_stage = ifelse(is.na(germ_stage), celltype, germ_stage))
  
table(germ_pd$cl_abrv)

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
       Soma = 'grey40', 
       SpC       = '#56B4E9',  # sky blue
       SpA       = 'darkblue'   # dark blue
  )

frac_intergenic_res <- glmmTMB::glmmTMB(log(frac_intergenic) ~ stage + sample, data = germ_pd) %>% 
  residuals()

frac_intronic_res <- glmmTMB::glmmTMB(log(frac_intronic) ~ stage + sample, data = germ_pd) %>% 
  residuals()

germ_pd$frac_intergenic_res <- frac_intergenic_res
germ_pd$frac_intronic_res <- frac_intronic_res 

#### PLOT FUNC ####
germ_line_plot <- function(data = germ_pd, col_vector = gc_colours_abrv, var = 'mean_dnds'){
  data %>% 
    #group_by(cl_abrv) %>% 
    rename(plot_var = var) %>% 
    filter(!is.na(plot_var)) %>% 
    filter(plot_var != Inf) %>% 
    reframe(
      mean = mean(plot_var),
      lower = Rmisc::CI(plot_var, 0.99999999999999)[3],
      upper = Rmisc::CI(plot_var, 1)[1], 
      var = var(plot_var)
    ) %>% unique()# %>%  
    ggplot(aes(x = cl_abrv, y = mean, ymin = lower, ymax = upper, colour = cl_abrv)) +
    geom_pointrange() + theme_classic() + 
    scale_colour_manual(values = gc_colours_abrv) + 
    theme(legend.position = 'none') %>% 
    return()
}

##################################

#PanelA#
data = germ_plot_data$DuckF
data$UMAP <- merge(data$UMAP, pt)
umap <- UMAP_from_df(germ_plot_data$DuckF, col_vector = gc_colours)$atlas + 
  geom_point(size = 1) +
  theme(legend.position = c(0.15,0.2), 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank())

comps <- list(c("M", "L"), c("L", "Z"), c("Z", "P"), c("P", "D"), 
              c("Soma", "SpA"), c("D", "SpC"), c("SpA", "SpC"))
      #        c("Soma", "MGE"), c("MGE", "MGL"))

#Stat panels#
cell_dnds <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_dnds, fill = cl_abrv)) + 
  geom_violin() + 
  scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  theme(legend.position = 'none') + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = expression(d[N]/d[S]))
cell_piNpiS <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_piNpiS, fill = cl_abrv)) + 
  geom_violin() + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = expression(pi[N]/pi[S]))
cell_tau <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_tau, fill = cl_abrv)) + 
  geom_violin() + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = expression(tau))
cell_lncrna <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = lncrna_exp, fill = cl_abrv)) + 
  geom_violin() + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = '% lncRNA expression')
cell_intergenic <-  germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = frac_intergenic * 100, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = '% intergenic mapping')

cell_intergenic_res <-  germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = frac_intergenic_res * 100, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = '% intergenic mapping')

cell_GC3 <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_GC3, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = 'GC3')
cell_ENC <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_ENC, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  
  labs(x = "", y = 'ENC')
cell_tai <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = tai, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  labs(x = "", y = 'TAI')

cell_TFD <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_TFD, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  labs(x = "", y = 'TF density')

cell_cent <- germ_pd %>% 
  ggplot(aes(x = cl_abrv, y = mean_MFnet, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  stat_compare_means(comparisons = comps, method = 'wilcox.test', 
                     label = "p.signif", tip.length = 0)  + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  labs(x = "", y = 'Centrality')

cell_cent

plots <- list(cell_dnds, 
              cell_piNpiS, 
              cell_tau,
              cell_GC3, 
              cell_ENC,
              cell_tai,
              cell_TFD, 
              cell_cent,
              cell_lncrna, 
              cell_intergenic_res 
              )

B <- ggarrange(plotlist = plots, nrow = 5, ncol = 2, labels = LETTERS[-1], hjust = 1, 
               font.label = list(size = 18))
A <- umap %>% add_umap_axis(., size = 5)
Figure4 <- ggarrange(A,B, nrow = 1, labels = c("A", "", ""), widths = c(2.5,1.5),
                     font.label = list(size = 18))
#ggsave('plots/manuscript/figure4.pdf', Figure4, height = 9, width = 15)
#system('open plots/manuscript/figure4.pdf')


#########################

# Version 2 #
germ_line_plot2 <- function(data = germ_pd, col_vector = gc_colours_abrv, var = 'mean_dnds', lab = var, wd = 2, y_scale = NA, ac = 0.01){
  data_tmp <- data %>% 
    rename(vartmp = var)
  
  a <- data_tmp %>% 
    filter(sex == "F" & celltype == "Germ") %>% 
    ggplot(aes(x = pseudotime, y = vartmp, colour = cl_abrv)) + 
    geom_point()+ 
    theme_classic() + 
    geom_smooth(colour = 'black', method = 'loess') +
    scale_colour_manual(values = gc_colours_abrv) +
    theme(legend.position = 'none') + 
    ylim(min(data_tmp$vartmp), max(data_tmp$vartmp) * 1) + 
    labs(x = "", y = lab) + 
    scale_x_continuous(breaks = c(0,0.5, 1)) +
    scale_y_continuous(labels = scales::label_number(accuracy = ac)) + 
    # geom_violin(aes(group = cl_abrv, fill = cl_abrv),
    #             colour = NA, alpha = 0.45,
    #             width = 0.1,                 # tune to the spacing of your clusters
    #             scale = "width") +
    scale_colour_manual(values = col_vector) + 
    scale_fill_manual(values = col_vector)
    
  a  
  # 
  b <- data_tmp %>% 
    filter(!(sex == "F" & celltype == "Germ") | cl_abrv == 'D') %>% 
    ggplot(aes(x = cl_abrv, y = vartmp, fill = cl_abrv)) + 
    geom_violin() +
    theme_classic() + 
    scale_fill_manual(values = gc_colours_abrv) + 
    theme(axis.title.y = element_blank(),
          axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y  = element_blank(),
          axis.text.x  = element_text(angle = 45, hjust = 1),
          legend.position = 'none') +
    ylim(min(data_tmp$vartmp), max(data_tmp$vartmp) * 1) +
    labs(x = "", y = var)
  b
  out <-ggarrange(a,b, widths = c(3,wd), align = 'h')
  out
  return(out)
}


cell_dnds2 <- germ_pd %>% 
  germ_line_plot2(var = 'mean_dnds', 
                  lab = expression(d[N]/d[S]))
cell_dnds2
cell_piNpiS2 <- germ_pd %>% 
  germ_line_plot2(var = 'mean_piNpiS', 
  lab = expression(pi[N]/pi[S]))
cell_tau2 <- germ_pd %>% 
  germ_line_plot2(var='mean_tau', 
                  lab = expression(tau))
cell_lncrna2 <- germ_pd %>% 
  germ_line_plot2(var='lncrna_exp', 
                  lab = '% lncRNA expression')
cell_intergenic2 <-  germ_pd %>% 
  mutate(intergen = frac_intergenic * 100) %>% 
  germ_line_plot2(var='intergen', 
                  lab = '% Intergenic expression', 
                  ac = 0.1)
cell_GC32 <- germ_pd %>% 
  germ_line_plot2(var='mean_GC3', 
                  lab = 'GC3')
cell_ENC2 <- germ_pd %>% 
  germ_line_plot2(var='mean_ENC', 
                  lab = 'ENC')
cell_tai2 <- germ_pd %>% 
  germ_line_plot2(var='tai', 
                  lab = 'TAI')
cell_TFD2 <- germ_pd %>% 
  germ_line_plot2(var='mean_TFD', 
                  lab = 'TF density')
cell_cent2 <- germ_pd %>% 
  germ_line_plot2(var='mean_Fnet', 
                  lab = 'Fnet Centrality')

cell_centM <- germ_pd %>% 
  germ_line_plot2(var='mean_Mnet', 
                  lab = 'Mnet Centrality')
cell_centF <- germ_pd %>% 
  germ_line_plot2(var='mean_Fnet', 
                  lab = 'Fnet Centrality')

plots <- list(cell_dnds2, 
              cell_piNpiS2,
              cell_tau2,
              cell_ENC2,
              cell_GC32,
              cell_tai2,
              cell_TFD2, 
              cell_cent2,
              cell_lncrna2, 
              cell_intergenic2 
)


sperm_umap_data <- lapply(sperm_objs, function(obj){
  sp <- obj$species[[1]]
  if (sp == 'Duck'){
    sp = "Mallard"
  }
  MAP <- obj@reductions$germ_umap@cell.embeddings %>% 
    merge(obj@meta.data, by = "row.names") %>% 
    #rename(germ_Phase = Phase) %>% 
    mutate(celltype = ifelse(Phase == 'G1', "SpA", "SpC"))
  
  label_data <- DimPlot(obj, label = T, reduction = 'germ_umap', group.by = 'celltype')[[1]]$layers[[2]]$data
  out <- list(UMAP = MAP, LD = label_data)
  
})

B <- UMAP_from_df(sperm_umap_data$DuckM, gc_colours_abrv)$atlas %>% 
  add_umap_axis(., size = 5) 
B$layers$geom_point$aes_params$size <- 1
B$layers$geom_point$aes_params$alpha <- 1

A$layers$geom_point$aes_params$size <- 0.5

stage_levels <- c("M", "L", "Z", "P", "D", "SpC", "SpA", "Soma")
stage_labels <- c(M = "Mitotic", L = "Leptotene", Z = "Zygotene",
                  P = "Pachytene", D = "Diplotene",
                  SpC = "Cycling spermatogonia", SpA = "Arrested spermatogonia", Soma = "Soma")  # edit SpC/SpA names

leg_df <- data.frame(stage = factor(stage_levels, levels = stage_levels),
                     x = 1, y = 1)
leg_plot <- ggplot(leg_df, aes(x, y, fill = stage)) +
  geom_tile() +
  scale_fill_manual(values = unlist(gc_colours_abrv),
                    labels = stage_labels, name = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme(legend.direction = "horizontal",
        legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 11),
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0))

leg <- ggpubr::as_ggplot(ggpubr::get_legend(leg_plot))

B2 <- ggarrange(plotlist = plots, nrow = 2, ncol = 5, align = 'v', labels = LETTERS[3:100], vjust = -1.6, hjust = 0)
ver2 <- ggarrange(ggarrange(A, NULL, B,NULL,  nrow = 1, labels = c("A", "", "B", ""), widths = c(1,0.28, 1, 0.28)),NULL, 
                  B2,leg,  nrow = 4, heights = c(1, 0.1,1, 0.1))
ggsave(ver2, filename = "plots/manuscript//figure_4.pdf", height = 8, width = 10)
system('open plots/manuscript/figure_4.pdf')


############## SUP ################

cent_sup <- ggarrange(cell_centM, 
          cell_centF, labels = LETTERS)
ggsave(cent_sup, file = 'plots/manuscript/cent_sup.pdf', height = 3, width = 5)
system("open plots/manuscript/cent_sup.pdf")

#### 
a <- pt_objs$AllF %>% 
  FeaturePlot(features = 'pseudotime') + 
  theme_classic() + 
  labs(x = "UMAP-1", y = "UMAP-2", colour = '', title = '')
b <- pt_objs$AllF %>% 
  DimPlot(group.by = 'germ_stage') + 
  scale_colour_manual(values = gc_colours) + 
  labs(x = "UMAP-1", y = "UMAP-2", colour = '', title = '')
c <- pt_objs$AllF@meta.data %>% 
  ggplot(aes(x = species, fill = germ_stage)) + 
  geom_bar(position = 'dodge') + 
  theme_classic() + 
  scale_fill_manual(values = gc_colours) + 
  labs(x = "", y = "Number of cells", fill = "") + 
  theme(legend.position = 'none')

ggarrange(a,b, nrow = 1, labels = c("A", "B")) %>% 
  ggarrange(., c, nrow = 2, labels = c("", "C")) %>% 
  ggsave(., filename = "plots/manuscript/supplementary_cell_no_germ_stage.pdf")
system("open plots/manuscript/supplementary_cell_no_germ_stage.pdf")


#Pheasant
pt <- pt_objs$PheasantF@meta.data[,c("cells", "pseudotime")]

germ_pd <- germ_plot_data$PheasantF$UMAP %>% dplyr::select(germ_stage, cells, sex, stage, mitoRatio) %>% 
  merge(add_meta_list$PheasantF, all = T) %>% 
  merge(pt, all = T) %>% 
  mutate(sample = str_split(cells, "_", simplify = T)[,1]) %>% 
  mutate(germ_stage = as.character(germ_stage)) %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == 'M', cl_abrv2, cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", "SpC","SpA", 'Soma'))) %>% 
  mutate(germ_stage = ifelse(is.na(germ_stage), celltype, germ_stage))


cell_dnds2 <- germ_pd %>% 
  germ_line_plot2(var = 'mean_dnds', 
                  lab = expression(d[N]/d[S]), wd = 0.5)
cell_tau2 <- germ_pd %>% 
  germ_line_plot2(var='mean_tau', 
                  lab = expression(tau), wd = 0.5)
cell_GC3 <- germ_pd %>% 
  germ_line_plot2(var='mean_GC3', 
                  lab = 'GC3', wd = 0.5)
cell_ENC <- germ_pd %>% 
  germ_line_plot2(var='mean_ENC', 
                  lab = 'ENC', wd = 0.5)
cell_lncrna2 <- germ_pd %>% 
  germ_line_plot2(var='lncrna_exp', 
                  lab = '% lncRNA expression', wd = 0.5)
cell_intergenic2 <-  germ_pd %>% 
  germ_line_plot2(var='frac_intergenic', 
                  lab = 'Intergenic expression', wd = 0.5)


Pplots <- list(cell_dnds2, 
              cell_tau2,
              cell_GC3,
              cell_ENC,
              cell_lncrna2, 
              cell_intergenic2 
)
PPa <- ggarrange(plotlist = Pplots, nrow = 1, labels = LETTERS)


#Guineafowl
pt <- pt_objs$GuineafowlF@meta.data[,c("cells", "pseudotime")]

germ_pd <- germ_plot_data$GuineafowlF$UMAP %>% dplyr::select(germ_stage, cells, sex, stage, mitoRatio) %>% 
  merge(add_meta_list$GuineafowlF, all = T) %>% 
  merge(pt, all = T) %>% 
  mutate(sample = str_split(cells, "_", simplify = T)[,1]) %>% 
  mutate(germ_stage = as.character(germ_stage)) %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == 'M', cl_abrv2, cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", "SpC","SpA", 'Soma'))) %>% 
  mutate(germ_stage = ifelse(is.na(germ_stage), celltype, germ_stage))


cell_dnds2 <- germ_pd %>% 
  germ_line_plot2(var = 'mean_dnds', 
                  lab = expression(d[N]/d[S]), wd = 0.5)
cell_tau2 <- germ_pd %>% 
  germ_line_plot2(var='mean_tau', 
                  lab = expression(tau), wd = 0.5)
cell_GC3 <- germ_pd %>% 
  germ_line_plot2(var='mean_GC3', 
                  lab = 'GC3', wd = 0.5)
cell_ENC <- germ_pd %>% 
  germ_line_plot2(var='mean_ENC', 
                  lab = 'ENC', wd = 0.5)
cell_lncrna2 <- germ_pd %>% 
  germ_line_plot2(var='lncrna_exp', 
                  lab = '% lncRNA expression', wd = 0.5)
cell_intergenic2 <-  germ_pd %>% 
  germ_line_plot2(var='frac_intergenic', 
                  lab = 'Intergenic expression', wd = 0.5)


Gplots <- list(cell_dnds2, 
              cell_tau2,
              cell_GC3,
              cell_ENC,
              cell_lncrna2, 
              cell_intergenic2 
)
GPa <- ggarrange(plotlist = Gplots, nrow = 1, labels = LETTERS[7:100])


extra_sp_sc_index_plot <- ggarrange(PPa, GPa, nrow = 2)
ggsave('plots/manuscript/figure4_extra_species_scindex.pdf', extra_sp_sc_index_plot, height = 6, width = 12)
system('open plots/manuscript/figure4_extra_species_scindex.pdf')
