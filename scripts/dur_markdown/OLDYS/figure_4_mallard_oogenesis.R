gc_colours = 
  list(Mitotic = 'yellow3', 
       Leptotene= 'orange',
       Zygotene = 'orange4',
       Pachytene = 'brown3',
       Diplotene = 'purple4', 
       Soma = 'grey40', 
       MGE       = '#56B4E9',  # sky blue
       MGL       = '#0072B2'   # dark blue
  )

gc_colours_abrv = 
  list(M = 'yellow3', 
       L= 'orange',
       Z = 'orange4',
       P = 'brown3',
       D = 'purple4', 
       S = 'grey40', 
       MGE       = '#56B4E9',  # sky blue
       MGL       = '#0072B2'   # dark blue
  )
umap <- UMAP_from_df(germ_plot_data$DuckF, col_vector = gc_colours)$atlas + 
  geom_point(size = 1) +
  theme(legend.position = c(0.15,0.2), 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank())

germ_mks <- germ_mks %>% 
  mutate(cl_abrv = cluster %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D")))

dNdS <- germ_mks %>% filter(species == 'duck') %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
  merge(omegas[omegas$species == 'duck',]) %>% 
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = 'dNdS') + 
  labs(x = "", y = expression(d[N]/d[S]))

piNpiS <- germ_mks %>% filter(species == 'duck') %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
  merge(popgen_mkt[popgen_mkt$site == 'all',]) %>% 
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = 'piNpiS') + 
  labs(x = "", y = expression(pi[N]/pi[S]))

tau <- germ_mks %>% filter(species == 'duck') %>% 
  merge(z) %>% 
  filter(gene_biotype == 'protein_coding') %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>%
  merge(tau_sum[tau_sum$species == "duck",], by = 'gene') %>% 
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = 'tau') + 
  labs(x = "", y = expression(tau))

GC3 <- germ_mks %>% filter(species == 'duck') %>% 
  merge(z) %>% filter(!is.na(GC3)) %>% 
  filter(gene_biotype == 'protein_coding') %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>%
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = 'GC3') + 
  labs(x = "", y = "GC3")

ENC <- germ_mks %>% filter(species == 'duck') %>% 
  merge(z) %>% filter(!is.na(GC3)) %>% 
  filter(gene_biotype == 'protein_coding') %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>%
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = "ENC") + 
  labs(x = "", y = "ENC")

lng <- germ_mks %>% filter(species == 'duck') %>% 
  merge(z) %>% #filter(!chr %in% c("W", "Z")) %>% 
  filter(gene_biotype == 'protein_coding') %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>%
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = "exonic_length") + 
  labs(x = "", y = "n_exons")

exp <- germ_mks %>% filter(species == 'duck') %>% 
  merge(av_exp_species[av_exp_species$species == 'duck',])  %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>%
  misc_germ_line_plot(., col_vector = gc_colours, top = 10000, var = "av_exp") + 
  labs(x = "", y = "Expression")

ggarrange(dNdS, piNpiS, tau, GC3, ENC, lng, exp)

# no_genes <- germ_mks %>% filter(species == 'duck') %>% 
#   filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
#   merge(omegas[omegas$species == 'duck',]) %>% 
#   ggplot(aes(x = cluster, fill = cluster)) + geom_bar() + 
#   scale_fill_manual(values = gc_colours) + theme_classic() + 
#   theme(legend.position = 'none')

BCDEF <- ggarrange(plotlist = list(dNdS, piNpiS, tau, GC3, ENC), nrow = 5, labels = c("B", "C", "D", "E", "F"), align = 'h')

nfeatures <- germ_plot_data$DuckF$UMAP %>% dplyr::select(germ_stage, cells, sex, stage) %>% 
  merge(plot_data$DuckF$UMAP[,c("cells", 'celltype', 'nFeature_RNA', 'sex', 'stage')], all = T) %>% 
  merge(plot_data$DuckM$UMAP[,c("cells", 'celltype', 'nFeature_RNA', 'sex', 'stage')],  all = T) %>% 
  filter(celltype != 'Atretic germ') %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == "M", paste0("MG", substring(stage, 1, 1)), cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', 'MGE', "MGL"))) %>% 
  ggplot(aes(x = cl_abrv, y = nFeature_RNA, fill = germ_stage)) + 
  geom_violin() + scale_fill_manual(values = gc_colours) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = 'Number of genes')

intergen <- germ_plot_data$DuckF$UMAP %>% 
  merge(add_meta_list$DuckF, all = T) %>% 
  merge(add_meta_list$DuckM, all = T) %>% 
  filter(celltype != 'Atretic germ') %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == "M", paste0("MG", substring(stage, 1, 1)), cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', 'MGE', "MGL"))) %>% 
  ggplot(aes(x = cl_abrv, y = frac_intergenic * 100, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = '% intergenic mapping')

lncrna_exp <- germ_plot_data$DuckF$UMAP %>%
  merge(add_meta_list$DuckF, all = T) %>% 
  merge(add_meta_list$DuckM, all = T) %>% 
  filter(celltype != 'Atretic germ') %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == "M", paste0("MG", substring(stage, 1, 1)), cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', 'MGE', "MGL"))) %>% 
  ggplot(aes(x = cl_abrv, y = lncrna_exp, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = '% lncRNA expression')

cell_age <- germ_plot_data$DuckF$UMAP %>% dplyr::select(germ_stage, cells) %>% 
  merge(add_meta_list$DuckF, all = T) %>% 
  merge(add_meta_list$DuckM, all = T) %>% 
  filter(celltype != 'Atretic germ') %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == "M", paste0("MG", substring(stage, 1, 1)), cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', 'MGE', "MGL"))) %>% 
  ggplot(aes(x = cl_abrv, y = mean_ages, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = 'TAI')

cell_dnds <- germ_plot_data$DuckF$UMAP %>% dplyr::select(germ_stage, cells) %>% 
  merge(add_meta_list$DuckF, all = T) %>% 
  merge(add_meta_list$DuckM, all = T) %>% 
  filter(celltype != 'Atretic germ') %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == "M", paste0("MG", substring(stage, 1, 1)), cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', 'MGE', "MGL"))) %>% 
  ggplot(aes(x = cl_abrv, y = mean_dnds, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = 'cell dN/dS')

cell_pinpis <- germ_plot_data$DuckF$UMAP %>% dplyr::select(germ_stage, cells) %>% 
  merge(add_meta_list$DuckF, all = T) %>% 
  merge(add_meta_list$DuckM, all = T) %>% 
  filter(celltype != 'Atretic germ') %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = ifelse(is.na(cl_abrv), "Soma", cl_abrv)) %>%
  mutate(cl_abrv = ifelse(celltype == 'Germ' & sex == "M", paste0("MG", substring(stage, 1, 1)), cl_abrv)) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D", 'Soma', 'MGE', "MGL"))) %>% 
  ggplot(aes(x = cl_abrv, y = mean_tau, fill = cl_abrv)) + 
  geom_violin() + scale_fill_manual(values = gc_colours_abrv) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = 'cell dN/dS')


GHIJ <- ggarrange(intergen, lncrna_exp, cell_age, cell_dnds, labels = c("G", "H", "I", "J"), nrow  = 4)
Figure4 <- ggarrange(umap, BCDEF, GHIJ, nrow = 1, labels = c("A", "", ""), widths = c(2.5,1,1))
ggsave('plots/manuscript/figure4.pdf', Figure4, height = 11, width = 16)
system('open plots/manuscript/figure4.pdf')
