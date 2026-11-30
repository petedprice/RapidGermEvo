gumap <- UMAP_from_df(germ_plot_data$GuineafowlF, col_vector = gc_colours)$atlas + 
  geom_point(size = 1) +
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank())

gdNdS <- germ_mks %>% filter(species == 'guineafowl') %>% 
  mutate(cl_abrv = cluster %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D"))) %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
  merge(omegas[omegas$species == 'guineafowl',]) %>% 
  dNdS_germ_line_plot(., col_vector = gc_colours) + 
  labs(x = "", y = "dN/dS")

gno_genes <- germ_mks %>% filter(species == 'guineafowl') %>% 
  mutate(cl_abrv = cluster %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D"))) %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
  merge(omegas[omegas$species == 'guineafowl',]) %>% 
  ggplot(aes(x = cluster, fill = cluster)) + geom_bar() + 
  scale_fill_manual(values = gc_colours) + theme_classic() + 
  theme(legend.position = 'none')

B <- ggarrange(gdNdS, gno_genes, nrow = 2)

gintergen <- germ_plot_data$GuineafowlF$UMAP %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D"))) %>% 
  ggplot(aes(x = cl_abrv, y = frac_intergenic, fill = germ_stage)) + 
  geom_boxplot() + scale_fill_manual(values = gc_colours) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = '% intergenic mapping')


gout <- ggarrange(gumap, B, gintergen, nrow = 1, labels = c("D", "E", "F"))



pumap <- UMAP_from_df(germ_plot_data$PheasantF, col_vector = gc_colours)$atlas + 
  geom_point(size = 1) +
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank())

pdNdS <- germ_mks %>% filter(species == 'pheasant') %>% 
  mutate(cl_abrv = cluster %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D"))) %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
  merge(omegas[omegas$species == 'pheasant',]) %>% 
  dNdS_germ_line_plot(., col_vector = gc_colours) + 
  labs(x = "", y = "dN/dS")

pno_genes <- germ_mks %>% filter(species == 'pheasant') %>% 
  mutate(cl_abrv = cluster %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D"))) %>% 
  filter(p_val_adj < 1e-12 & avg_log2FC > 0 & pct.1 > 0.25) %>% 
  merge(omegas[omegas$species == 'pheasant',]) %>% 
  ggplot(aes(x = cluster, fill = cluster)) + geom_bar() + 
  scale_fill_manual(values = gc_colours) + theme_classic() + 
  theme(legend.position = 'none')

B <- ggarrange(pdNdS, pno_genes, nrow = 2)


pintergen <- germ_plot_data$PheasantF$UMAP %>% 
  mutate(cl_abrv = germ_stage %>% str_split("", simplify = T) %>% .[,1]) %>% 
  mutate(cl_abrv = factor(cl_abrv, levels = c("M", "L", "Z", "P", "D"))) %>% 
  ggplot(aes(x = cl_abrv, y = frac_intergenic, fill = germ_stage)) + 
  geom_boxplot() + scale_fill_manual(values = gc_colours) + theme_classic() + 
  theme(legend.position = 'none') + 
  labs(x = "", y = '% intergenic mapping')


pout <- ggarrange(pumap, B, pintergen, nrow = 1, labels = c("G", "H", "I"))

SX_oogenesis <- ggarrange(Figure4, gout, pout, nrow = 3)

