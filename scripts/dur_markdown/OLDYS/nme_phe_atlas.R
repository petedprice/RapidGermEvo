## Phesant
Fatlas <- UMAP_from_df(plot_data$PheasantF, col_vector = species_colours)$atlas + 
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2')

Matlas <- UMAP_from_df(plot_data$PheasantM, col_vector = species_colours)$atlas+ 
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2')


legend_df <- data.frame(celltype = names(species_colours), colour = species_colours) %>% 
  filter(celltype %in% unique(c(plot_data$PheasantF$UMAP$celltype, plot_data$PheasantM$UMAP$celltype)))

legendtmp <- ggplot(legend_df, aes(x = celltype, y = 1, fill = celltype)) +
  geom_tile(colour = 'black') +
  scale_fill_manual(values = setNames(legend_df$colour, legend_df$celltype)) + 
  labs(fill = "") 

legend <- get_legend(legendtmp) %>% as_ggplot()

AB <- ggarrange(Matlas, Fatlas, nrow = 2, labels = c("A", "B")) %>% ggarrange(., legend, ncol = 2, widths = c(3,1))

Fig1_data <- tau_DGE %>% 
  filter(species == 'pheasant') %>% 
  filter(stage != 'all') %>% 
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  merge(zp) %>% 
  # mutate(chr2 = ifelse(!chr %in% c("A", "microA"), "Sex-linked", "Autosomal")) %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) %>% 
  filter(celltype %in% c("Endothelial", "Supporting", "Germ", "Interstitial")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  complete(celltype, sig, ED, fill = list(value = 0))



DGE_plot <- Fig1_data %>% 
  # filter(chr2 == "Autosomal") %>% 
  ggplot(aes(x = sig, fill = ED)) + 
  geom_bar(position = "dodge", colour = "black") + 
  facet_wrap(~celltype, nrow = 1, strip.position = "bottom") +
  theme_classic() + 
  labs(x = "", y = "Number of genes", fill = "") + 
  scale_fill_manual(values = stage_cols) + 
  theme(legend.position = 'top',
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(vjust = 1))



Mstage <- UMAP_from_df(plot_data$PheasantM, col_vector = species_colours)$stage +
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2') + 
  scale_color_manual(values = stage_cols)

Fstage <- UMAP_from_df(plot_data$PheasantF, col_vector = species_colours)$stage +
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2') + 
  scale_color_manual(values = stage_cols) + 
  scale_alpha_manual(values = 0.8)



AB <- ggarrange(Matlas %>% add_umap_axis(),
                Fatlas %>% add_umap_axis(), nrow = 2, labels = c("A", "B"))
CD <- ggarrange(Mstage %>% add_umap_axis(), 
                Fstage %>% add_umap_axis(), ncol = 2, labels = c("C", "D"))

CDE <- ggarrange(CD, DGE_plot, nrow = 2, labels = c("", "E"), heights = c(1,2))
#, nrow = 2, labels = c('', 'E'), align = 'hv', heights = c(1,2))


Pheasant_sup <- ggarrange(AB, CDE, ncol = 2, widths = c(3,4), align = 'hv') %>% return()

## Guineafowl 


Fatlas <- UMAP_from_df(plot_data$GuineafowlF, col_vector = species_colours)$atlas + 
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2')

Matlas <- UMAP_from_df(plot_data$GuineafowlM, col_vector = species_colours)$atlas+ 
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2')


legend_df <- data.frame(celltype = names(species_colours), colour = species_colours) %>% 
  filter(celltype %in% unique(c(plot_data$GuineafowlF$UMAP$celltype, plot_data$GuineafowlM$UMAP$celltype)))

legendtmp <- ggplot(legend_df, aes(x = celltype, y = 1, fill = celltype)) +
  geom_tile(colour = 'black') +
  scale_fill_manual(values = setNames(legend_df$colour, legend_df$celltype)) + 
  labs(fill = "") 

legend <- get_legend(legendtmp) %>% as_ggplot()



Fig1_data <- tau_DGE %>% 
  filter(species == 'guineafowl') %>% 
  filter(stage != 'all') %>% 
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  merge(zn) %>% 
  # mutate(chr2 = ifelse(!chr %in% c("A", "microA"), "Sex-linked", "Autosomal")) %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) %>% 
  filter(celltype %in% c("Endothelial", "Supporting", "Germ", "Interstitial")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  complete(celltype, sig, ED, fill = list(value = 0))



DGE_plot <- Fig1_data %>% 
  # filter(chr2 == "Autosomal") %>% 
  ggplot(aes(x = sig, fill = ED)) + 
  geom_bar(position = "dodge", colour = "black") + 
  facet_wrap(~celltype, nrow = 1, strip.position = "bottom") +
  theme_classic() + 
  labs(x = "", y = "Number of genes", fill = "") + 
  scale_fill_manual(values = stage_cols) + 
  theme(legend.position = 'top',
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(vjust = 1))



Mstage <- UMAP_from_df(plot_data$GuineafowlM, col_vector = species_colours)$stage +
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2') + 
  scale_color_manual(values = stage_cols)

Fstage <- UMAP_from_df(plot_data$GuineafowlF, col_vector = species_colours)$stage +
  theme(legend.position = 'none', 
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.ticks = element_blank(),
        axis.line = element_blank()) + 
  labs(x = "UMAP1", y = 'UMAP2') + 
  scale_color_manual(values = stage_cols) + 
  scale_alpha_manual(values = 0.8)



FG <- ggarrange(Matlas %>% add_umap_axis(),
                Fatlas %>% add_umap_axis(), nrow = 2, labels = c("F", "G"))
HI <- ggarrange(Mstage %>% add_umap_axis(), 
                Fstage %>% add_umap_axis(), ncol = 2, labels = c("H", "I"))

HIJ <- ggarrange(HI, DGE_plot, nrow = 2, labels = c("", "J"), heights = c(1,2))
#, nrow = 2, labels = c('', 'E'), align = 'hv', heights = c(1,2))


ABFG <- ggarrange(AB, FG, nrow = 2)

CDEHIJ <- ggarrange(CDE, HIJ, nrow = 2)

gui_nme_atlas <- ggarrange(ABFG, legend, CDEHIJ, ncol = 3, widths = c(3,1,4))



