Fatlas <- UMAP_from_df(plot_data$DuckF, col_vector = species_colours)$atlas + 
   theme(legend.position = 'none',
         axis.line = element_blank()) + 
  #theme( panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
  #       axis.ticks = element_blank(),
  #       axis.line = element_blank()) + 
  labs(x = "", y = '') 

Matlas <- UMAP_from_df(plot_data$DuckM, col_vector = species_colours)$atlas+ 
  theme(legend.position = 'none',
        axis.line = element_blank()) + 
  #theme( panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
  #       axis.ticks = element_blank(),
  #       axis.line = element_blank()) + 
  labs(x = "", y = '')


legend_df <- data.frame(celltype = names(species_colours), colour = species_colours) %>% 
  filter(celltype %in% unique(c(plot_data$DuckF$UMAP$celltype, plot_data$DuckM$UMAP$celltype)))

legendtmp <- ggplot(legend_df, aes(x = celltype, y = 1, fill = celltype)) +
  geom_tile(colour = 'black') +
  scale_fill_manual(values = setNames(legend_df$colour, legend_df$celltype)) + 
  labs(fill = "") 

legend <- get_legend(legendtmp) %>% as_ggplot()

#AB <- ggarrange(Matlas, Fatlas, nrow = 2, labels = c("A", "B")) %>% ggarrange(., legend, ncol = 2, widths = c(3,1))

Fig2_data_all_sp <- tau_DGE %>% 
  filter(stage != 'all') %>% 
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  merge(z_all, by = c('species', 'gene')) %>% 
  mutate(chr2 = ifelse(!chr %in% c("A", "microA"), "Sex-linked", "Autosomal")) %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) %>% 
  filter(celltype %in% c("Endothelial", "Supporting", "Germ", "Interstitial")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  complete(celltype, sig, ED, fill = list(value = 0))

Fig2_data <- Fig2_data_all_sp %>% filter(species == 'duck')




Mstage <- UMAP_from_df(plot_data$DuckM, col_vector = species_colours)$stage +
  theme(axis.line = element_blank(),
        legend.position = 'none')+
  #theme( panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
  #       axis.ticks = element_blank(),
  #       axis.line = element_blank()) + 
  labs(x = "", y = '') +
  scale_color_manual(values = stage_cols) + 
  scale_alpha_manual(values = 0.8)
  

Fstage <- UMAP_from_df(plot_data$DuckF, col_vector = species_colours)$stage +
  theme(axis.line = element_blank(),
        legend.position = 'none')+
  #theme( panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
  #       axis.ticks = element_blank(),
  #       axis.line = element_blank()) + 
  labs(x = "", y = '') +
  scale_color_manual(values = stage_cols) + 
  scale_alpha_manual(values = 0.8)



AB <- ggarrange(Matlas %>% add_umap_axis(mid_label = "Testes"),
                Fatlas %>% add_umap_axis(mid_label = "Ovary"), nrow = 2, labels = c("A", "B"))

AB
###################### PANEL F DNDS ###################### 

PanelF_data <- 
  DGE_sum %>% 
  filter(stage != 'all') %>%
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  select(celltype, species, gene, sig, logFC, ED) %>%   # add gene (or whatever your gene ID column is called)
  pivot_wider(names_from = ED, values_from = c(logFC, sig)) %>% 
  mutate(sig_HH41 = ifelse(is.na(sig_HH41), "NoExp", sig_HH41)) %>% 
  mutate(sig_HH45 = ifelse(is.na(sig_HH45), "NoExp", sig_HH45)) %>% 
  merge(z_all, by = c('species', 'gene')) %>% 
  mutate(chr2 = ifelse(!chr %in% c("A", "microA"), "Sex-linked", "Autosomal")) %>% 
  filter(celltype %in% c("Endothelial", "Supporting", "Germ", "Interstitial")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  filter(species == 'duck') %>% 
  filter(!chr %in% c("Z", "W", "Unknown")) %>% 
  #filter(celltype == 'Germ') %>% 
  mutate(tmp = paste0(sig_HH41, sig_HH45)) %>% 
  mutate(stage_sig = case_when(
    tmp %in% c("FBFB", "MBMB") ~ "Early & Late", 
    tmp %in% c("FBUB", 'FBNoExp', "MBUB", 'MBNoExp') ~ "Early only",
    tmp %in% c("UBFB", "NoExpFB", "UBMB", "NoExpMB") ~ "Late only", 
    tmp %in% c("UBUB", "UBNoExp", "NoExpUB") ~ "UB",
    tmp %in% c("FBMB", "MBFB") ~ "Switch",
    TRUE ~ "Other"
  )) %>% 
  mutate(class = case_when(
    tmp %in% c("FBFB", "FBUB", "UBFB", "FBNoExp", "NoExpFB") ~ "FB",
    tmp %in% c("MBMB", "MBUB", "UBMB", "MBNoExp", "NoExpMB") ~ "MB",
    tmp %in% c("UBUB", "UBNoExp", "NoExpUB") ~ "UB",
    TRUE ~ "Switch"
  )) %>% 
  mutate(stage_sig = factor(stage_sig, levels = c("UB", "Early only", "Late only", "Early & Late", "Switch"))) %>% 
  filter(stage_sig != "Switch") %>% 
  merge(omegas[omegas$species == "duck",], by = c('gene', 'species'))

# panelF_stat <- PanelF_data %>%
#   filter(class != "UB") %>%
#   group_by(celltype, stage_sig) %>%
#   wilcox_test(dNdS ~ class) %>%
#   adjust_pvalue(method = "BH") %>%
#   add_significance("p.adj") %>%
#   mutate(x = stage_sig, 
#          y.position = 0.5) %>% 
#   filter(celltype == 'Germ')


x_levels <- levels(factor(PanelF_data$stage_sig))

panelF_stat <- PanelF_data %>%
  filter(class != "UB") %>%
  group_by(celltype, stage_sig) %>%
  wilcox_test(dNdS ~ class) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(celltype == "Germ") %>%
  mutate(xmin = match(stage_sig, x_levels)- 0.2 ,
         xmax = match(stage_sig, x_levels) + 0.2 ,
         y.position = c(0.17, 0.19, 0.21))

panelF_stat$emmeans_p <- c(0.0125, 0.0031, 0.0001)
panelF_stat$emmeans_stars <- c("*","**", "****")
panelF_stat$p.adj.signif = panelF_stat$emmeans_stars

PanelF_plot <-  PanelF_data %>% 
  group_by(celltype, stage_sig, class) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS)), 
    n = n(), 
    mean = mean(dNdS)
  ) %>% 
  unnest_wider(ci) %>% 
  mutate(median_dnds = ifelse(n < 10, median_dnds, median_dnds),
         lower = ifelse(n < 10, median_dnds, lower), 
         upper = ifelse(n < 10, median_dnds, upper)) %>% 
  ggplot(aes(x = stage_sig, y = median_dnds, ymin = lower, ymax = upper, colour = class, alpha = n > 10)) + 
  geom_pointrange(position = position_dodge(width = 0.6)) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  scale_alpha_manual(values = c(0.2,1), guide = 'none') + 
  facet_wrap(~celltype, nrow = 1) +
  theme(legend.position = c(0.5,1),
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 0, face = "bold")) +
  labs(x = "", fill = "",  y = expression(d[N]/d[S]), colour = '') + 
  guides(colour = guide_legend(nrow = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
   stat_pvalue_manual(panelF_stat, label = "p.adj.signif", tip.length = 0,
                       y.position = "y.position", hide.ns = TRUE) + 
  ylim(0,0.23)
PanelF_plot
##########################################################

DGE_plot <- Fig2_data %>% 
  filter(chr2 == "Autosomal") %>% 
  ggplot(aes(x = sig, fill = ED)) + 
  geom_bar(position = "dodge", colour = "black") + 
  facet_wrap(~celltype, nrow = 1, strip.position = "top") +
  theme_classic() + 
  labs(x = "", y = "Number of genes", fill = "") + 
  scale_fill_manual(values = stage_cols) + 
  theme(legend.position = 'top',
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(vjust = 1, size = 12))

CD <- ggarrange(Mstage %>% add_umap_axis(), 
                Fstage %>% add_umap_axis(), ncol = 2, labels = c("C", "D"))

CDEF <- ggarrange(CD, DGE_plot, PanelF_plot, nrow = 3, labels = c("", "E", "F"), heights = c(2,1.5,1.5))


Figure2 <- ggarrange(AB, legend, CDEF, ncol = 3, widths = c(2.5,1,4), align = 'hv')
ggsave("plots/manuscript/figure2.pdf", Figure2, height = 8, width =12)
system("open plots/manuscript/figure2.pdf")







########################### Sup Figure1 ############################
data <- plot_data$DuckF

sup_fig_func <- function(data){
  data$UMAP$celltype_save <- data$UMAP$celltype
  data$UMAP$celltype <- data$UMAP$harmony_snn_res.3
  celltypes <- sort(unique(data$UMAP$celltype)) %>% as.numeric(.)-1

  celltypes <- factor(celltypes, levels = celltypes)
  n <- length(celltypes)
  umap_cols <- setNames(
    colorRampPalette(RColorBrewer::brewer.pal(min(n, 12), "Paired"))(n),
    celltypes
  )

  label_df <- data$UMAP %>%
    group_by(harmony_snn_res.3) %>%
    summarise(umapintharmony_1 = median(umapintharmony_1),
              umapintharmony_2 = median(umapintharmony_2))

  # count_df <- data$UMAP %>%
  #   count(stage, celltype, name = "n_cells") %>%
  #   mutate(celltype = factor(celltype, levels = celltypes))


  # bar_prop <- ggplot(count_df, aes(x = stage, y = n_cells, fill = celltype)) +
  #   geom_col(position = 'fill', colour = NA, linewidth = 0.1) +
  #   scale_fill_manual(values = umap_cols) +
  #   scale_y_continuous(labels = scales::percent) +
  #   labs(x = 'Stage', y = 'Proportion of cells', fill = 'Cell type') +
  #   theme_minimal(base_size = 13) +
  #   theme(axis.text.x = element_text(angle = 45, hjust = 1))
  #bar_prop
  
  
  umap <- UMAP_from_df(data, col_vector = umap_cols, keepNA = TRUE)$atlas +
    theme(legend.position = 'none',
          axis.line = element_blank()) +
    labs(x = "", y = '') +
    geom_text_repel(data = label_df,
                    aes(x = umapintharmony_1, y = umapintharmony_2, label = harmony_snn_res.3),
                    size = 4,
                    fontface = 'bold',
                    color = 'black',
                    bg.color = 'white',   # halo behind text for readability
                    bg.r = 0.15,
                    max.overlaps = Inf,
                    seed = 42) +
    labs()
  
  umap <- umap %>% add_umap_axis()
  data$mks_full
  dp <- DP_from_df(data$DP_full_so, data$mks_full, num_or_cell = 'num', sp = 'Mallard')

  dp2 <- DP_from_df(data$DP_full, data$mks_full, num_or_cell = 'celltype', sp = 'Mallard')
  out <- ggarrange(umap, dp2, nrow = 2, align ='h') %>%
    ggarrange(., dp, ncol = 2)
  out <- list(umap, dp, dp2)
  return(out)

}

fm <- sup_fig_func(plot_data$DuckF)
ml <- sup_fig_func(plot_data$DuckM)

sup_fig_fm <- ggarrange(fm[[1]], fm[[3]], nrow = 2, align ='h', labels = c("A", "B")) %>%
  ggarrange(., fm[[2]], ncol = 2, labels = c("", "C"))
sup_fig_ml <- ggarrange(ml[[1]], ml[[3]], nrow = 2, align ='h', labels = c("D", "E")) %>%
  ggarrange(., ml[[2]], ncol = 2, labels = c("", "F"))
sup_fig_1 <- ggarrange(sup_fig_fm, sup_fig_ml, ncol = 2)
ggsave("plots/manuscript/sup_figure_umap_dotplots.pdf", sup_fig_1, height = 20, width = 35)
system("open plots/manuscript/sup_figure_umap_dotplots.pdf")






