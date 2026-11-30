#piNpiS
stage_levels <- levels(factor(piNpiS_data$stage_sig))[-5] 
pins_sum <- piNpiS_data %>%
  filter(!is.na(piNpiS)) %>%
  group_by(celltype, sig, stage_sig) %>%
  reframe(median = median(piNpiS), ci = list(median_ci(piNpiS)), n = n()) %>%
  unnest_wider(ci) %>% 
  mutate(lower = ifelse(n <= 10, median, lower),
         upper = ifelse(n <= 10, median, upper))

piNpiS_stat_bs <-piNpiS_data %>%
  filter(class != "UB") %>%
  filter(sig != "Switch") %>% 
  group_by(celltype, stage_sig) %>%
  wilcox_test(piNpiS ~ class) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  left_join(pins_sum %>% group_by(celltype, stage_sig) %>% summarise(top = max(upper), .groups = "drop"),
            by = c("celltype", "stage_sig")) %>%
  mutate(x = match(stage_sig, stage_levels),
         xmin = x - 0.15, xmax = x + 0.15,      
         y.position = top * 1.2) %>% 
  filter(n1 >=10 & n2 >=10)



piNpiS_plot_bs <-  piNpiS_data %>% 
  filter(sig != "Switch") %>% 
  group_by(celltype, stage_sig, class) %>% 
  reframe(
    median = median(piNpiS),
    ci = list(median_ci(piNpiS)), 
    n = n(), 
    mean = mean(piNpiS)
  ) %>% 
  unnest_wider(ci) %>% 
  mutate(class = factor(class, levels = c("UB", "FB", "MB"))) %>% 
  mutate(median = ifelse(n <= 10, median, median),
         lower = ifelse(n <= 10, median, lower), 
         upper = ifelse(n <= 10, median, upper)) %>% 
  ggplot(aes(x = stage_sig, y = median, ymin = lower, ymax = upper, colour = class, alpha = n > 10)) + 
  geom_pointrange(position = position_dodge(width = 0.6)) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  scale_alpha_manual(values = c(0.2,1), guide = 'none') + 
  facet_wrap(~celltype, nrow = 1) +
  theme(legend.position = c(0.5,1),
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 14, face = "bold")) +
  labs(x = "", fill = "",  y = expression(pi[N]/pi[S]), colour = '') + 
  guides(colour = guide_legend(nrow = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  stat_pvalue_manual(piNpiS_stat_bs, label = "p.adj.signif", 
                     xmin = "xmin", xmax = "xmax",
                     y.position = "y.position", tip.length = 0, hide.ns = TRUE) + 
  ylim(0,0.3)

piNpiS_plot_bs
############## chisquared ##################




## graph ##
gd2_bs <- gd %>% 
  filter(!is.na(scldc)) %>% 
  group_by(celltype, class, stage_sig, Sex) %>%
  reframe(
    median_scldc = median(scldc),
    n = n(),
    ci = list(median_ci(scldc))
  ) %>%
  unnest_wider(ci)

gd3_bs <- gd2_bs %>% 
  group_by(celltype, Sex, stage_sig) %>% 
  reframe(upper = max(upper))

# graph_stat <- gd %>%
#   filter(class != "UB") %>% 
#   group_by(Sex, celltype, stage_sig) %>%
#   wilcox_test(scldc ~ class) %>%
#   adjust_pvalue(method = "BH") %>%     # multiple testing correction across all pairwise tests
#   add_significance("p.adj") %>%
#   add_xy_position(x = "class") %>%
#   add_x_position(x = "stage_sig", group = "class", dodge = 0.5) %>%  merge(gd3_bs) %>%
#   mutate(y.position = upper -0.8 + (y.position * 0.3))

#################
plot_func <- function(ct, df, show_y = FALSE){
  plot <- df %>% 
    filter(celltype == ct) %>% 
    ggplot(aes(x = stage_sig, y = median_scldc, ymin = lower, ymax = upper, group = class, colour = class)) + 
    geom_pointrange(position = position_dodge(width = 0.5)) + theme_classic() + 
    facet_wrap(~ Sex, ncol = 2, strip.position = "bottom") + 
    theme_classic() + 
    scale_colour_manual(values = sex_bias_col) +
    labs(x = "", fill = "",  y = 'Network Centrality') + 
    theme(
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = 'none'
    ) +
    stat_pvalue_manual(
      graph_stat[graph_stat$celltype == ct,],
      label = "p.adj.signif",
      hide.ns = TRUE,
      tip.length = 0
    ) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (show_y == FALSE){
    plot <- plot + theme(axis.text.y  = element_blank(),
                           axis.ticks.y = element_blank(),
                           axis.title.y = element_blank(),
                           axis.line.y  = element_blank())
  }
  return(plot)
}

graph_plot_bs <- lapply(c("Endothelial", "Interstitial", "Supporting", "Germ"), function(ct){plot_func(ct, df = gd2_bs, show_y = ct == "Endothelial")}) %>% 
  wrap_plots(nrow = 1)






############################ SPM ##############################
spm_sum <- spm_data %>%
  filter(!is.na(spm)) %>%
  group_by(celltype, sig, stage_sig) %>%
  reframe(median = median(spm), ci = list(median_ci(spm)), n = n()) %>%
  unnest_wider(ci) %>% 
  mutate(lower = ifelse(n <= 10, median, lower),
         upper = ifelse(n <= 10, median, upper))

stages <- levels(factor(spm_sum$stage_sig))

spm_stat_bs <- spm_data %>%
  filter(stage_sig != 'UB') %>%
  filter(sig != "Switch") %>% 
  group_by(celltype, stage_sig) %>%
  wilcox_test(spm ~ sig) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  left_join(spm_sum %>% group_by(celltype, stage_sig) %>% summarise(top = max(upper), .groups = "drop"),
            by = c("celltype", "stage_sig")) %>%
  mutate(x = match(stage_sig, stages),
         xmin = x - 0.15, xmax = x + 0.15,      # dodge_width 0.6 / 2 groups / 2
         y.position = top + 0.05) %>% 
  filter(n1 >=10 & n2 >=10)

spm_plot_bs <- spm_sum %>%
  ggplot(aes(x = stage_sig, y = median, ymin = lower, ymax = upper, colour = sig, alpha = n > 10)) + 
  geom_pointrange(position = position_dodge(width = 0.6)) + 
  facet_wrap(~celltype, nrow = 1) + 
  scale_colour_manual(values = sex_bias_col) +
  theme_classic() +
  ylim(0,1) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.text = element_text(size = 14, face = "bold")) + 
  labs(x = "", y = 'Specificity Measure \n(SPM)') + 
  stat_pvalue_manual(spm_stat_bs, label = "p.adj.signif", xmin = "xmin", xmax = "xmax",
                     y.position = "y.position", tip.length = 0, hide.ns = TRUE) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))





FigureSX <- ggarrange(piNpiS_plot_bs, 
                      spm_plot_bs + theme(strip.text = element_blank()),
                     graph_plot_bs,
                     labels = LETTERS[1:5], heights = c(3,3,3), 
                     nrow = 3, align = 'v', common.legend = T, vjust = c(2.6,0.5,0.5))
ggsave("plots/manuscript/Sup_FigureX_Fig3_alt2.pdf", height =8, width = 14)
# system("open plots/manuscript/Sup_FigureX_Fig3_alt2.pdf")

ggsave(graph_plot_bs, filename = "plots/manuscript/sup_graph_figure_bs.pdf", height = 4, width = 14)
# system("open plots/manuscript/sup_graph_figure_bs.pdf")

Figure3 <- ggarrange(piNpiS_plot_bs, 
          spm_plot_bs + theme(strip.text = element_blank()), 
          graph_plot + theme(strip.text = element_blank()), ncol = 1, align = 'v', 
          labels = LETTERS, common.legend = T, heights = c(8,7,6), vjust = c(1.6,-0.7,-0.7))
Figure3

ggsave("plots/manuscript/Sup_FigureX_Fig3_alt.pdf", height =6.5, width =6.5)
system("open plots/manuscript/Sup_FigureX_Fig3_alt.pdf")


############ TAU #############
tau_sum <- Fig3_data %>%
  filter(class != "UB") %>%
  filter(!is.na(tau)) %>% 
  filter(stage_sig != "Switch") %>%   
  group_by(celltype, sig, stage_sig) %>%
  reframe(median = median(tau), ci = list(median_ci(tau)), n = n()) %>%
  unnest_wider(ci) %>% 
  mutate(lower = ifelse(n <= 10, median, lower),
         upper = ifelse(n <= 10, median, upper))

tau_sup_stat <-Fig3_data %>%
  filter(class != "UB") %>%
  filter(!is.na(tau)) %>% 
  filter(stage_sig != "Switch") %>% 
  group_by(celltype, stage_sig) %>%
  wilcox_test(tau ~ class) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  left_join(tau_sum %>% group_by(celltype, stage_sig) %>% summarise(top = max(upper), .groups = "drop"),
            by = c("celltype", "stage_sig")) %>%
  mutate(x = match(stage_sig, stage_levels),
         xmin = x - 0.15, xmax = x + 0.15,      
         y.position = top * 1.05) %>% 
  filter(n1 >=10 & n2 >=10)


tau_sup <- Fig3_data %>% 
  filter(!is.na(tau)) %>% 
  filter(stage_sig != "Switch") %>% 
  group_by(celltype, stage_sig, class) %>% 
  reframe(
    median = median(tau),
    ci = list(median_ci(tau)), 
    n = n(), 
    mean = mean(tau)
  ) %>% 
  unnest_wider(ci) %>% 
  mutate(class = factor(class, levels = c("UB", "FB", "MB"))) %>% 
  mutate(median = ifelse(n <= 10, median, median),
         lower = ifelse(n <= 10, median, lower), 
         upper = ifelse(n <= 10, median, upper)) %>% 
  ggplot(aes(x = stage_sig, y = median, ymin = lower, ymax = upper, colour = class, alpha = n > 10)) + 
  geom_pointrange(position = position_dodge(width = 0.6)) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  scale_alpha_manual(values = c(0.2,1), guide = 'none') + 
  facet_wrap(~celltype, nrow = 1) +
  theme(legend.position = 'bottom',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) +
  labs(x = "", fill = "",  y = expression(tau), colour = '') + 
  guides(colour = guide_legend(nrow = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
   stat_pvalue_manual(tau_sup_stat, label = "p.adj.signif", 
                     xmin = "xmin", xmax = "xmax",
                     y.position = "y.position", tip.length = 0, hide.ns = TRUE)

ggsave(tau_sup, filename = "plots/manuscript/Sup_tau_fig.pdf", width = 10, height = 5)
system('open plots/manuscript/Sup_tau_fig.pdf')
