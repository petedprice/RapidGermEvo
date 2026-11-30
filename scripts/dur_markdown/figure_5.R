load("data/mean_exp_celltype.RData")

to_data_base_ss <- to_data_base %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(class == 'UB (3/3)' | col %in% c("FB", "MB")) %>%
  filter(!class %in% c("UB_to_FB", "UB_to_MB")) %>%
  filter(n == 3)


to_data_base_ss %>% 
  group_by(celltype, )


 ###############
# plot_func(spm_germ, "spm", ylab = 'Specificity measure', yscale = NULL,  step_increase = 0.5, y_position_multiplier = 0.55, custom_ys = spm_ys) +
#   ylim(0, 1.2)
###########################################
plot_func <- function(data, yvar, ylab = "", yscale = NULL, ylimits = NULL, step_increase = 0.1, y_position_multiplier = 1.0, custom_ys = FALSE) {
  data_stat <- data %>%
    filter(class != "UB (3/3)") %>%
    group_by(celltype, col) %>%
    wilcox_test(as.formula(paste(yvar, "~ class"))) %>%
    add_xy_position(x = "class", step.increase = step_increase) %>%
    mutate(y.position = y.position * y_position_multiplier) %>%
    mutate(g1 = gsub("FB|MB", "", group1)) %>%
    mutate(g2 = gsub("FB|MB", "", group2)) %>%
    group_by(g1, g2) %>%
    mutate(y.position = max(y.position)) %>% ungroup()
  if (prod(custom_ys != FALSE) ==1){
    data_stat <- data_stat %>% 
      mutate(y.position = custom_ys)
  }
  
  plot <- data %>%
    group_by(celltype, class, col) %>%
    reframe(
      median_value = median(get(yvar)),
      ci = list(median_ci(get(yvar)))) %>%
    unnest_wider(ci) %>%
    ggplot(aes_string(x = "class", y = "median_value", ymin = "lower", ymax = "upper", colour = "col")) +
    geom_pointrange() +
    facet_wrap(~celltype, nrow = 1) +
    theme_classic() +
    scale_colour_manual(values = sex_bias_col) +
    stat_pvalue_manual(data_stat, label = "p.adj.signif", tip.length = 0,
                       y.position = "y.position", hide.ns = TRUE) +
    labs(x = "", y = ylab) +
    theme(legend.position = 'none',
          strip.background = element_blank(),
          strip.border = element_blank(),
          strip.text = element_text(size = 12, face = "bold"))
  return(plot)
}

#### dNdS Plot ####
to_data_dnds <-  to_data_base_ss %>% 
  rename(duck_gene = gene) %>% 
  select(-species) %>% 
  merge(omegas, by= c("HOG", "OG")) %>% 
  filter(species == 'duck') %>% 
  filter(celltype %in% c("Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Supporting", "Germ")))



to_dnds_plot <- plot_func(to_data_dnds, "dNdS", ylab = expression(d[N]/d[S]), yscale = NULL, ylimits = c(0, 0.3), step_increase = 0.28, y_position_multiplier = 0.09) +
  ylim(0, 0.3)
to_dnds_plot


#### piNpiS plot ####
to_data_pinpis <- to_data_base_ss %>% 
  merge(popgen_mkt[popgen_mkt$site == 'all',c("HOG", "piNpiS", 'sel')], by = 'HOG') %>% 
  filter(!is.na(piNpiS)) %>% 
  filter(piNpiS != Inf) 

chisq_table_germ <- to_data_pinpis %>% 
  filter(celltype == "Germ") %>% 
  group_by(class, sel) %>% 
  reframe(n = n()) %>% 
  filter(!is.na(sel)) %>% 
  pivot_wider(names_from = sel, values_from = n, values_fill = 0) %>% 
  column_to_rownames("class") %>% 
  as.matrix()

test_germ <- chisq.test(chisq_table_germ)

germ_chi_table <- test_germ$stdres %>%
  as.data.frame() %>% 
  mutate(p = c(round(test_germ$p.value,4), rep("", 6)), 
         df = c(test_germ$parameter, rep("", 6)),
         X2 = c(round(test_germ$statistic,4), rep("", 6)))  

chisq_table_sup <- to_data_pinpis %>% 
  filter(celltype == "Supporting") %>% 
  group_by(class, sel) %>% 
  reframe(n = n()) %>% 
  filter(!is.na(sel)) %>% 
  pivot_wider(names_from = sel, values_from = n, values_fill = 0) %>% 
  column_to_rownames("class") %>% 
  as.matrix()

test_sup <- chisq.test(chisq_table_sup)

sup_chi_table <- test_sup$stdres %>%
  as.data.frame() %>% 
  mutate(p = c(round(test_sup$p.value,4), rep("", 6)), 
         df = c(test_sup$parameter, rep("", 6)),
         X2 = c(round(test_sup$statistic,4), rep("", 6)))  


to_data_pinpis_plot <- plot_func(to_data_pinpis, "piNpiS", ylab = expression(pi[N]/pi[S]), yscale = NULL, ylimits = c(0, 0.2), step_increase = 0.08, y_position_multiplier = 0.01) +
  ylim(0, 0.2)

#### tau plot ####
# to_data_tau <-to_data_base_ss %>% 
#   merge(tau_sum[tau_sum$species == 'duck',], by = c('species', 'gene')) 
# tau_ys <- rep(c(0.9,1,1.1, 0.9,1,1.1), 2)
# to_data_tau_plot <- plot_func(to_data_tau, "tau_filt", ylab = expression(tau), 
#                               yscale = NULL,  step_increase = 2.8, y_position_multiplier = 0.84, 
#                               custom_ys = tau_ys) +
#   ylim(0, 1.1)
# 
# to_data_tau_plot

### SPM plot ####
spm <-  tau_list$Duck$taus[,c("gene", 'tau', 'Xhat', 'celltype', 'tau_filt', 'Xhat_filt', 'ts2')] %>% 
  group_by(gene) %>% 
  mutate(spm = Xhat_filt^2/sum(Xhat_filt^2)
  )

spm_UB <- spm %>% 
  filter(celltype %in% c("Male Germ", "Female Germ", "Granulosa", "Sertoli")) %>%
  mutate(ct2 = case_when(
    celltype %in% c("Male Germ", "Female Germ") ~ "Germ",
    celltype %in% c("Granulosa", "Sertoli") ~ "Supporting")) %>% 
  group_by(ct2, gene) %>% 
  summarise(spm = mean(spm)) %>% 
  mutate(celltype = ct2, 
         class = 'UB (3/3)') %>% 
  select(-ct2)

spm_data <- to_data_base_ss %>%
  mutate(celltype = case_when(
    col == "MB" & celltype == "Germ"       ~ "Male Germ",
    col == "FB" & celltype == "Germ"       ~ "Female Germ",
    col == "MB" & celltype == "Supporting" ~ "Sertoli",
    col == "FB" & celltype == "Supporting" ~ "Granulosa",
    TRUE ~ celltype
  )) %>%
  left_join(spm, by = c("gene", "celltype")) %>%
  left_join(spm_UB, by = c("gene", "celltype", "class"), suffix = c("", "_UB")) %>%
  mutate(spm = coalesce(spm, spm_UB)) %>%
  select(-spm_UB) %>%
  mutate(celltype = case_when(
    grepl("Germ", celltype) ~ "Germ",
    celltype %in% c("Sertoli", "Granulosa") ~ "Supporting",
    TRUE ~ celltype
  )) %>%
  mutate(celltype = factor(celltype, levels = c("Supporting", "Germ"))) %>%
  filter(!is.na(spm))%>%
  mutate(class = factor(class,
                        levels = c("FB (3/3)", "FB (2/3)", "FB (1/3)", "MB (3/3)",
                                   "MB (2/3)", "MB (1/3)", "UB (3/3)", "UB_to_FB", 'UB_to_MB', "na"))) %>%
  filter(celltype == 'Germ')

table(spm_data$class)
to_spm_plot <- plot_func(spm_data, "spm", ylab = 'SPM', yscale = NULL,  step_increase = 0.5, y_position_multiplier = 0.55,
                         custom_ys = c(0.,0.55,0.6, 0.5,0.55,0.6)) +
  ylim(0, 1.1)


to_spm_plot



#### avg exp plot ####
exp_plot_data <- to_data_base_ss %>% 
  merge(ct_mean_exp %>% filter(species == 'duck'), by = c("gene", 'celltype', 'species')) %>% 
  group_by(gene, celltype, species) %>% 
  mutate(exp = ifelse(col == "FB", Fmean, ifelse(
    col == "MB", Mmean, 
    (mean(c(Mmean, Fmean))))))


exp_plot <- plot_func(exp_plot_data, "exp", ylab = 'Average expression', yscale = NULL,  step_increase = 0.1, y_position_multiplier = 0.015) 

#######################

#### GC content ####

GC_plot_data <- to_data_base_ss %>% 
  filter(!is.na(GC))

GC_plot <- plot_func(GC_plot_data, "GC3", ylab = 'GC3', yscale = NULL,  step_increase = 0.1, y_position_multiplier = 0.8) + 
  ylim(0,1)
GC_plot


############


#### ENC ####

ENC_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(ENC))

ENC_plot <- plot_func(ENC_plot_data, "ENC", ylab = 'ENC', yscale = NULL,  step_increase = 1, y_position_multiplier = 0.9) + 
  ylim(35,60)

ENC_plot
########## Length ##########

length_plot_data <- to_data_base_ss %>% 
  filter(!is.na(longest_trans_length))

length_plot <- plot_func(length_plot_data, "longest_trans_length", ylab = 'Longest transcript length', yscale = NULL,  step_increase = 1, y_position_multiplier = 0.01)
length_plot


## DoS Plot ##
# Generalize your per-celltype chi-squared computation into a loop
celltypes <- unique(to_data_pinpis$celltype)

star_data <- map_dfr(celltypes, function(ct) {
  tab <- to_data_pinpis %>% 
    filter(celltype == ct) %>% 
    group_by(class, sel) %>% 
    reframe(n = n()) %>% 
    filter(!is.na(sel)) %>% 
    pivot_wider(names_from = sel, values_from = n, values_fill = 0) %>% 
    column_to_rownames("class") %>% 
    as.matrix()
  
  test <- chisq.test(tab)
  
  as.data.frame(test$stdres) %>% 
    rownames_to_column("class") %>% 
    pivot_longer(-class, names_to = "sel", values_to = "std_resid") %>% 
    mutate(celltype = ct,
           sig = abs(std_resid) > 1.96)
})

# Get bar heights (raw counts) to position stars correctly
bar_heights <- to_data_pinpis %>% 
  filter(!is.na(sel)) %>% 
  dplyr::count(celltype, class, col, sel)

# Merge, keep only significant cells
star_data_sig <- star_data %>% 
  left_join(bar_heights, by = c("celltype", "class", "sel")) %>% 
  mutate(label = case_when(
    std_resid < 1.96 & std_resid > -1.96 ~ "",
    std_resid > 1.96 & std_resid < 2.58 ~ "+", 
    std_resid > 2.58 & std_resid < 3.29~ "++",
    std_resid > 3.29~ "+++",
    std_resid < -1.96 & std_resid > -2.58~ "-",
    std_resid < -2.58 & std_resid > -3.29~ "--",
    std_resid < -3.29 ~ "---"
  ))

# Add to the existing plot
# to_data_sel_plot <- to_data_pinpis %>% 
#   filter(!is.na(sel)) %>% 
#   ggplot(aes(x = class, alpha = sel, fill = col, colour = 'black')) + 
#   geom_bar(position = 'dodge', colour = 'black') +
#   geom_text(data = star_data_sig, 
#             aes(x = class, y = n, label = label, group = sel), 
#             position = position_dodge(width = 0.9),
#             vjust = -0.3, colour = "black", size = 2.7, inherit.aes = FALSE) +
#   facet_wrap(~celltype, nrow = 1) +
#   theme_classic() + 
#   scale_fill_manual(values = sex_bias_col) + 
#   labs(x = "",  y = 'Number of genes', fill = '', alpha = '') + 
#   theme(legend.position = 'bottom',
#         strip.background = element_blank(),
#         strip.text = element_text(size = 12, face = "bold"))


# 
# apls_to <- list(to_dnds_plot, 
#                 to_data_pinpis_plot + theme(strip.text = element_blank()), 
#                 to_data_tau_plot + theme(strip.text = element_blank()),
#                 to_spm_plot+ theme(strip.text = element_blank()), 
#                 GC_plot + theme(strip.text = element_blank()),
#                 ENC_plot + theme(strip.text = element_blank()),
#                 to_data_sel_plot + theme(strip.text = element_blank()))
# Sup_Figure3 <- ggarrange(plotlist = apls_to, nrow = length(apls_to), labels = LETTERS, heights = c(rep(1, length(apls_to)-1), 1.2), align = 'v')
# ggsave("plots/manuscript/Sup_figure3.png", Sup_Figure3, width = 8, height = 14)
# system("open plots/manuscript/Sup_figure3.png")
# 
# 

###########################################################################

to_data_base_germ <- to_data_base %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(class == 'UB (3/3)' | col %in% c("FB", "MB")) %>%
  filter(!class %in% c("UB_to_FB", "UB_to_MB")) %>%
  filter(n == 3)  %>%
  filter(celltype == 'Germ')


#### dNdS Plot ####
to_data_dnds_germ <-  to_data_base_germ %>% 
  rename(duck_gene = gene) %>% 
  select(-species) %>% 
  merge(omegas, by= c("HOG", "OG")) %>% 
  filter(species == 'duck')

to_dnds_plot_germ <- plot_func(to_data_dnds_germ, "dNdS", ylab = expression(d[N]/d[S]), yscale = NULL, ylimits = c(0, 0.3), step_increase = 0.28, y_position_multiplier = 0.09) +
  ylim(0, 0.3)



#### piNpiS plot ####
to_data_pinpis_germ <- to_data_base_germ %>% 
  merge(popgen_mkt[popgen_mkt$site == 'all',c("HOG", "piNpiS", 'sel')], by = 'HOG') %>% 
  filter(!is.na(piNpiS)) %>% 
  filter(piNpiS != Inf) 

to_data_pinpis_plot_germ <- plot_func(to_data_pinpis_germ, "piNpiS", ylab = expression(pi[N]/pi[S]), yscale = NULL, ylimits = c(0, 0.2), step_increase = 0.08, y_position_multiplier = 0.01) +
  ylim(0, 0.2)


### SPM plot ####

spm_germ <- spm_data %>% 
  filter(celltype == 'Germ') 
spm_ys <- c(0.6,0.7,0.8, 0.6,0.7,0.8)
to_spm_plot_germ <- plot_func(spm_germ, "spm", ylab = 'Specificity measure', yscale = NULL,  step_increase = 0.5, y_position_multiplier = 0.55, custom_ys = spm_ys) +
  ylim(0,0.9)



#### ENC ####
ENC_germ <- ENC_plot_data %>% filter(celltype == 'Germ')
ENC_ys <- c(55,57, 59, 55, 57, 59)
ENC_to_plot_germ <- plot_func(ENC_germ, "ENC", ylab = 'ENC', yscale = NULL,  step_increase = 1, y_position_multiplier = 0.9, custom_ys = ENC_ys) + 
  ylim(35,60)

ENC_to_plot_germ

## DoS plot ##
star_data_sig_germ <- star_data_sig %>% filter(celltype == 'Germ')
to_data_sel_plot_germ <- to_data_pinpis %>%
  filter(celltype == 'Germ') %>% 
  filter(!is.na(sel)) %>% 
  ggplot(aes(x = class, alpha = sel, fill = col, colour = 'black')) + 
  geom_bar(colour = 'black') +
  geom_text(data = star_data_sig_germ, 
            aes(x = class, y = n, label = label, group = sel), 
            position = position_dodge(width = 0.9),
            vjust = -0.3, colour = "black", size = 2.7, inherit.aes = FALSE) +
  theme_classic() + 
  scale_fill_manual(values = sex_bias_col) + 
  labs(x = "",  y = "No' of genes", fill = '', alpha = '') + 
  theme(legend.position = 'bottom',
        strip.background = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))




############DOS2###################
plot_data_germ <- to_data_pinpis %>%
  filter(celltype == 'Germ') %>%
  filter(!is.na(sel)) %>%
  dplyr::count(class, sel, col, name = "n") %>%
  group_by(class) %>%
  arrange(class, desc(col)) %>%   # match ggplot's default stacking order — see note below
  mutate(pct  = n / sum(n),
         ymax = cumsum(pct),
         ymin = ymax - pct,
         ymid = (ymin + ymax) / 2) %>%
  ungroup()

star_data_sig_germ2 <- star_data_sig_germ %>%
  left_join(plot_data_germ %>% select(class, sel, col, ymid),
            by = c("class", "sel", "col"))   # adjust join keys to match your columns

to_data_sel_plot_germ2 <- plot_data_germ %>%
  mutate(sel = factor(sel, levels = c('relaxed selection', 'positive selection', 'neutral'))) %>% 
  ggplot(aes(x = class, y = pct, alpha = sel, fill = col)) + 
  geom_col(colour = 'black') + 
  scale_alpha_manual(values = c(1, 0.7, 0.2)) + 
  geom_text(data = star_data_sig_germ2, 
            aes(x = class, y = ymid, label = label, group = sel), 
            colour = "black", size = 2.7, inherit.aes = FALSE) +
  theme_classic() + 
  scale_fill_manual(values = sex_bias_col) + 
  scale_y_continuous(labels = scales::percent) +
  labs(x = "", y = "% of genes", fill = '', alpha = '') + 
  theme(legend.position = 'bottom',
        strip.background = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))



## Plot figure 3 ##
theme_set(theme_bw(base_family = 'Helvetica'))

strip_x <- theme(axis.text.x = element_blank(), 
                 axis.ticks.x = element_blank(),
                 axis.title.x = element_blank())

mp <- matrix_plot + strip_x
dnds_p   <- to_dnds_plot_germ + theme(strip.text = element_blank(),
                                      axis.title.y = element_text(size = 12))+ strip_x 
pinpis_p <- to_data_pinpis_plot_germ + theme(strip.text = element_blank(),
                                             axis.title.y = element_text(size = 12)) + strip_x
spm_p    <- to_spm_plot_germ + theme(strip.text = element_blank(),
                                     axis.title.y = element_text(size = 12)) + strip_x  + 
  labs(y = "SPM")#+ 
  #ylim(0,0.7)
enc_p    <- ENC_to_plot_germ + theme(strip.text = element_blank(),
                                     axis.title.y = element_text(size = 12)) + strip_x
sel_p    <- to_data_sel_plot_germ2 + guides(fill = 'none') + theme(strip.text = element_blank(), 
                                                                   axis.text.x = element_text(size = 12), 
                                                                   legend.text = element_text(size = 12), 
                                                                   axis.title.y = element_text(size = 12))
# + #strip_x + 
  # theme(legend.position = c(0.15,0.7), 
  #       legend.key.size = unit(0.4, "cm"))#  + ylim(0,1700)

tree_plot <- ggtree(tree, ladderize = FALSE, linewidth = 0.8) %<+% img_paths +
  geom_tiplab(aes(image = image), geom = "image", size = c(0.23,0.23,0.37), offset = c(31,31,41)) +
  geom_segment(x = 0, xend = 0+bar_len, y = 0.4, yend = 0.4, linewidth = 0.8) +
  annotate("text", x = 30, y = 0.05, label = paste(bar_len, "MYA"), size = 3) +
  theme_tree() +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.7))) + 
  transparent_theme
g

Figure3 <- plot_grid(mp, NULL, dnds_p, pinpis_p, spm_p, enc_p, sel_p, ncol = 1, align = "v", axis = "lr", labels = c("A", "", LETTERS[-1]), 
                     rel_heights = c(0.7,0.2,1,1,1,1,1.7),
                     hjust = 0.1) +
  theme(plot.tag = element_text(family = 'Helvetica', face = "bold", size = 18)) + 
  inset_element(
    tree_plot,
    left = 0.02, right = 0.17,   # negative left = allowed to bleed past the panel edge
    bottom = 0.855, top = 1.01,
    align_to = 'full') + 
  plot_annotation(theme = theme(plot.margin = margin(10, 10, 10, 50)))
##################################
Figure3
ggsave(file = "plots/manuscript/figure5.pdf", Figure3, width = 7, height = 9)
system("open plots/manuscript/figure5.pdf")





################################## No of TO events per CT ###############################





