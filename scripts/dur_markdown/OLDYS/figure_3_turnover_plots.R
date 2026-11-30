load("data/mean_exp_celltype.RData")

to_data_base_ss <- to_data_base %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(class == 'UB (3/3)' | col %in% c("FB", "MB")) %>%
  filter(!class %in% c("UB_to_FB", "UB_to_MB")) %>%
  filter(n == 3)  %>%
  mutate(celltype = factor(celltype, levels = c("Supporting", "Germ"))) #%>% 
  #filter(celltype == 'Germ')





###########################################

#### dNdS Plot ####
to_data_dnds <-  to_data_base_ss %>% 
  rename(duck_gene = gene) %>% 
  select(-species) %>% 
  merge(omegas, by= c("HOG", "OG"))

to_data_dnds2 <- to_data_dnds %>% 
  filter(species == 'duck')

to_data_dnds_stat <- to_data_dnds2 %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(dNdS ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.18) %>% 
  mutate(y.position = y.position * 0.09) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>%
  mutate(g2 = gsub("FB|MB", "", group2)) %>%
  group_by(g1, g2) %>%
  mutate(y.position = max(y.position)) %>% ungroup()

to_dnds_plot <- to_data_dnds2  %>%
  group_by(celltype, class, col) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_dnds, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') +
  stat_pvalue_manual(to_data_dnds_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  theme(legend.position = 'none') + 
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = expression(d[N]/d[S])) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))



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

to_data_pinpis_stat <- to_data_pinpis %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(piNpiS ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.08) %>% 
  mutate(y.position = y.position * 0.01) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

to_data_pinpis_plot <- to_data_pinpis %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_piNpiS = median(piNpiS),
    ci = list(median_ci(piNpiS))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_piNpiS, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  scale_colour_manual(values = sex_bias_col) + 
  stat_pvalue_manual(to_data_pinpis_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  labs(x = "",  y = expression(pi[N]/pi[S])) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))

#### tau plot ####
to_data_tau <-to_data_base_ss %>% 
  merge(tau_sum[tau_sum$species == 'duck',], by = 'gene') 

to_data_tau_stat <- to_data_tau %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(tau ~ class) %>% 
  add_xy_position(x = "class", step.increase = 2.8) %>% 
  mutate(y.position = y.position * 0.84) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

to_data_tau_plot <- to_data_tau %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_tau = median(tau_filt),
    ci = list(median_ci(tau_filt))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_tau, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  scale_colour_manual(values = sex_bias_col) + 
  stat_pvalue_manual(to_data_tau_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  labs(x = "",  y = expression(tau)) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))




### SPM plot ####
spm <-  tau_list$Duck$taus[,c("gene", 'tau', 'Xhat', 'celltype', 'tau_filt', 'Xhat_filt', 'ts2')] %>% 
  group_by(gene) %>% 
  mutate(spm = Xhat_filt^2/sum(Xhat_filt^2)
  )
   
spm_data <-to_data_base_ss %>% 
  mutate(celltype = case_when(
    col == 'MB' & celltype == "Germ" ~ "Male Germ",
    col == 'FB' & celltype == "Germ" ~ "Female Germ",
    col == 'MB' & celltype == "Supporting" ~ "Sertoli",
    col == 'FB' & celltype == "Supporting" ~ "Granulosa",
    
    TRUE ~ celltype
  )) %>% 
  merge(spm) %>% 
  mutate(celltype = case_when(
    grepl("Germ", celltype) ~ "Germ",
    celltype %in% c("Sertoli", 'Granulosa') ~ 'Supporting',
    TRUE ~ celltype
  )) %>% 
  mutate(celltype = factor(celltype, levels = c("Supporting", "Germ")))


# to_data_dif_stat <- to_data_tau_dif %>% 
#   filter(class != "UB (3/3)") %>% 
#   group_by(celltype, col) %>% 
#   wilcox_test(dif3 ~ class) %>% 
#   add_xy_position(x = "class", step.increase = 1) %>% 
#   mutate(y.position = rep(c(0.1,0.2,0.3),4))

to_spm_plot <- spm_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_tau = median(spm),
    ci = list(median_ci(spm))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_tau, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'SPM') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))
to_spm_plot 





#### avg exp plot ####
exp_plot_data <- to_data_base_ss %>% 
  merge(ct_mean_exp %>% filter(species == 'duck'), by = c("gene", 'celltype', 'species')) %>% 
  group_by(gene, celltype, species) %>% 
  mutate(exp = ifelse(col == "FB", Fmean, ifelse(
    col == "MB", Mmean, 
    (mean(c(Mmean, Fmean))))))

 
exp_plot_data_stat <- exp_plot_data %>%
  filter(class != "UB (3/3)") %>%
  group_by(celltype, col) %>%
  wilcox_test(exp ~ class) %>%
  add_xy_position(x = "class", step.increase = 0.1) %>%
  mutate(y.position = y.position * 0.015) %>%
  mutate(g1 = gsub("FB|MB", "", group1)) %>%
  mutate(g2 = gsub("FB|MB", "", group2)) %>%
  group_by(g1, g2) %>%
  mutate(y.position = max(y.position)) %>% ungroup()

exp_plot <- exp_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(exp),
    ci = list(median_ci(exp))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  stat_pvalue_manual(exp_plot_data_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'Average expression') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))

#######################

#### GC content ####

GC_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(GC))

GC_plot_data_stat <- GC_plot_data %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(GC3 ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.1) %>% 
  mutate(y.position = y.position * 0.8) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

GC_plot <- GC_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(GC3),
    ci = list(median_ci(GC3))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  stat_pvalue_manual(GC_plot_data_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'GC3') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))
GC_plot

############


#### ENC ####

ENC_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(ENC))

ENC_plot_data_stat <- ENC_plot_data %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(ENC ~ class) %>% 
  add_xy_position(x = "class", step.increase = 1) %>% 
  mutate(y.position = y.position * 0.9) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

ENC_plot <- ENC_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(ENC),
    ci = list(median_ci(ENC))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  stat_pvalue_manual(ENC_plot_data_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'ENC') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))
ENC_plot


########## Length ##########

length_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(longest_trans_length))

length_plot <- length_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(exonic_length),
    ci = list(median_ci(exonic_length))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'length') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))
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
to_data_sel_plot <- to_data_pinpis %>% 
  filter(!is.na(sel)) %>% 
  ggplot(aes(x = class, alpha = sel, fill = col, colour = 'black')) + 
  geom_bar(position = 'dodge', colour = 'black') +
  geom_text(data = star_data_sig, 
            aes(x = class, y = n, label = label, group = sel), 
            position = position_dodge(width = 0.9),
            vjust = -0.3, colour = "black", size = 2.7, inherit.aes = FALSE) +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() + 
  scale_fill_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'Number of genes', fill = '', alpha = '') + 
  theme(legend.position = 'bottom',
        strip.background = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))



apls_to <- list(to_dnds_plot, 
                to_data_pinpis_plot + theme(strip.text = element_blank()), 
                to_spm_plot+ theme(strip.text = element_blank()), 
                GC_plot + theme(strip.text = element_blank()),
                ENC_plot + theme(strip.text = element_blank()),
                to_data_sel_plot + theme(strip.text = element_blank()))
Sup_Figure3 <- ggarrange(plotlist = apls_to, nrow = length(apls_to), labels = LETTERS, heights = c(rep(1, length(apls_to)-1), 1.2), align = 'v')
ggsave("plots/manuscript/Sup_figure3.pdf", Sup_Figure3, width = 8, height = 14)
system("open plots/manuscript/Sup_figure3.pdf")





#######################################################

#######################################################

#######################################################

to_data_base_ss <- to_data_base %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(class == 'UB (3/3)' | col %in% c("FB", "MB")) %>%
  filter(!class %in% c("UB_to_FB", "UB_to_MB")) %>%
  filter(n == 3)  %>%
  mutate(celltype = factor(celltype, levels = c("Supporting", "Germ"))) %>% 
  filter(celltype == 'Germ')


#### dNdS Plot ####
to_data_dnds <-  to_data_base_ss %>% 
  rename(duck_gene = gene) %>% 
  select(-species) %>% 
  merge(omegas, by= c("HOG", "OG"))

to_data_dnds2 <- to_data_dnds %>% 
  filter(species == 'duck')

to_data_dnds_stat <- to_data_dnds2 %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(dNdS ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.28) %>% 
  mutate(y.position = y.position * 0.09) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>%
  mutate(g2 = gsub("FB|MB", "", group2)) %>%
  group_by(g1, g2) %>%
  mutate(y.position = max(y.position)) %>% ungroup()

to_dnds_plot <- to_data_dnds2  %>%
  group_by(celltype, class, col) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_dnds, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') +
  stat_pvalue_manual(to_data_dnds_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  theme(legend.position = 'none') + 
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = expression(d[N]/d[S])) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  ylim(0,0.3)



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



sup_chi_table <- test_sup$stdres %>%
  as.data.frame() %>% 
  mutate(p = c(round(test_sup$p.value,4), rep("", 6)), 
         df = c(test_sup$parameter, rep("", 6)),
         X2 = c(round(test_sup$statistic,4), rep("", 6)))  

to_data_pinpis_stat <- to_data_pinpis %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(piNpiS ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.08) %>% 
  mutate(y.position = y.position * 0.01) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

to_data_pinpis_plot <- to_data_pinpis %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_piNpiS = median(piNpiS),
    ci = list(median_ci(piNpiS))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_piNpiS, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  scale_colour_manual(values = sex_bias_col) + 
  stat_pvalue_manual(to_data_pinpis_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  labs(x = "",  y = expression(pi[N]/pi[S])) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  ylim(0,0.2)


#### tau plot ####
to_data_tau <-to_data_base_ss %>% 
  merge(tau_sum[tau_sum$species == 'duck',], by = 'gene') 

to_data_tau_stat <- to_data_tau %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(tau ~ class) %>% 
  add_xy_position(x = "class", step.increase = 2.8) %>% 
  mutate(y.position = y.position * 0.84) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

to_data_tau_plot <- to_data_tau %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_tau = median(tau_filt),
    ci = list(median_ci(tau_filt))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_tau, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  scale_colour_manual(values = sex_bias_col) + 
  stat_pvalue_manual(to_data_tau_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  labs(x = "",  y = expression(tau)) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))




### SPM plot ####
spm <-  tau_list$Duck$taus[,c("gene", 'tau', 'Xhat', 'celltype', 'tau_filt', 'Xhat_filt', 'ts2')] %>% 
  group_by(gene) %>% 
  mutate(spm = Xhat_filt^2/sum(Xhat_filt^2)
  )

spm_data <-to_data_base_ss %>% 
  mutate(celltype = case_when(
    col == 'MB' & celltype == "Germ" ~ "Male Germ",
    col == 'FB' & celltype == "Germ" ~ "Female Germ",
    col == 'MB' & celltype == "Supporting" ~ "Sertoli",
    col == 'FB' & celltype == "Supporting" ~ "Granulosa",
    
    TRUE ~ celltype
  )) %>% 
  merge(spm) %>% 
  mutate(celltype = case_when(
    grepl("Germ", celltype) ~ "Germ",
    celltype %in% c("Sertoli", 'Granulosa') ~ 'Supporting',
    TRUE ~ celltype
  )) %>% 
  mutate(celltype = factor(celltype, levels = c("Supporting", "Germ")))


spm_stat <- spm_data %>%
  filter(class != "UB (3/3)") %>%
  group_by(celltype, col) %>%
  wilcox_test(spm ~ class) %>%
  add_xy_position(x = "class", step.increase = 1) %>%
  mutate(y.position = rep(c(0.6,0.67,0.74),2))

to_spm_plot <- spm_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_tau = median(spm),
    ci = list(median_ci(spm))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median_tau, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  stat_pvalue_manual(spm_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'SPM') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  ylim(0,0.75)
to_spm_plot 





#### avg exp plot ####
exp_plot_data <- to_data_base_ss %>% 
  merge(ct_mean_exp %>% filter(species == 'duck'), by = c("gene", 'celltype', 'species')) %>% 
  group_by(gene, celltype, species) %>% 
  mutate(exp = ifelse(col == "FB", Fmean, ifelse(
    col == "MB", Mmean, 
    (mean(c(Mmean, Fmean))))))


exp_plot_data_stat <- exp_plot_data %>%
  filter(class != "UB (3/3)") %>%
  group_by(celltype, col) %>%
  wilcox_test(exp ~ class) %>%
  add_xy_position(x = "class", step.increase = 0.1) %>%
  mutate(y.position = y.position * 0.015) %>%
  mutate(g1 = gsub("FB|MB", "", group1)) %>%
  mutate(g2 = gsub("FB|MB", "", group2)) %>%
  group_by(g1, g2) %>%
  mutate(y.position = max(y.position)) %>% ungroup()

exp_plot <- exp_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(exp),
    ci = list(median_ci(exp))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  stat_pvalue_manual(exp_plot_data_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'Average expression') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))

#######################

#### GC content ####

GC_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(GC))

GC_plot_data_stat <- GC_plot_data %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
  wilcox_test(GC3 ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.1) %>% 
  mutate(y.position = y.position * 0.8) %>% 
  mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  mutate(g2 = gsub("FB|MB", "", group2)) %>% 
  group_by(g1, g2) %>% 
  mutate(y.position = max(y.position)) %>% ungroup()

GC_plot <- GC_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(GC3),
    ci = list(median_ci(GC3))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  stat_pvalue_manual(GC_plot_data_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'GC3') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))
GC_plot

############


#### ENC ####

ENC_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(ENC))

ENC_plot_data_stat <- ENC_plot_data %>% 
  filter(class != "UB (3/3)") %>% 
  group_by(celltype, col) %>% 
   wilcox_test(ENC ~ class) %>%
  mutate(y.position = c(55,57,59,55,57,59))
  # add_xy_position(x = "class", step.increase = 1) %>% 
  # mutate(y.position = y.position * 0.9) %>% 
  # mutate(g1 = gsub("FB|MB", "", group1)) %>% 
  # mutate(g2 = gsub("FB|MB", "", group2)) #%>% 
  # group_by(g1, g2) %>% 
  # mutate(y.position = max(y.position)) %>% ungroup()

ENC_plot <- ENC_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(ENC),
    ci = list(median_ci(ENC))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  stat_pvalue_manual(ENC_plot_data_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'ENC') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  ylim(35,62)
ENC_plot


########## Length ##########

length_plot_data <- to_data_base_ss %>% 
  merge(av_exp_species %>% filter(species == 'duck')) %>% 
  filter(!is.na(longest_trans_length))

length_plot <- length_plot_data %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median = median(exonic_length),
    ci = list(median_ci(exonic_length))) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = class, y = median, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') + 
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = 'length') + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))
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
to_data_sel_plot <- to_data_pinpis %>% 
  filter(!is.na(sel)) %>% 
  ggplot(aes(x = class, alpha = sel, fill = col, colour = 'black')) + 
  geom_bar(position = 'dodge', colour = 'black') +
  geom_text(data = star_data_sig, 
            aes(x = class, y = n, label = label, group = sel), 
            position = position_dodge(width = 0.9),
            vjust = -0.3, colour = "black", size = 2.7, inherit.aes = FALSE) +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() + 
  scale_fill_manual(values = sex_bias_col) + 
  labs(x = "",  y = "No' of genes", fill = '', alpha = '') + 
  theme(legend.position = 'bottom',
        strip.background = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  ylim(0,1600)


# 
# apls_to <- list(to_dnds_plot, 
#                 to_data_pinpis_plot + theme(strip.text = element_blank()), 
#                 to_spm_plot+ theme(strip.text = element_blank()), 
#                 GC_plot + theme(strip.text = element_blank()),
#                 ENC_plot + theme(strip.text = element_blank()),
#                 to_data_sel_plot + theme(strip.text = element_blank()))
# Figure3 <- ggarrange(plotlist = apls_to, nrow = length(apls_to), labels = LETTERS, heights = c(rep(1, length(apls_to)-1), 1.2), align = 'v')
# ggsave("plots/manuscript/Sup_figure3.pdf", Figure3, width = 8, height = 14)
# system("open plots/manuscript/Sup_figure3.pdf")

