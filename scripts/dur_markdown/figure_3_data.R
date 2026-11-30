Fig3_data_all_sp <-  DGE_sum %>% 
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
  #filter(stage_sig != "Switch") %>% 
  merge(av_exp_species) %>% 
  #filter(class != "SWAP") %>% 
  mutate(sig = factor(class, levels = c("UB", "FB", "MB"))) %>% 
  merge(tau_sum[,c("gene", "species", 'tau', "tau_filt")], all.x = T)

Fig3_data <- Fig3_data_all_sp %>% filter(species == 'duck') %>% 
  filter(!chr %in% c("Z", "W", "Unknown"))
  


## dNdS ##
dnds_stat <-Fig3_data %>% 
  merge(omegas[omegas$species == "duck",], by = 'gene') %>% 
  group_by(celltype) %>% 
  wilcox_test(dNdS ~ sig) %>% 
  adjust_pvalue(method = "BH") %>%     # multiple testing correction across all pairwise tests
  add_significance("p.adj") %>% 
  add_xy_position(x = "sig") %>% 
  mutate(y.position = y.position * 0.05)  # scale down to match the summarized plot's y-range; adjust factor by eye

dNdSDGE_boxplot <- Fig3_data %>% 
  merge(omegas[omegas$species == "duck",], by = 'gene') %>% 
  group_by(celltype, sig) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS))
  ) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = sig, y = median_dnds, ymin = lower, ymax = upper, colour = sig)) + 
  geom_pointrange() + theme_classic() + 
  facet_wrap(~celltype, ncol = 5) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  labs(x = "", fill = "",  y = expression(d[N]/d[S])) + 
  stat_pvalue_manual(dnds_stat, label = "p.adj.signif", tip.length = 0, 
                     y.position = "y.position", hide.ns = TRUE)# + 


## piNpiS ##
piNpiS_data <- Fig3_data %>% 
  # group_by(chr, gene, celltype, tau, tau_filt) %>% 
  # reframe(sig = paste0(unique(sig)[order(unique(sig))], collapse = "")) %>% 
  # mutate(sig = case_when(
  #   sig == "UBMB" ~ "MB",
  #   sig == "UBFB" ~ "FB",
  #   sig == "FBMB" ~ "SWAP",
  #   .default = sig
  # )) %>% 
  # filter(!chr %in% c("Z", "W", "Unknown")) %>% 
  merge(popgen_mkt, by = 'gene') %>%   filter(!is.na(piNpiS)) %>% filter(piNpiS != Inf) %>%
  filter(site == 'zfold') %>% 
  merge(z[z$species == 'duck',]) %>% 
  filter(gene_biotype == 'protein_coding') %>% 
  filter(sig != "SWAP") %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB")))

piNpiS_stat <- 
  piNpiS_data %>% 
  group_by(celltype) %>% 
  wilcox_test(piNpiS ~ sig) %>% 
  adjust_pvalue(method = "BH") %>%     # multiple testing correction across all pairwise tests
  add_significance("p.adj") %>% 
  add_xy_position(x = "sig") %>% 
  mutate(y.position = y.position * 0.005)

piNpiS_plot <- piNpiS_data %>% 
  group_by(celltype, sig) %>% 
  reframe(
    median_piNpiS = median(piNpiS),
    ci = list(median_ci(piNpiS))
  ) %>% 
  unnest_wider(ci) %>% 
  ggplot(aes(x = sig, y = median_piNpiS, ymin = lower, ymax = upper, colour = sig)) + 
  geom_pointrange() + theme_classic() + 
  facet_wrap(~celltype, ncol = 5) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  labs(x = "", fill = "", y = expression(pi[N]/pi[S])) + 
  stat_pvalue_manual(piNpiS_stat, label = "p.adj.signif", tip.length = 0, 
                     y.position = "y.position", hide.ns = TRUE)

piNpiS_plot


## tau ##
tau_stat <- Fig3_data %>% 
  group_by(celltype) %>% 
  wilcox_test(tau ~ sig) %>% 
  adjust_pvalue(method = "BH") %>%     # multiple testing correction across all pairwise tests
  add_significance("p.adj") %>% 
  add_xy_position(x = "sig", step.increase = 2) %>% 
  mutate(y.position = y.position)


tau_plot <- Fig3_data %>%
  filter(!is.na(tau)) %>%
  group_by(celltype, sig, stage_sig) %>%
  reframe(
    median_tau = median(tau),
    ci = list(median_ci(tau))
  ) %>%
  unnest_wider(ci) %>% 
  ggplot(aes(x = stage_sig, y = median_tau, ymin = lower, ymax = upper, colour = sig)) + 
  geom_pointrange() + theme_classic() + 
  facet_wrap(~celltype, ncol = 5) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  labs(x = "", fill = "",  y = expression(tau)) + 
  stat_pvalue_manual(tau_stat, label = "p.adj.signif", tip.length = 0, 
                     y.position = "y.position", hide.ns = TRUE)

## graph ##
gd <- graph_data_sum[,c("gene", "F_eigenvector", "M_eigenvector")] %>% 
  pivot_longer(cols = c("F_eigenvector", "M_eigenvector"), 
               names_to = 'Sex', 
               values_to = 'Centrality') %>% 
  mutate(Sex = ifelse(Sex == "F_eigenvector", "Fnet", "Mnet")) %>% 
  merge(Fig3_data)  %>%  
  group_by(Sex) %>% 
  mutate(scldc = scale(log(Centrality))) %>%
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) %>% 
  mutate(celltype = factor(
    celltype, 
    levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  mutate(scldc = as.numeric(scldc)) %>% 
  filter(!is.na(sig))

gd2 <- gd %>% 
  filter(!is.na(scldc)) %>% 
  group_by(celltype, sig, Sex) %>%
  reframe(
    median_scldc = median(scldc),
    ci = list(median_ci(scldc))
  ) %>%
  unnest_wider(ci)

gd3 <- gd2 %>% 
  group_by(celltype, Sex) %>% 
  reframe(upper = max(upper))




graph_stat <- gd %>%
  group_by(Sex, celltype) %>% 
  wilcox_test(scldc ~ sig) %>% 
  adjust_pvalue(method = "BH") %>%     # multiple testing correction across all pairwise tests
  add_significance("p.adj") %>% 
  add_xy_position(x = "sig") %>% 
  add_x_position(x = "Sex", group = "sig", dodge = 0.5) %>%  merge(gd3) %>%  
  mutate(y.position = upper -5 + (y.position * 1.5))

graph_plot <- gd2 %>% 
  ggplot(aes(x = Sex, y = median_scldc, ymin = lower, ymax = upper, group = sig, colour = sig)) + 
  geom_pointrange(position = position_dodge(width = 0.5)) + theme_classic() + 
  facet_wrap(~celltype, ncol = 5) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 14, face = "bold")) + 
  labs(x = "", fill = "",  y = 'Network Centrality') + 
  stat_pvalue_manual(
    graph_stat,
    label = "p.adj.signif",
    hide.ns = TRUE,
    tip.length = 0
  )

############################ SPM ##############################
spm <-  tau_list$Duck$taus[,c("gene", 'tau', 'Xhat', 'celltype', 'tau_filt', 'Xhat_filt', 'ts2')] %>% 
  group_by(gene) %>% 
  mutate(spm = Xhat^2/sum(Xhat^2)) %>% 
  mutate(dif1 = Xhat - max(Xhat),
         dif2 = Xhat * Xhat,
         dif3 = Xhat-tau_filt) %>%  
  mutate(ct2 = celltype) %>% 
  dplyr::select(spm, gene, celltype)

spm1 <- spm %>% 
  filter(celltype %in% c("Endothelial", "Interstitial"))

spm2 <- spm %>% 
  filter(celltype %in% c("Female Germ", "Male Germ", "Sertoli", "Granulosa")) %>% 
  mutate(sig = case_when(
    celltype %in% c("Sertoli", 'Male Germ') ~ "MB",
    celltype %in% c("Granulosa", "Female Germ") ~ "FB")) %>% 
  mutate(celltype = case_when(
    grepl("Germ", celltype) ~ 'Germ',
    celltype %in% c("Granulosa", "Sertoli") ~ "Supporting",
    TRUE ~ celltype,                             ))

spm3 <- spm2 %>% 
  group_by(celltype, gene) %>% 
  reframe(spm = mean(spm)) %>% 
  mutate(sig = 'UB')

#spm_final <- rbind(spm3, spm1)

spm4 <- rbind(spm2,spm3)
#spm4 <- spm3 %>% select(-(sig))

spm_data <- Fig3_data %>% dplyr::select(-c(tau, tau_filt)) %>% 
  merge(spm4, by = c("gene", "celltype", "sig"), all.x = T) %>% 
  merge(spm1, by = c("gene", "celltype"), all.x = T) %>% 
#  merge(spm_final, by = c("gene", "celltype"), all.x = T) #%>% 
  mutate(spm = coalesce(spm.x, spm.y)) %>% 
  dplyr::select(-spm.x, -spm.y)

head(spm_data)

spm_stat <- spm_data %>% 
  group_by(celltype) %>% 
  wilcox_test(spm ~ sig) %>% 
  adjust_pvalue(method = "BH") %>%     # multiple testing correction across all pairwise tests
  add_significance("p.adj") %>% 
  add_xy_position(x = "sig", step.increase = 0.07) %>% 
  mutate(y.position = y.position * 0.65)

spm_plot <- spm_data %>%
  filter(!is.na(spm)) %>%
  group_by(celltype, sig) %>%
  reframe(
    median = median(spm),
    ci = list(median_ci(spm))
  ) %>%
  unnest_wider(ci) %>% 
  ggplot(aes(x = sig, y = median, ymin = lower, ymax = upper, colour = sig)) + 
  geom_pointrange() + theme_classic() + 
  facet_wrap(~celltype, ncol = 5) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  labs(x = "", fill = "",  y = 'Specificity Measure \n(SPM)')# + 
  # stat_pvalue_manual(spm_stat, label = "p.adj.signif", tip.length = 0, 
  #                    y.position = "y.position", hide.ns = TRUE)+ ylim(0,0.45)
spm_plot



Figure3 <- ggarrange(dNdSDGE_boxplot, 
                     piNpiS_plot + theme(strip.text = element_blank()), 
                     spm_plot + theme(strip.text = element_blank()), 
                     graph_plot+ theme(strip.text = element_blank()), nrow = 4, align = 'hv', 
                     labels = LETTERS[1:5], heights = c(3,3,3,3))
Figure3



###################### Sup Figure for other species #########################
HOG_keep <- omegas %>% merge(z_all) %>% 
  filter(species %in% c("guineafowl", 'duck')) %>% 
  filter(!chr %in% c("Z", "W", "Unknown"))
length(unique(HOG_keep$HOG))

## dNdS ##
supfig_data <- Fig3_data_all_sp %>% 
  merge(omegas) %>% 
  filter(HOG %in% HOG_keep$HOG) %>% 
  group_by(celltype, stage_sig, class, species) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS))
  ) %>% 
  unnest_wider(ci)

y_pos_lookup <- supfig_data %>%
  group_by(celltype, species) %>%
  summarise(y.max = max(upper), .groups = "drop")

sp_keep <- c("pheasant", "guineafowl")

dnds_stat <- Fig3_data_all_sp %>%
  filter(class != "Switch") %>%
  merge(omegas) %>%
  filter(class != "UB", species %in% sp_keep) %>%
  group_by(species, celltype, stage_sig) %>%
  wilcox_test(dNdS ~ class) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  left_join(y_pos_lookup, by = c("celltype", "species")) %>%
  group_by(celltype, species) %>%
  arrange(stage_sig, .by_group = TRUE) %>%
  mutate(stack_order = row_number() - 1,
         y.position  = y.max * (1.03 + stack_order * 0.05)) %>%   # was 1.15 / 0.12
  ungroup()

# one shared y-axis upper limit for both species
y_top <- max(dnds_stat$y.position, na.rm = TRUE) * 1.08

plots <- lapply(sp_keep, function(sp) {
  data <- supfig_data %>%
    filter(species == sp, class != "Switch") %>%
    mutate(n = n(), lower = ifelse(n < 10, median_dnds, lower),
           upper = ifelse(n < 10, median_dnds, upper))
  
  x_levels <- levels(factor(data$stage_sig))
  stat_tmp <- dnds_stat %>%
    filter(species == sp) %>%
    mutate(xmin = match(stage_sig, x_levels) - 0.15,
           xmax = match(stage_sig, x_levels) + 0.15)
  
  ggplot(data, aes(x = stage_sig, y = median_dnds, ymin = lower, ymax = upper,
                   colour = class)) +
    geom_pointrange(position = position_dodge(width = 0.6)) +
    theme_classic() +
    scale_colour_manual(values = sex_bias_col) +
    facet_wrap(~celltype, nrow = 1) +
    theme(legend.position = c(0.5, 1),
          strip.background = element_blank(),
          strip.text = element_text(size = 0, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 10)) +
    labs(x = "", y = expression(d[N]/d[S]), colour = "") +
    guides(colour = guide_legend(nrow = 1)) +
    stat_pvalue_manual(stat_tmp, label = "p.adj.signif", tip.length = 0,
                       y.position = "y.position", hide.ns = TRUE) +
    coord_cartesian(ylim = c(0, y_top))
})

rm_text <- theme(strip.text = element_text(size = 10, face = "bold", colour = NA))

plots2 <- list(plots[[1]], plots[[2]] + rm_text)

dNdS_all_sp_plot <- ggarrange(plotlist = plots2, labels = LETTERS, nrow = 2,
                              align = "hv", common.legend = T)
ggsave("plots/manuscript/SX_dNdS_all_sp.pdf", plot = dNdS_all_sp_plot, height = 5, width = 7)
system("open plots/manuscript/SX_dNdS_all_sp.pdf")
