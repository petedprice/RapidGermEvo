
## Guineafowl 

tmp <- tau_DGE %>% 
  filter(stage != 'all') %>% 
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  merge(z_all) %>% 
  #mutate(chr2 = ifelse(!chr %in% c("A", "microA"), "Sex-linked", "Autosomal")) %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) %>% 
  #filter(celltype %in% c("Supporting", "Germ")) %>% 
 # mutate(celltype = factor(celltype, levels = c("Supporting", "Germ"))) %>% 
  complete(celltype, sig, ED, fill = list(value = 0)) %>% 
  group_by(chr, gene, celltype, tau, tau_filt, species) %>% 
  reframe(sig = paste0(unique(sig)[order(unique(sig))], collapse = "")) %>% 
  mutate(sig = case_when(
    sig == "UBMB" ~ "MB",
    sig == "UBFB" ~ "FB",
    sig == "FBMB" ~ "SWAP",
    .default = sig
  )) %>% 
  #filter(!chr %in% c("Z", "W", "Unknown")) %>%
  filter(sig != "SWAP") %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) 

to_data_gui <- tmp %>% 
  mutate(species = tolower(species)) %>% 
  merge(omegas, by = c('gene', 'species')) %>% 
  #filter(celltype %in% c("Supporting", "Germ")) %>% 
  group_by(HOG, celltype) %>%
  mutate(n = dplyr::n(),
         mal_chr = chr[species == 'duck'][1],
         sign = length(unique(sig))) %>% 
  filter(n == 3) %>% 
  filter(mal_chr %in% c("A", "microA")) %>% 
  reframe(
    sign = n_distinct(sig),
    
    class = case_when(
      all(sig == "FB") ~ "FB (3/3)",
      all(sig == "MB") ~ "MB (3/3)",
      sig[species == "guineafowl"] == "MB" &
        sum(sig[species != "guineafowl"] == "MB") == 1 ~ "MB (2/3)",
      sig[species == "guineafowl"] == "FB" &
        sum(sig[species != "guineafowl"] == "FB") == 1 ~ "FB (2/3)",
      sig[species == "guineafowl"] == "MB" &
        all(sig[species != "guineafowl"] != "MB") ~ "MB (1/3)",
      sig[species == "guineafowl"] == "FB" &
        all(sig[species != "guineafowl"] != "FB") ~ "FB (1/3)",
      
      
      
      
      sig[species == "guineafowl"] == "FB" &
        ("MB" %in% sig[species != "guineafowl"]) ~ "FB_to_MB",
      
      sig[species == "guineafowl"] == "UB" &
        (sig[species == 'pheasant'] == "FB"| sig[species == 'duck'] == "FB") ~ "UB_to_FB",
      sig[species == "guineafowl"] == "UB" &
        (sig[species == 'pheasant'] == "MB"| sig[species == 'duck'] == "MB") ~ "UB_to_MB",
      
      all(sig == "UB") ~ "UB",
      
      TRUE ~ "other"
    ),
    
    dNdS = dNdS[species == "guineafowl"]
  ) %>% 
  mutate(class = factor(class, 
                        levels = c("FB (3/3)", "FB (2/3)", "FB (1/3)", "MB (3/3)", "MB (2/3)", "MB (1/3)", "UB", "UB_to_FB", 'UB_to_MB', "FB_to_MB", "other"))) 
  

to_data2 <- to_data_gui %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(!(class != 'UB' & col == "UB"))

to_stat <- to_data2 %>% 
  filter(class != "UB") %>% 
  filter(celltype != "Monocyte") %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  group_by(celltype, col) %>% 
  wilcox_test(dNdS ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.09) %>% 
  mutate(y.position = y.position * 0.13)

to_plot <- to_data2  %>%
 # filter(celltype %in% c("Supporting", "Germ")) %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS))) %>% 
  unnest_wider(ci) %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  ggplot(aes(x = class, y = median_dnds, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') +
  stat_pvalue_manual(to_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) + 
  theme(legend.position = 'none') + 
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = expression(d[N]/d[S])) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))


B <- to_data2 %>% ggplot(aes(x = class, fill = col)) + geom_bar(width =0.85) + facet_wrap(~celltype) + 
  scale_fill_manual(values = sex_bias_col) + theme_classic() + 
  theme(legend.position = 'none') + labs(x = "", y = "Number of genes") + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_blank())

guineafowl_to <- list(to_plot, B)


## Pheasant

tmp <- tau_DGE %>% 
  filter(stage != 'all') %>% 
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  merge(z_all) %>% 
  mutate(chr2 = ifelse(!chr %in% c("A", "microA"), "Sex-linked", "Autosomal")) %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) %>% 
 # filter(celltype %in% c("Supporting", "Germ")) %>% 
 # mutate(celltype = factor(celltype, levels = c("Supporting", "Germ"))) %>% 
  complete(celltype, sig, ED, fill = list(value = 0)) %>% 
  group_by(chr, gene, celltype, tau, tau_filt, species) %>% 
  reframe(sig = paste0(unique(sig)[order(unique(sig))], collapse = "")) %>% 
  mutate(sig = case_when(
    sig == "UBMB" ~ "MB",
    sig == "UBFB" ~ "FB",
    sig == "FBMB" ~ "SWAP",
    .default = sig
  )) %>% 
  #filter(!chr %in% c("Z", "W", "Unknown")) %>%
  filter(sig != "SWAP") %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) 

to_data_phe <- tmp %>% 
  mutate(species = tolower(species)) %>% 
  merge(omegas, by = c('gene', 'species')) %>% 
  #filter(celltype %in% c("Supporting", "Germ")) %>% 
  group_by(HOG, celltype) %>% 
  mutate(n = dplyr::n(),
         mal_chr = chr[species == 'duck'][1],
         sign = length(unique(sig))) %>% 
  filter(n == 3) %>% 
  filter(mal_chr %in% c("A", "microA")) %>% 
  reframe(
    sign = n_distinct(sig),
    
    class = case_when(
      all(sig == "FB") ~ "FB (3/3)",
      all(sig == "MB") ~ "MB (3/3)",
      sig[species == "pheasant"] == "MB" &
        sum(sig[species != "pheasant"] == "MB") == 1 ~ "MB (2/3)",
      sig[species == "pheasant"] == "FB" &
        sum(sig[species != "pheasant"] == "FB") == 1 ~ "FB (2/3)",
      sig[species == "pheasant"] == "MB" &
        all(sig[species != "pheasant"] != "MB") ~ "MB (1/3)",
      sig[species == "pheasant"] == "FB" &
        all(sig[species != "pheasant"] != "FB") ~ "FB (1/3)",
      
      
      
      
      sig[species == "pheasant"] == "FB" &
        ("MB" %in% sig[species != "pheasant"]) ~ "FB_to_MB",
      
      sig[species == "pheasant"] == "UB" &
        (sig[species == 'guineafowl'] == "FB"| sig[species == 'duck'] == "FB") ~ "UB_to_FB",
      sig[species == "pheasant"] == "UB" &
        (sig[species == 'guineafowl'] == "MB"| sig[species == 'duck'] == "MB") ~ "UB_to_MB",
      
      all(sig == "UB") ~ "UB",
      
      TRUE ~ "other"
    ),
    
    dNdS = dNdS[species == "pheasant"]
  ) %>% 
  mutate(class = factor(class, 
                        levels = c("FB (3/3)", "FB (2/3)", "FB (1/3)", "MB (3/3)", "MB (2/3)", "MB (1/3)", "UB", "UB_to_FB", 'UB_to_MB', "FB_to_MB", "other"))) 


to_data2 <- to_data_phe %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(!(class != 'UB' & col == "UB"))

to_stat <- to_data2 %>% 
  filter(class != "UB") %>% 
  filter(celltype != 'Monocyte') %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  group_by(celltype, col) %>% 
  wilcox_test(dNdS ~ class) %>% 
  add_xy_position(x = "class", step.increase = 0.09) %>% 
  mutate(y.position = y.position * 0.13)

to_plot <- to_data2  %>%
  #filter(celltype %in% c("Supporting", "Germ")) %>% 
  group_by(celltype, class, col) %>% 
  reframe(
    median_dnds = median(dNdS),
    ci = list(median_ci(dNdS))) %>% 
  unnest_wider(ci) %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  ggplot(aes(x = class, y = median_dnds, ymin = lower, ymax = upper, colour = col)) + 
  geom_pointrange() +
  facet_wrap(~celltype, nrow = 1) +
  theme_classic() +
  theme(legend.position = 'none') +
  stat_pvalue_manual(to_stat, label = "p.adj.signif", tip.length = 0,
                     y.position = "y.position", hide.ns = TRUE) +
  theme(legend.position = 'none') + 
  scale_colour_manual(values = sex_bias_col) + 
  labs(x = "",  y = expression(d[N]/d[S])) + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold"))


B <- to_data2 %>% ggplot(aes(x = class, fill = col)) + geom_bar(width =0.85) + facet_wrap(~celltype) + 
  scale_fill_manual(values = sex_bias_col) + theme_classic() + 
  theme(legend.position = 'none') + labs(x = "", y = "Number of genes") + 
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_blank())

pheasant_to <- list(to_plot, B)
pheasant_to[[1]]

###################################
tmp <- to_data_base %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  filter(n == 3) %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  mutate(turnover = case_when(
    class %in% c("FB (2/3)",    "FB (1/3)",    "MB (2/3)",    "MB (1/3)") ~ 'Swap',
    class %in% c("FB (3/3)", "MB (3/3)", "UB (3/3)") ~ 'Stable',
    TRUE ~ 'misc'
  )) %>% 
  filter(turnover != 'misc')

data = table(tmp$celltype, tmp$turnover)#[,1:6]
cs <- chisq.test(data)
cs$residuals

plot <- data.frame(residuals = cs$residuals)  %>% 
  mutate(residuals.Var1 = factor(residuals.Var1, levels = c("Monocyte", "Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  ggplot(aes(x = residuals.Var1, fill = residuals.Var2, y = residuals.Freq))+ geom_bar(stat = 'identity') + 
  labs(x = '', y = 'chisquared residuals', fill = '') + 
  theme_classic() + 
  scale_fill_manual(values = c("black", 'red')) + theme(legend.position = 'top')
plot
ggsave("plots/manuscript/sup_turnover_chisquared.pdf", height = 5, width = 5)
system("open plots/manuscript/sup_turnover_chisquared.pdf")
to_data_dnds <-  to_data_base %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(class == 'UB (3/3)' | col %in% c("FB", "MB")) %>%
  filter(!class %in% c("UB_to_FB", "UB_to_MB")) %>%
  filter(n == 3) %>% 
  rename(duck_gene = gene) %>% 
  select(-species) %>% 
  merge(omegas, by= c("HOG", "OG")) %>% 
  filter(species == 'duck') #%>% 
 # filter(celltype == 'Germ')


to_dnds_plot <- plot_func(to_data_dnds, "dNdS", ylab = expression(d[N]/d[S]), yscale = NULL, ylimits = c(0, 0.3), step_increase = 0.28, y_position_multiplier = 0.09) +
  ylim(0, 0.3)
to_dnds_plot



## sup TO fig
a <- to_data_base_ss %>% 
  rename(duck_gene = gene) %>% 
  select(-species) %>% 
  merge(omegas, by= c("HOG", "OG")) %>% 
  filter(species == 'duck') %>% 
  select(class, dNdS, species, HOG, celltype, col)
b <- to_data_gui %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(!col %in% c("UB", "grey")) %>% 
  select(class, dNdS, HOG, celltype, col) %>% 
  mutate(species = 'guineafowl')
c <- to_data_phe %>% 
  mutate(col = ifelse(grepl("MB", class), "MB", 
                      ifelse(grepl("FB", class), "FB", 'grey'))) %>% 
  mutate(col = ifelse(grepl("UB", class), "UB", col)) %>% 
  filter(!col %in% c("UB", "grey")) %>% 
  select(class, dNdS, HOG, celltype, col) %>% 
  mutate(species = 'pheasant')

trees <- read.nexus("data/trees/output.nex")
mcc <- maxCladeCred(trees)
keep <- c("Anas_platyrhynchos", "Numida_meleagris", "Phasianus_colchicus")
tree <- keep.tip(mcc, keep)
tree$tip.label <- c("Anas_platyrhynchos" = "duck",
                    "Numida_meleagris"   = "guineafowl",
                    "Phasianus_colchicus" = "pheasant")[tree$tip.label]

Sigma <- vcv(tree, corr = TRUE)
Sigma

extra_info <- ortho_long %>% merge(z_all) %>% 
  merge(av_exp_species) %>% 
  dplyr::select(species, gene, HOG, GC, longest_trans_length, av_exp)


model_data <- rbind(a,b,c) %>% 
  merge(extra_info) %>% 
  filter(class != 'UB (3/3)') %>% 
  filter(celltype %in% c("Endothelial", "Interstitial", "Supporting", "Germ")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  mutate(germ_soma = ifelse(celltype == 'Germ', 'G', 'S')) %>% 
  mutate(class2 = gsub("FB |MB |UB ", "", class)) %>% 
  mutate(class = unfactor(class)) %>% 
  mutate(class = factor(class, 
                        levels = c( "UB (3/3)", "FB (3/3)", "FB (2/3)", "FB (1/3)", "MB (3/3)", 
                                   "MB (2/3)", "MB (1/3)"))) %>% 
  filter(class %in% c("FB (3/3)", "FB (2/3)", "FB (1/3)",
                      "MB (3/3)", "MB (2/3)", "MB (1/3)", "UB (3/3)", "UB"))%>%
  droplevels() %>% 
  mutate(germ_soma = factor(germ_soma, levels = c("S", "G"))) %>% 
  mutate(col = factor(col, levels = c('UB', "MB", "FB")))

model_data$species <- factor(model_data$species, levels = rownames(Sigma))
model_data$dummy   <- factor(1)

dim(model_data[model_data$celltype == "Germ",])
###################

fit_phylo <- function(ct) {
  d <- model_data %>% filter(celltype == ct)
  list(
    m1 = glmmTMB(log(dNdS) ~ col +  (1|HOG) + propto(0 + species | dummy, Sigma), data = d),
    m2 = glmmTMB(log(dNdS) ~ class2 + col   + (1|HOG) + propto(0 + species | dummy, Sigma), data = d),
    m3 = glmmTMB(log(dNdS) ~ class2 *col +  (1|HOG) + propto(0 + species | dummy, Sigma), data = d),
    
    mc1 = glmmTMB(log(dNdS) ~ GC +scale(av_exp) + scale(longest_trans_length) +  (1|HOG) + propto(0 + species | dummy, Sigma), data = d),
    mc2 = glmmTMB(log(dNdS) ~ col + GC +scale(av_exp) + scale(longest_trans_length) +  (1|HOG) + propto(0 + species | dummy, Sigma), data = d),
    mc3 = glmmTMB(log(dNdS) ~ class2 + col+ GC +scale(av_exp) + scale(longest_trans_length)      + (1|HOG) + propto(0 + species | dummy, Sigma), data = d),
    mc4 = glmmTMB(log(dNdS) ~ class2 * col + GC +scale(av_exp) + scale(longest_trans_length)    + (1|HOG) + propto(0 + species | dummy, Sigma), data = d)
  )
}

plot_model_func <- function(tab){
  model_tidy <- tidy(tab, effects = "fixed", conf.int = TRUE) %>% 
    mutate(across(where(is.numeric), ~round(.x, 5))) %>% 
    filter(term != "(Intercept)")
  
  model_plot <- ggplot(model_tidy, aes(x = estimate, y = term, colour = p.value < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(
      aes(xmin = conf.low, xmax = conf.high),
      height = 0
    ) +
    geom_point(size = 3) +
    labs(
      x = expression(paste("Effect on log(", d[N]/d[S], ") (β)")),
      y = NULL
    ) +
    theme_classic() + 
    theme(legend.position = 'none') + 
    scale_colour_manual(values = c("TRUE" = "blue4", "FALSE" = "grey"))
  return(model_plot)
  
}

endo_model <- fit_phylo("Endothelial")
anova(endo_model$mc1, endo_model$mc2, endo_model$mc3,endo_model$mc4)
anova(endo_model$m1, endo_model$m2, endo_model$m3)
summary(endo_model$mc1)

endo_model$plot <- plot_model_func(endo_model$m2)
endo_model$cplot <- plot_model_func(endo_model$mc1)

inter_model <- fit_phylo("Interstitial")
anova(inter_model$m1, inter_model$m2, inter_model$m3)
anova(inter_model$mc1, inter_model$mc2, inter_model$mc3,inter_model$mc4)

summary(inter_model$m1)
inter_model$plot <- plot_model_func(inter_model$m1)
inter_model$cplot <- plot_model_func(inter_model$mc1)

sup_model <- fit_phylo("Supporting")
anova(sup_model$m1, sup_model$m2, sup_model$m3)
anova(sup_model$mc1, sup_model$mc2, sup_model$mc3,sup_model$mc4)

sup_model$plot <- plot_model_func(sup_model$m2)
sup_model$cplot <- plot_model_func(sup_model$mc1)

pairs(emmeans(sup_model$m2, ~ class2))
pairs(emmeans(sup_model$m2, ~ col))

germ_model <- fit_phylo("Germ")
anova(germ_model$mc1, germ_model$mc2, germ_model$mc3, germ_model$mc4)
anova(germ_model$m1, germ_model$m2, germ_model$m3)

summary(germ_model$m3)

germ_model$plot <-germ_model$plot <- plot_model_func(germ_model$m3)
germ_model$cplot <- plot_model_func(germ_model$mc4)


pre_plot <- ggarrange(sup_model$plot + ggtitle("Supporting"), germ_model$plot+ ggtitle("Germ"), 
                      sup_model$cplot, germ_model$cplot, labels = LETTERS, align = 'v')

ggsave("plots/manuscript/Sup_figure_phylo.png", pre_plot, width = 10, height = 6)
system("open plots/manuscript/Sup_figure_phylo.png")
ggarrange(pre_plot, post_plot, nrow = 2, align = 'v')




# Emmeans to check later #
pairs(emmeans(germ_model$m3, ~ class2 | col))
pairs(emmeans(germ_model$m3, ~ col | class2))
# 
# 
# 
# 
# 
# 
# #####################
# a <- model_data %>% filter(celltype == 'Germ')
# #  filter(class2 == '(2/3')
# table(a$col, a$class2)
# model_data %>% 
#   filter(celltype == 'Germ') %>% 
#   filter(class2 == '(2/3)')
# 
# table(model_data$class2, model_data$celltype)
# 
# 
# 
# m1 <- model_data %>% 
#   glmmTMB(log(dNdS) ~ class2 + (1|HOG) + (1|species), family = gaussian, data = .)
# summary(m1)
# 
# m2 <- model_data %>% 
#   glmmTMB(log(dNdS) ~ class2*col + (1|HOG) + (1|species), family = gaussian, data = .)
# 
# m3 <- model_data %>% 
#   glmmTMB(log(dNdS) ~ class2 + col:class2 + germ_soma:col:class2+ (1|HOG) + (1|species), family = gaussian, data = .)
# 
# summary(m3)
# anova(m1,m2,m3)
# 
# 
# emm <- emmeans(
#   m3,
#   ~ class2 * col * germ_soma,
#   type = "response"
# )
# 
# emm_df <- as.data.frame(emm)
# 
# 
# 
# 
# 
# 
# 
# 
# ##################################
# coefs <- tidy(m3, effects = "fixed", conf.int = TRUE) %>%
#   mutate(
#     class     = str_extract(term, "(FB|MB) \\(\\d/\\d\\)"),
#     germ_soma = str_extract(term, "germ_soma[A-Z]$") %>% str_remove("germ_soma"),
#     fraction  = str_extract(class, "\\d/\\d"),
#     bin_type  = str_extract(class, "^[A-Z]+"),
#     germ_soma = recode(germ_soma, G = "Germ", S = "Soma")
#   ) %>%
#   mutate(
#     fraction = fct_relevel(fraction, "1/3", "2/3", "3/3")
#   )
# 
# Plot

sup_fig <- ggarrange(
                     to_dnds_plot,
                     guineafowl_to[[1]],
                     pheasant_to[[1]],
                     labels = LETTERS, 
                     nrow = 3)

ggsave('plots/manuscript/Sup_figure_to.pdf', width = 16, height = 7)
system('open plots/manuscript/Sup_figure_to.pdf')

