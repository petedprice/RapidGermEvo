germ_data <- germ_plot_data$GuineafowlF$UMAP[,c("cells", 'germ_stage')] %>% 
  rbind(germ_plot_data$PheasantF$UMAP[,c("cells", 'germ_stage')]) %>% 
  rbind(germ_plot_data$DuckF$UMAP[,c("cells", 'germ_stage')])




all <- rbind(plot_data$DuckF$UMAP[,c("celltype", 'stage', 'cells', 'sex', 'species')], 
             plot_data$DuckM$UMAP[,c("celltype", 'stage', 'cells', 'sex', 'species')]) %>% 
  rbind(plot_data$GuineafowlF$UMAP[,c("celltype", 'stage', 'cells', 'sex', 'species')]) %>%
  rbind(plot_data$GuineafowlM$UMAP[,c("celltype", 'stage', 'cells', 'sex', 'species')]) %>%
  rbind(plot_data$PheasantF$UMAP[,c("celltype", 'stage', 'cells', 'sex', 'species')]) %>%
  rbind(plot_data$PheasantM$UMAP[,c("celltype", 'stage', 'cells', 'sex', 'species')]) %>% 
  mutate(ct2 = ifelse(celltype == 'Germ', 'Germ', 'Somatic')) %>% 
  filter(!is.na(celltype)) %>% 
  merge(germ_data, all = T) %>% 
  mutate(ct3 = ifelse(germ_stage == 'Mitotic', "Mitotic", "Meiotic")) %>% 
  mutate(ct3 = ifelse(is.na(ct3), 'Somatic', ct3)) %>% 
  mutate(ct3 = ifelse(sex == 'M' & celltype == 'Germ', 'Mitotic', ct3)) %>% 
  mutate(ct3 = ifelse(celltype == 'Atretic germ', 'Atretic germ', ct3))

table(all$ct3)

prop_table <- all %>% 
  #filter(ct3 != "Somatic") %>% 
  select(-celltype) %>% 
  dplyr::rename(celltype = ct3) %>% 
  group_by(sex, species, celltype) %>% 
  reframe(n = n()) %>% 
  group_by(sex, species) %>%
  mutate(prop = n/sum(n)) %>% 
  select(-n) %>% 
  mutate(stage = "Embryo")


###### Testes of chicken
#https://pmc.ncbi.nlm.nih.gov/articles/PMC12690856/#Fig6
# Somatic: 8.70%.
# 
# Mitotic germ cells (spermatogonia): 3.97%.
# 
# Meiotic germ cells (spermatocytes): 20.32%.
# 
# Post-meiotic germ cells (spermatids): 67.01%

extra_propsM <- data.frame(celltype =c("Somatic", "Mitotic", "Meiotic", "Post-meiotic"), 
                          prop = c(0.087, 0.0397, 0.2032, 0.6701), 
                          sex = 'M', 
                          species = 'Chicken', 
                          stage = 'Adult')
#Female germ chicken esatimes
# Somatic: 97%
# 
# Mitotic germ: 0.3%
# 
# Meiotic germ: 2.7%

#https://pmc.ncbi.nlm.nih.gov/articles/PMC9811252/
# chicken estimate
#75,000 eggs at 7dph

#https://pmc.ncbi.nlm.nih.gov/articles/PMC7597460/
#94% of germ cells were lost so germ < 1% of final cells of ovaries
#In Turkey
extra_propsF <- data.frame(celltype =c("Somatic", "Mitotic", "Meiotic"), 
                           prop = c(0.99, 0.00, 0.01), 
                           sex = 'F', 
                           species = 'Fowl', 
                           stage = 'Adult')


#Testes of duck 
#https://pmc.ncbi.nlm.nih.gov/articles/PMC12419092/

# | Testis stage | Somatic | Mitotic germ | Meiotic germ | Post-meiotic germ | Total cells |
#   | ------------ | ------- | ------------ | ------------ | ----------------- | ----------- |
#   | IMT          | 36.11%  | 25.51%       | 25.77%       | 12.61%            | 25,690      |
#   | MT           | 28.35%  | 14.74%       | 25.61%       | 31.29%            | 26,375      |

4.23 + 0.92 + 9.59 +
2.05 + 11.71 + 11.85 +
22.11 + 9.18
extra_props_DuckM <- 
  data.frame(celltype =c("Somatic", "Mitotic", "Meiotic", "Post-meiotic"), 
                          prop = c(0.2835, 0.1474, 0.2561, 0.313), 
                          sex = 'M', 
                          species = 'Duck', 
                          stage = 'Adult')


all_props <- rbind(prop_table, extra_propsM, extra_propsF) %>% 
  rbind(extra_props_DuckM) %>% 
  mutate(HH = ifelse(stage == 'Early', "HH41", 
                     ifelse(stage == "Late", "HH45", "Adult"))) %>% 
  mutate(HH = factor(HH, levels = c("HH41", "HH45", "Adult")))

prop_fig <- all_props %>% 
  filter(species %in% c("Duck", "Fowl")) %>% 
  mutate(stage = factor(stage, levels = c("Adult", "Embryo"))) %>%
  mutate(celltype = factor(celltype, levels = c(
    "Somatic", "Mitotic", "Meiotic", "Post-meiotic", "Atretic germ"
  ))) %>% 
  ggplot(aes(y = stage, fill = celltype, x = prop)) +
  geom_bar(stat = "identity") + 
  facet_wrap(~sex, nrow = 2) + 
  scale_x_continuous(labels = scales::percent) + 
  labs(x = "% of cells", y = "", fill = "") +
  scale_fill_manual(values = c(
    "Somatic" = "darkblue", "Mitotic" = "#56B4E9", "Meiotic" = "#009E73",
    "Post-meiotic" = "#F0E442", "Atretic germ" = "#D55E00"
  )) +
  theme_classic() +
  theme(
    text = element_text(family = "Helvetica"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14), 
    axis.text.y = element_text(size = 14), 
    legend.text = element_text(size = 14),    
    axis.title.x = element_text(size = 16),     
    strip.background = element_blank(), 
    strip.text.x = element_blank(), 
    legend.position = 'top')  

prop_fig

ggsave(filename = "plots/manuscript/figure_1A.pdf", height = 3, width = 6)
system("open plots/manuscript/figure_1A.pdf")
