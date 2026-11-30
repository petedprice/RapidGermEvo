#Single cell atlases of the developing mallard duck gonad
stat_data <- Fig2_data %>% 
  mutate(sig2 = ifelse(sig != "UB", 1, 0)) %>% 
  mutate(sig2 = ifelse(sig != "UB", 1, 0)) %>% 
  dplyr::filter(celltype %in% c("Endothelial", "Supporting", "Germ", "Interstitial")) %>% 
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  filter(!chr %in% c("W", "Z", "Unknown"))

m1 <- glmmTMB(sig2 ~stage + (1|gene) + (1|chromosome), data = stat_data, family = binomial(link = "logit"))
m2 <- glmmTMB(sig2 ~celltype + stage + (1|gene) + (1|chromosome), data = stat_data, family = binomial(link = "logit"))
m3 <- glmmTMB(sig2 ~celltype * stage + (1|gene) + (1|chromosome), data = stat_data, family = binomial(link = "logit"))

anova(m1,m2,m3)
summary(m3)

em <- emmeans(m3, pairwise ~ stage|celltype)
pw <- pairs(em, adjust = "tukey") %>% summary(infer = TRUE)
pw
model_out_table <- tidy(m3, effects = "fixed", conf.int = TRUE) %>% 
  mutate(across(where(is.numeric), ~round(.x, 5))) %>% 
  filter(term != "(Intercept)")

emmeans_out_table <- tidy(em$contrasts, effects = "fixed", conf.int = TRUE) %>% 
  mutate(across(where(is.numeric), ~round(.x, 5))) %>% 
  filter(term != "(Intercept)")

write.table(model_out_table, file = "data/manuscript/supplementary_tables/DGE_stage_model.csv", 
            sep = ",", quote = F, row.names = F)
write.table(emmeans_out_table, file = "data/manuscript/supplementary_tables/DGE_stage_contrasts.csv", 
            sep = ",", quote = F, row.names = F)


## Model 2 ##
celltypes <- c("Endothelial", "Interstitial", "Supporting", "Germ")

overlap_tab <- function(ct, bias) {
  d <- stat_data %>% filter(celltype == ct)
  early <- d %>% filter(stage == "Early", sig == bias) %>% pull(gene) %>% unique()
  late  <- d %>% filter(stage == "Late",  sig == bias) %>% pull(gene) %>% unique()
  universe <- unique(d$gene)
  matrix(c(length(intersect(early, late)),            # biased at both
           length(setdiff(early, late)),              # early only
           length(setdiff(late, early)),              # late only
           length(universe) - length(union(early, late))),  # neither
         nrow = 2,
         dimnames = list(HH45 = c("biased", "not"), HH41 = c("biased", "not")))
}



fish_tests <- expand.grid(celltype = celltypes, sig = c("FB", "MB"),
                          stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(tab = list(overlap_tab(celltype, sig)),
         two = list(fisher.test(tab)),
         gt  = list(fisher.test(tab, alternative = "greater")),
         OR = two$estimate, lower2.5 = two$conf.int[1], upper97.5 = two$conf.int[2],
         p = gt$p.value) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p, method = "fdr"),
         symb = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                          p_adj < 0.05 ~ "*", TRUE ~ ""),
         celltype = factor(celltype, levels = celltypes)) %>%
  select(celltype, sig, OR, lower2.5, upper97.5, p, p_adj, symb)


write.table(fish_tests, file = "data/manuscript/supplementary_tables/odds_ratio_overlap.csv", 
            sep = ",", quote = F, row.names = F)

ggplot(fish_tests, aes(x = sig, y = log2(OR), color = sig)) +
  geom_pointrange(
    aes(ymin = log2(lower2.5), ymax = log2(upper97.5)),
    position = position_dodge(width = 0.5), size = 0.5,
    linewidth = 0.8
  ) + facet_wrap(~celltype, nrow = 1) + 
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("FB" = "red4", "MB" = "blue3")) +
  theme_classic(base_size = 12) +
  labs(  y = bquote(atop("Stage overlap", "[" * log[2] * "(OR)]")),
         x = "", 
         fill = "") +
  theme(legend.position = "none") + 
  theme(
    strip.background = element_blank(),
    strip.text = element_blank()
  )









#############################







