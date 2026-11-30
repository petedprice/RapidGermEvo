### Check if graph data results are because of differences in network size between males and females ###

## graph ##
gd <- graph_data_sum[,c("gene", "F_eigenvector", "M_eigenvector")] %>% 
  pivot_longer(cols = c("F_eigenvector", "M_eigenvector"), 
               names_to = 'Sex', 
               values_to = 'Centrality') %>% 
  mutate(Sex = ifelse(Sex == "F_eigenvector", "Fnet", "Mnet")) %>% 
  merge(Fig3_data)  %>%  group_by(Sex) %>% 
  mutate(scldc = scale(log(Centrality))) %>%
  mutate(sig = factor(class, levels = c("UB", "FB", "MB"))) %>% 
  mutate(celltype = factor(
    celltype, 
    levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>% 
  mutate(scldc = as.numeric(scldc)) %>% 
  filter(class != 'Switch')

gd2 <- gd %>% 
  filter(!is.na(scldc)) %>% 
  group_by(celltype, sig, Sex) %>%
  reframe(
    median_scldc = median(scldc),
    ci = list(median_ci(scldc))
  ) %>%
  unnest_wider(ci)


graph_plot <- gd2 %>% 
  ggplot(aes(x = Sex, y = median_scldc, ymin = lower, ymax = upper, group = sig, colour = sig)) + 
  geom_pointrange(position = position_dodge(width = 0.5)) + theme_classic() + 
  facet_wrap(~celltype, ncol = 5) + theme_classic() + 
  scale_colour_manual(values = sex_bias_col) +
  theme(legend.position = 'none',
        strip.background = element_blank(),
        strip.border = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) + 
  labs(x = "", fill = "",  y = 'Scaled Eigenvector centralitiy') + 
  stat_pvalue_manual(
    graph_stat,
    label = "p.adj.signif",
    hide.ns = TRUE,
    tip.length = 0
  )


##################

graph_data$F_Mallard_ED$summary %>% 
  reframe(no_tips = sum(degree ==1))

graph_data$M_Mallard_ED$summary %>% 
  reframe(no_tips = sum(degree ==1))


table(Fig2_data$sig, Fig2_data$celltype)



# total node count per network - if F networks are just bigger, that alone
# could produce systematically lower average centrality
net_sizes <- map_dfr(names(graph_data), function(nm) {
  data.frame(
    network = nm,
    n_nodes = nrow(graph_data[[nm]]$summary),
    n_tips = sum(graph_data[[nm]]$summary$degree == 1),
    prop_tips = mean(graph_data[[nm]]$summary$degree == 1)
  )
})
net_sizes


############
permute_centrality_null <- function(data, celltype_i, sex_i, sig_i, n_perm = 1000) {
  pool <- data %>% filter(celltype == celltype_i, Sex == sex_i, !is.na(scldc))
  n_sig <- sum(pool$sig == sig_i)
  null_medians <- replicate(n_perm, {
    median(sample(pool$scldc, size = n_sig, replace = FALSE))
  })
  
  observed <- median(pool$scldc[pool$sig == sig_i])
  
  data.frame(
    celltype = celltype_i, Sex = sex_i, sig = sig_i,
    observed_median = observed,
    null_mean = mean(null_medians),
    null_lower = quantile(null_medians, 0.025),
    null_upper = quantile(null_medians, 0.975),
    p_perm = mean(abs(null_medians - mean(null_medians)) >= abs(observed - mean(null_medians)))
  )
}

grid <- expand.grid(
  celltype_i = levels(gd$celltype),
  sex_i = c("Fnet", "Mnet"),
  sig_i = c("FB", "MB"),
  stringsAsFactors = FALSE
)

perm_results <- pmap_dfr(grid, function(celltype_i, sex_i, sig_i) {
  permute_centrality_null(gd, celltype_i, sex_i, sig_i)
}) %>% 
  mutate(p.adj = p.adjust(p_perm)) %>% 
  mutate(
    sig = factor(sig, levels = c("FB", "MB")),
    celltype = factor(
      celltype, 
      levels = c("Endothelial", "Interstitial", "Supporting", "Germ")
    ),
    star = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE          ~ NA_character_
    ),
    y_star = pmax(null_upper, observed_median) + 0.03
  )

row.names(perm_results) <- NULL


perm_plot <- perm_results %>% 
  ggplot(aes(x = Sex, colour = sig, group = sig)) + 
  # null distribution: mean +/- 95% CI, shown as a faded range
  geom_pointrange(
    aes(y = null_mean, ymin = null_lower, ymax = null_upper), position = position_dodge(width = 0.5), alpha = 0.3) +
  # observed median, same colour but solid/filled to stand out
  geom_point(
    aes(y = observed_median),
    position = position_dodge(width = 0.5),
    size = 2.5
  ) +
  # significance stars (from p.adj)
  geom_text(
    aes(y = y_star, label = star),
    colour = "black",
    position = position_dodge(width = 0.5),
    size = 4, fontface = "plain", vjust = 0.4,
    na.rm = TRUE, show.legend = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  theme_classic() + 
  facet_wrap(~celltype, ncol = 4) + 
  scale_colour_manual(values = sex_bias_col) +
  theme(
    legend.position = 'right',
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold")
  ) + 
  labs(
    x = "", 
    y = "Scaled eigenvector centrality",
    colour = "",
    title = "Observed FB/MB median vs. size-matched random null"
  )
ggsave(perm_plot, filename = 'plots/manuscript/sup_graph_perm_plot.pdf', height = 3, width = 10)
system('open plots/manuscript/sup_graph_perm_plot.pdf')

