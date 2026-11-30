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
  mutate(scldc = as.numeric(scldc))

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
})

row.names(perm_results) <- NULL


perm_plot <- perm_results %>% 
  mutate(sig = factor(sig, levels = c("FB", "MB"))) %>% 
  mutate(celltype = factor(
    celltype, 
    levels = c("Endothelial", "Interstitial", "Supporting", "Germ")
  )) %>% 
  ggplot(aes(x = Sex, colour = sig)) + 
  # null distribution: mean +/- 95% CI, shown as a faded range
  geom_pointrange(
    aes(y = null_mean, ymin = null_lower, ymax = null_upper),
    position = position_dodge(width = 0.5),
    alpha = 0.3, 
    size = 0.4,
    shape = 1
  ) +
  # observed median, same colour but solid/filled to stand out
  geom_point(
    aes(y = observed_median),
    position = position_dodge(width = 0.5),
    size = 2.5
  ) +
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


######################## Second check ##################
######################## Second check ##################
# Does the low FB centrality in Fnet just reflect FB genes being a much
# larger relative share of Fnet than MB genes are of Mnet? Downsample FB
# genes in Fnet to match MB's relative abundance in Mnet, and see if the
# centrality signal survives.

downsample_relative_check <- function(data, celltype_i, n_perm = 1000) {
  
  # Mnet pool for this celltype: what proportion of the network is MB?
  m_pool <- data %>% filter(celltype == celltype_i, Sex == "Mnet", !is.na(scldc))
  n_total_M <- nrow(m_pool)
  n_MB      <- sum(m_pool$sig == "MB")
  prop_MB   <- n_MB / n_total_M
  
  # Fnet pool for this celltype
  f_pool    <- data %>% filter(celltype == celltype_i, Sex == "Fnet", !is.na(scldc))
  n_total_F <- nrow(f_pool)
  fb_pool   <- f_pool %>% filter(sig == "FB")
  n_FB_obs  <- nrow(fb_pool)
  
  # target FB sample size: same relative share of Fnet as MB has of Mnet
  n_FB_target <- round(prop_MB * n_total_F)
  
  if (n_FB_target > n_FB_obs) {
    warning(sprintf(
      "%s: target FB sample (%d) exceeds available FB genes (%d) — capping at n_FB_obs",
      celltype_i, n_FB_target, n_FB_obs
    ))
    n_FB_target <- n_FB_obs
  }
  
  # repeatedly downsample FB pool to n_FB_target and recompute median centrality
  downsample_medians <- replicate(n_perm, {
    median(sample(fb_pool$scldc, size = n_FB_target, replace = FALSE))
  })
  
  data.frame(
    celltype        = celltype_i,
    prop_MB_Mnet    = prop_MB,
    n_total_F       = n_total_F,
    n_FB_obs        = n_FB_obs,
    n_FB_target     = n_FB_target,
    observed_FB_median_full = median(fb_pool$scldc),
    observed_MB_median_Mnet = median(m_pool$scldc[m_pool$sig == "MB"]),
    downsample_mean   = mean(downsample_medians),
    downsample_lower  = quantile(downsample_medians, 0.025),
    downsample_upper  = quantile(downsample_medians, 0.975),
    p_perm = mean(
      abs(downsample_medians - mean(downsample_medians)) >=
        abs(median(fb_pool$scldc) - mean(downsample_medians))
    )
  )
}

downsample_results <- map_dfr(levels(gd$celltype), function(ct) {
  downsample_relative_check(gd, ct)
})

row.names(downsample_results) <- NULL


downsample_plot <- downsample_results %>%
  mutate(celltype = factor(celltype, levels = c("Endothelial", "Interstitial", "Supporting", "Germ"))) %>%
  ggplot(aes(x = celltype)) +
  # downsampled null: mean +/- 95% CI
  geom_pointrange(
    aes(y = downsample_mean, ymin = downsample_lower, ymax = downsample_upper),
    colour = sex_bias_col["FB"],
    alpha = 0.3,
    size = 0.4,
    shape = 1,
    position = position_nudge(x = -0.1)
  ) +
  # observed full-FB median in Fnet
  geom_point(
    aes(y = observed_FB_median_full),
    colour = sex_bias_col["FB"],
    size = 2.5,
    position = position_nudge(x = 0.1)
  ) +
  # reference: observed MB median in Mnet, for comparison
  geom_point(
    aes(y = observed_MB_median_Mnet),
    colour = sex_bias_col["MB"],
    shape = 17,
    size = 2.5
  ) +
  theme_classic() +
  labs(
    x = "",
    y = "Scaled eigenvector centrality",
    title = "Observed FB median (Fnet) vs. relative-abundance-matched downsample",
    subtitle = "Circle/faded range = downsampled FB null; solid dot = full FB; triangle = MB in Mnet"
  )

downsample_plot

