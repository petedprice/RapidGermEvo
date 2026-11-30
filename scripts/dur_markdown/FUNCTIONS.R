#Functions
library(tidyverse)
rename <- dplyr::rename
 
add_umap_axis <- function(p, x_frac = 0.2, y_frac = 0.2, label_x = "UMAP1", label_y = "UMAP2", size = 3.5, size2 = 3.5, mid_label = ""){
  # Pull the actual plot's data range so the axis length scales correctly
  built <- ggplot_build(p)
  xr <- built$layout$panel_scales_x[[1]]$range$range
  yr <- built$layout$panel_scales_y[[1]]$range$range
  
  x0 <- xr[1] * 1.07
  y0 <- yr[1]* 1.07
  x_len <- diff(xr) * x_frac
  y_len <- diff(yr) * y_frac
  
  p +   
    theme_void() +
    annotate("segment", x = x0, xend = x0 + x_len, y = y0, yend = y0,
             arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.5) +
    annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + y_len,
             arrow = arrow(length = unit(2, "mm"), type = "closed"), linewidth = 0.5) +
    annotate("text", x = x0 + x_len/2, y = y0 - diff(yr)*0.03,
             label = label_x, size = size, hjust = 0.5, vjust = 1) +
    annotate("text", x = x0 - diff(xr)*0.03, y = y0 + y_len/2,
             label = label_y, size = size, angle = 90, hjust = 0.5, vjust = 0) + 
    annotate("text", x = x0 - diff(xr)*0.03, y = 0,
             label = mid_label, size = size2, hjust = 0.5, angle = 90, vjust = 1) +
    theme(legend.position = 'none')
}


UMAP_from_df <- function(data, col_vector, keepNA = FALSE){
  
  df = data$UMAP %>% 
    rename(umap_1 = any_of(c("umapintharmony_1", "germumap_1")),
           umap_2 = any_of(c("umapintharmony_2", "germumap_2"))) %>% 
    rename(celltype = any_of(c('germ_stage', 'celltype'))) %>% 
    rename(celltype = any_of(c('celltype1')))

  if (keepNA == FALSE){
    df = df %>% 
      filter(!is.na(celltype))
  }
  
  UMAPs <- list()
  
  UMAPs[['atlas']] <- df  %>% 
    slice_sample(prop = 1) %>% 
    ggplot(aes(x = umap_1, y = umap_2, color = celltype)) + 
    geom_point(size = 0.1, alpha = 0.3) + 
    labs(x = "UMAP-1", y = "UMAP-2", color = "") +
    theme_classic() + 
    theme(axis.title = element_text(size = 16), legend.position = 'right', 
          axis.text = element_text(size = 10), 
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()
          ) + 
    scale_color_manual(values = col_vector, na.value = "grey50") +
    guides(colour=guide_legend(override.aes=list(size=5, alpha = 1, shape = 15)))
  
  UMAPs[['Phase']] <- df %>% 
    slice_sample(prop = 1) %>% 
    ggplot(aes(x = umap_1, y = umap_2, color = Phase)) + 
    geom_point(size = 0.1, alpha = 0.2) + 
    labs(x = "UMAP-1", y = "UMAP-2", colour = "") +
    theme_classic() + 
    theme(axis.title = element_text(size = 16), legend.position = 'right', 
          axis.text = element_text(size = 10),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) +
    scale_color_manual(values = c("#3466CB","#CB9934","#E018E7")) + 
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1, shape = 15)))
  
  
  UMAPs[['stage2']] <- df %>% 
    slice_sample(prop = 1) %>% 
    ggplot(aes(x = umap_1, y = umap_2, color = stage)) + 
    geom_point(size = 0.1, alpha = 0.2) + 
    labs(x = "UMAP-1", y = "UMAP-2", colour = "") +
    theme_classic() + 
    theme(axis.title = element_text(size = 16), legend.position = 'right', 
          axis.text = element_text(size = 10),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) + 
    scale_color_manual(values = c("#BA4547","#45BAB8")) + 
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1, shape = 15)))
  
  
  return(UMAPs)

}


DP_from_df <- function(df, mks, sp = 'Mallard', num_or_cell = 'celltype'){
  data = df %>% 
    base::merge(mks, by.x = 'features.plot', by.y = 'Mallard', all.x = T) %>% 
    mutate(marker = ifelse(features.plot %in% c("lnUMI", 'mitoRatio', 'lnf'), unfactor(features.plot), marker)) %>% 
    mutate(marker = factor(marker, levels = unique(marker[order(celltype)])))
  
  if(num_or_cell == 'num'){
    data = data %>%
      mutate(id = factor(id, levels = c(0:(length(unique(id))-1))))
  }
  plot <- data %>%
    ggplot(aes(x = id, y = marker, colour = avg.exp.scaled, size = pct.exp)) +
    geom_point() +
    theme_classic() +
    labs(size = "% Exp", colour = "Scaled Exp", x = '', y = '') +
    scale_x_discrete(guide = guide_axis(angle = 45)) +
    scale_colour_gradient2() +
    guides(
      color = guide_colorbar(order = 1),   # scaled expression legend — always first
      size  = guide_legend(order = 2)      # percent expressed legend — always second
    ) +
    scale_size(range = c(1, 6) * 0.8)
  plot %>%
    return()
}


UMAP_DP <- function(data, col_vector = species_colours, labels = c("A", "B", "C", "D"), diagram = "none"){
  if (data$UMAP$species[1] == "Duck"){
    sp = "Mallard"
  } else {
    sp = data$UMAP$species[1]
  }
  if ((class(diagram) == 'ggplot') %>% sum() ==0){
    UMAP <- UMAP_from_df(data, col_vec = col_vector) 
    UMAPS <- ggarrange(UMAP[[1]], ggarrange(UMAP[[2]], UMAP[[3]], nrow = 2, labels = labels[2:3]), ncol = 2, widths = c(3,2), labels = c(labels[1], ""))
    DP <- DP_from_df(data$DP_subset, data$mks_full, sp = sp)
    plots <- ggarrange(UMAPS, DP, ncol = 2, widths = c(2,1), labels = c("", labels[4]))
  } else {
    UMAP <- UMAP_from_df(data, col_vec = col_vector) 
    DP <- DP_from_df(data$DP_subset, data$mks_full, sp = sp)
    r1 <- cowplot::plot_grid(UMAP$atlas, diagram, ncol = 2, align = 'h', axis = 'b')
    r2 <- cowplot::plot_grid(UMAP$stage, UMAP$Phase, DP, ncol = 3, widths = c(1,1,2), align = 'hv', axis = 'b')
    plots <- plot_grid(r1,r2, nrow = 2)
  }
  return(plots)
}


misc_germ_line_plot <- function(mks, col_vector, var = pct.1, top = 10000){
  mks %>% 
    group_by(cluster, cl_abrv) %>% 
    top_n(avg_log2FC, n = top) %>% 
    rename(plot_var = var) %>% 
    filter(!is.na(plot_var)) %>% 
    filter(plot_var != Inf) %>% 
    reframe(
      mean = mean(plot_var),
      lower = Rmisc::CI(plot_var, 0.99)[3],
      upper = Rmisc::CI(plot_var, 0.99)[1]
    ) %>% unique() %>%  
    ggplot(aes(x = cl_abrv, y = mean, ymin = lower, ymax = upper, colour = cluster)) +
    geom_pointrange() + theme_classic() + 
    scale_colour_manual(values = col_vector) + 
    theme(legend.position = 'none') %>% 
    return()
}


cor_plots <- function(df){
  out <- df$UMAP %>% 
    mutate(frac_intergenic = frac_intergenic*100) %>% 
    select(mean_dnds, mean_tau, frac_intergenic, lncrna_exp, mean_tau, germ_stage) %>% 
    dplyr::rename(`Cell weighted dN/dS` = mean_dnds, 
                  `Cell weighted tau` = mean_tau, 
                  `Intergenic mapping %` = frac_intergenic, 
                  `lncRNA expression` = lncrna_exp) %>% 
    ggpairs(
      columns = 1:4,
      aes(colour = germ_stage, alpha = 0.6),
      upper = list(continuous = wrap("cor", method = "spearman")),
      lower = list(continuous = wrap("points", size = 0.5))
    ) +
    scale_colour_manual(values = gc_colours) +
    scale_fill_manual(values = gc_colours) +
    theme_classic()
  return(out)
}


median_ci <- function(x, conf = 0.99, n_boot = 100){
  boot_out <- boot(x, statistic = function(d, i) median(d[i]), R = n_boot)
  ci <- boot.ci(boot_out, conf = conf, type = "perc")$percent[4:5]
  c(lower = ci[1], upper = ci[2])
}
