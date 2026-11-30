load("data/all_species_integrated.RData")

gc_colours = 
  list(Mitotic = 'yellow3', 
       Leptotene= 'orange',
       Zygotene = 'orange4',
       Pachytene = 'brown3',
       Diplotene = 'purple4')


big_obj@meta.data$germ_stage = factor(big_obj@meta.data$germ_stage, levels = c("Mitotic", "Leptotene", "Zygotene", "Pachytene", "Diplotene"))

out <- list(
  DimPlot(big_obj, reduction = 'germ_umap', group.by = 'germ_harmony_snn_res.1', label = T) + 
    labs(x = "UMAP1", y = "UMAP2", title = "Integrated Germ Cells by cluster"), 
  DimPlot(big_obj, reduction = 'germ_umap', group.by = 'germ_stage', label = T)+ 
    labs(x = "UMAP1", y = "UMAP2", title = "Integrated Germ Cells by prophase stage") + 
    scale_colour_manual(values = gc_colours), 
  big_obj@meta.data %>%
        group_by(species, germ_harmony_snn_res.1) %>%
        reframe(n = n()) %>%
        group_by(species) %>%
        mutate(prop = n/sum(n)) %>%
        ggplot(aes(x = germ_harmony_snn_res.1, fill = species, y = prop)) + geom_bar(stat = 'identity') + 
    labs(x = "Cluster", y = "Proportion", title = "Proportion of species per cluster", fill = "Species") + 
    scale_fill_brewer(palette = 'Set1'), 
  big_obj@meta.data %>%
        group_by(germ_harmony_snn_res.1, germ_stage) %>%
        reframe(n = n()) %>%
        group_by(germ_harmony_snn_res.1) %>%
        mutate(prop = n/sum(n)) %>%
        ggplot(aes(x = germ_harmony_snn_res.1, fill = germ_stage, y = prop)) + geom_bar(stat = 'identity') + 
    labs(x = "Prophase stage", y = "Proportion", title = "Proportion of prophase stages per cluster", fill = "Prophase stage") + 
    scale_fill_manual(values = gc_colours),
      
  big_obj@meta.data %>%
        ggplot(aes(x = germ_harmony_snn_res.1, y = frac_intergenic, fill = species)) + 
        geom_boxplot() + 
    labs(x = "Cluster", y = "Fraction of intergenic reads", title = "Fraction of intergenic reads by cluster and species", fill = "Species") + 
    scale_fill_brewer(palette = 'Set1'), 
  
  big_obj@meta.data %>% 
        ggplot(aes(x = frac_intergenic, y = mean_dnds, colour = species)) + 
        geom_point(alpha = 0.1) + 
        geom_smooth(method = 'lm') + 
    labs(x = "Fraction of intergenic reads", y = "Mean dN/dS", title = "Mean dN/dS vs fraction of intergenic reads by species", colour = "Species") + 
    scale_colour_brewer(palette = 'Set1')
 )

sup_all_int_plot <- lapply(out, function(x){
  x <- x + theme_classic()
}) %>% 
  ggarrange(plotlist = ., 
            labels = c("A", "B", "C", "D", "E", "F"), nrow = 3, ncol = 2)


df <- list()
df$UMAP <- big_obj@reductions$germ_harmony@cell.embeddings %>% 
  merge(big_obj@meta.data, by = "row.names")
  
cor_plot_all <- cor_plots(df)

rm(big_obj)
