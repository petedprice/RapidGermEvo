library(Seurat)
library(slingshot)
library(tidyverse)
library(patchwork)

rm(list = ls())
stages <- c("Mitotic", "Leptotene", "Zygotene", "Pachytene")
load("data/germ_stage.RData")
load("data/all_species_integrated.RData")
all_sp_obj <- big_obj
load("data/phe_apl_germ_integrated.RData")
phe_apl_obj <- big_obj
rm(big_obj)

objs <- c(germ_stages_objs, all_sp_obj, phe_apl_obj)
names(objs)[[4]] <- "AllF"
names(objs)[[5]] <- "DuckPheasantF"


get_pcs <- function(obj) {
  pct  <- obj[["pca"]]@stdev / sum(obj[["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1  <- which(cumu > 90 & pct < 5)[1]
  co2  <- sort(which((pct[-length(pct)] - pct[-1]) > 0.1), decreasing = TRUE)[1] + 1
  min(co1, co2, na.rm = TRUE)
}

pt_func <- function(obj) {
  obj <- subset(obj, germ_stage %in% stages)
  obj$germ_stage <- droplevels(factor(obj$germ_stage, levels = stages))
  
  pcs <- get_pcs(obj)
  emb <- Embeddings(obj, "germ_harmony")[, 1:pcs]
  
  sl <- slingshot(emb,
                  clusterLabels = obj$germ_stage,
                  start.clus = "Mitotic",
                  end.clus   = "Pachytene")
  
  pt <- slingPseudotime(sl)[, 1]
  obj$pseudotime <- (pt - min(pt, na.rm = TRUE)) / diff(range(pt, na.rm = TRUE))
  obj@misc$slingshot <- sl
  obj
}

pt_objs <- lapply(objs, pt_func)

umap_curve <- function(obj, nbins = 40) {
  um <- Embeddings(obj, "germ_umap")[, 1:2]
  d  <- data.frame(x = um[, 1], y = um[, 2], pt = obj$pseudotime) %>%
    filter(!is.na(pt)) %>%
    mutate(bin = cut(pt, breaks = quantile(pt, seq(0, 1, length.out = nbins + 1)),
                     include.lowest = TRUE, labels = FALSE)) %>%
    group_by(bin) %>%
    summarise(x = median(x), y = median(y), .groups = "drop") %>%
    arrange(bin)
  d$x <- predict(loess(x ~ bin, d, span = 0.4))
  d$y <- predict(loess(y ~ bin, d, span = 0.4))
  d
}

plots <- lapply(names(pt_objs), function(nm) {
  obj <- pt_objs[[nm]]
  crv <- umap_curve(obj)
  p1 <- FeaturePlot(obj, "pseudotime", reduction = "germ_umap") +
    scale_colour_viridis_c() + #ggtitle(nm) +
    geom_path(data = crv, aes(x = x, y = y), inherit.aes = FALSE,
              colour = "black", linewidth = 1.2,
              arrow = arrow(length = unit(0.15, "inches"), type = "closed"))
  p2 <- DimPlot(obj, group.by = "germ_stage", reduction = "germ_umap")
  p3 <- ggplot(obj@meta.data, aes(germ_stage, pseudotime, fill = germ_stage)) +
    geom_boxplot(outlier.size = 0.3) + theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  p1 | p2 | p3
})

print(wrap_plots(plots, ncol = 1))

save(pt_objs, file = "data/germ_stage_pseudotime.RData")

################################

load("data/phe_apl_germ_integrated")

