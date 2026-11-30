library(Seurat)
library(tidyverse)

load("data/all_species_integrated.RData")
load("data/sperm_objs.RData")

all_sp_obj <- pt_objs$AllF
DimPlot(all_sp_obj, group.by = 'germ_stage')


cor_stages <- lapply(unique(all_sp_obj$germ_stage), function(stage){
  ss = all_sp_obj[,all_sp_obj$germ_stage == stage]
  species_cor <- lapply(unique(ss$species), function(sp){
    ss_sp <- subset(ss, species == sp)
    avg_exp <- AverageExpression(ss_sp, assays = "RNA", slot = "data", group.by = 'germ_stage')$RNA
    avg_exp_df <- as.data.frame(avg_exp)
    avg_exp_df$gene <- rownames(avg_exp_df)
    avg_exp_df$species <- sp
    return(avg_exp_df)
  }) %>% bind_rows()
  
  cor <- species_cor %>% 
    pivot_wider(values_from = V1, names_from = species)
  head(cor)
  
  cors <- cor %>% 
    select(-gene) %>% 
    cor(use = "pairwise.complete.obs")
  
  out <- list(
    data = cor, 
    cors = cors, 
    stage = stage
  )
  return(out)
})

names(cor_stages) <- unique(all_sp_obj$germ_stage)

cor_stages$Zygotene$cors

av_cors_stage <- lapply(cor_stages, function(x){
  cors <- x$cors
  cors[upper.tri(cors)] <- NA
  cors_df <- as.data.frame(cors) %>% 
    rownames_to_column("species1") %>% 
    pivot_longer(-species1, names_to = "species2", values_to = "cor") %>% 
    filter(!is.na(cor)) %>% 
    mutate(stage = x$stage)
  return(cors_df)
}) %>% bind_rows()

av_cors_stage %>% 
  mutate(stage = factor(stage, levels = c(
    "Mitotic", "Leptotene", "Zygotene", "Pachytene"
  ))) %>% 
  ggplot(aes(x = species1, y = species2, fill = cor)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0.8, limits = c(0.6, 1)) +
  facet_wrap(~stage, nrow = 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Correlation of Average Gene Expression Across Species by Germ Stage",
       x = "Species 1",
       y = "Species 2",
       fill = "Correlation") +
  theme_minimal()


#line plot showing changes in cor 
av_cors_stage %>% 
  mutate(stage = factor(stage, levels = c(
    "Mitotic", "Leptotene", "Zygotene", "Pachytene"
  ))) %>%
  group_by(species1, species2, stage) %>%
  summarise(mean_cor = mean(cor, na.rm = TRUE)) %>%
  ggplot(aes(x = stage, y = mean_cor, color = interaction(species1, species2))) +
  geom_line() +
  geom_point() +
  labs(title = "Mean Correlation of Average Gene Expression Across Species by Germ Stage",
       x = "Germ Stage",
       y = "Mean Correlation",
       color = "Species Pair") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))





# install.packages("BiocManager"); BiocManager::install(c("slingshot", "SingleCellExperiment"))
library(Seurat)
library(slingshot)
library(tidyverse)

load("data/all_species_integrated.RData")   # big_obj

# keep only the stages of interest (Diplotene already removed, but be safe)
big_obj <- subset(big_obj, germ_stage %in% c("Mitotic", "Leptotene", "Zygotene", "Pachytene"))
big_obj$germ_stage <- droplevels(factor(big_obj$germ_stage,
                                        levels = c("Mitotic", "Leptotene", "Zygotene", "Pachytene")))

# embedding to fit on: harmony PCs (use the same number of dims as the UMAP)
# 'pcs' is calculated in your script; fall back to 20 if it isn't in the session
if (!exists("pcs")) pcs <- 20
emb <- Embeddings(big_obj, "germ_harmony")[, 1:2]

# fit principal curve through stages, forced start/end
sl <- slingshot(emb,
                clusterLabels = big_obj$germ_stage,
                start.clus = "Mitotic",
                end.clus   = "Pachytene")

# pseudotime (single lineage -> one column), scaled 0-1
pt <- slingPseudotime(sl)[, 1]
big_obj$pseudotime <- (pt - min(pt, na.rm = TRUE)) / diff(range(pt, na.rm = TRUE))

# ---- sanity checks / plots ----
p1 <- FeaturePlot(big_obj, "pseudotime", reduction = "germ_umap") +
  scale_colour_viridis_c()
p2 <- DimPlot(big_obj, group.by = "germ_stage", reduction = "germ_umap")
p3 <- DimPlot(big_obj, group.by = "species", reduction = "germ_umap")

# does pseudotime order the stages in every species?
p4 <- big_obj@meta.data %>%
  ggplot(aes(x = germ_stage, y = pseudotime, fill = germ_stage)) +
  geom_boxplot(outlier.size = 0.3) +
  facet_wrap(~species) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

# pseudotime density per species (are they aligned?)
p5 <- big_obj@meta.data %>%
  ggplot(aes(x = pseudotime, colour = species)) +
  geom_density() + theme_classic()

print((p1 | p2 | p3) / (p4 | p5))   # needs library(patchwork)

big_obj@meta.data %>% 
  ggplot(aes(x = pseudotime, y = mean_dnds, colour = species)) + 
  geom_point()


###########################
#correlation across time between species#
# Quick & dirty cross-species expression comparison across pseudotime
# Needs big_obj with $pseudotime and $species (from pseudotime_quick.R)
library(Seurat)
library(tidyverse)
library(patchwork)
library(Matrix)

load("data/all_species_pseudotime.RData")   # big_obj, sl
big_obj <- pt_objs$DuckPheasantF
DefaultAssay(big_obj) <- "RNA"
big_obj <- JoinLayers(big_obj)
big_obj <- NormalizeData(big_obj)
mat <- GetAssayData(big_obj, assay = "RNA", layer = "data")
md  <- big_obj@meta.data
md <- md[!is.na(md$pseudotime), ]
mat <- mat[, rownames(md)]

nb      <- 10   # number of pseudotime bins
min_n   <- 10   # min cells per species per bin
min_pct <- 0.05 # gene must be detected in >= 5% of cells in EVERY species

md$bin <- cut(md$pseudotime, breaks = seq(0, 1, length.out = nb + 1),
              include.lowest = TRUE, labels = FALSE)
table(md$bin)
species <- unique(md$species)

# ---- gene filter: expressed in all species ----
keep <- Reduce(`&`, lapply(species, function(s) {
  rowMeans(mat[, md$species == s] > 0) >= min_pct
}))
genes <- rownames(mat)[keep]
message(length(genes), " genes pass filter")

# ---- mean expression per gene x pseudotime bin, per species ----
bin_means <- lapply(setNames(species, species), function(s) {
  cells <- rownames(md)[md$species == s]
  b <- factor(md[cells, "bin"], levels = 1:nb)
  D <- Matrix::sparse.model.matrix(~ 0 + b)
  n <- colSums(D)
  m <- as.matrix(mat[genes, cells] %*% D)
  m <- sweep(m, 2, pmax(n, 1), "/")
  m[, n < min_n] <- NA
  colnames(m) <- 1:nb
  m
})

ok_bins <- which(Reduce(`&`, lapply(bin_means, function(m) !is.na(m[1, ]))))
message("using bins: ", paste(ok_bins, collapse = ","))
bin_means <- lapply(bin_means, function(m) m[, ok_bins, drop = FALSE])

# ---- 1. per-gene trajectory correlation between species pairs ----
rowcor <- function(a, b) {
  a <- t(scale(t(a))); b <- t(scale(t(b)))
  rowSums(a * b) / (ncol(a) - 1)
}
prs <- combn(species, 2, simplify = FALSE)
gene_cor <- map_dfc(prs, function(p) {
  tibble(!!paste(p, collapse = "_vs_") := rowcor(bin_means[[p[1]]], bin_means[[p[2]]]))
}) %>% mutate(gene = genes, .before = 1) %>%
  filter(if_all(-gene, ~ is.finite(.x))) %>%   # drops flat genes
  mutate(mean_r = rowMeans(across(-gene)))

p_hist <- gene_cor %>%
  pivot_longer(-c(gene, mean_r), names_to = "pair", values_to = "r") %>%
  ggplot(aes(r, fill = pair)) +
  geom_histogram(bins = 40, alpha = 0.6, position = "identity") +
  theme_classic() + labs(x = "Pearson r of expression across pseudotime")

# ---- 2. time alignment: bin-vs-bin correlation across shared genes ----
# (uses z-scored trajectories so highly expressed genes don't dominate)
zs <- lapply(bin_means, function(m) t(scale(t(m))))
zs <- lapply(zs, function(m) m[complete.cases(m), , drop = FALSE])
cg <- Reduce(intersect, lapply(zs, rownames))

align <- map_dfr(prs, function(p) {
  cm <- cor(zs[[p[1]]][cg, ], zs[[p[2]]][cg, ])
  as.data.frame(as.table(cm)) %>%
    setNames(c("bin_a", "bin_b", "r")) %>%
    mutate(pair = paste(p, collapse = " vs "))
})

p_align <- ggplot(align, aes(bin_a, bin_b, fill = r)) +
  geom_tile() + facet_wrap(~pair) +
  scale_fill_viridis_c() + theme_classic() + coord_fixed() +
  labs(x = "pseudotime bin (species 1)", y = "pseudotime bin (species 2)")
# bright diagonal = same timing; off-diagonal shift = heterochrony

# ---- 3. overlay trajectories for genes of interest ----
plot_genes <- function(gs) {
  map_dfr(names(bin_means), function(s) {
    m <- bin_means[[s]][intersect(gs, rownames(bin_means[[s]])), , drop = FALSE]
    m <- t(scale(t(m)))
    as.data.frame(m) %>% rownames_to_column("gene") %>%
      pivot_longer(-gene, names_to = "bin", values_to = "z") %>%
      mutate(species = s, bin = as.numeric(bin))
  }) %>%
    ggplot(aes(bin, z, colour = species)) +
    geom_line(linewidth = 1) + facet_wrap(~gene) + theme_classic()
}

# most conserved / most diverged (among genes with decent variance)
top_div  <- gene_cor %>% arrange(mean_r) %>% head(12) %>% pull(gene)
top_cons <- gene_cor %>% arrange(desc(mean_r)) %>% head(12) %>% pull(gene)
p_div  <- plot_genes(top_div)
p_cons <- plot_genes(top_cons)
# e.g. known meiosis genes (names are the shared 'newname' ids):
# p_mei <- plot_genes(c("SYCP1","SYCP3","SPO11","DMC1","MSH4","STRA8","MEIOC","DAZL"))

print(p_hist / p_align)
print(p_cons | p_div)

#write.csv(gene_cor %>% arrange(mean_r), "data/gene_pseudotime_cor_species.csv", row.names = FALSE)

##
# Genome-wide cross-species correlation at each pseudotime bin, with bootstrap CIs
# Run AFTER cross_species_pseudotime_cor.R (needs bin_means, prs, ok_bins)
library(tidyverse)

set.seed(1)
nboot <- 200
prs <- combn(species, 2, simplify = FALSE)
cor_time <- map_dfr(prs, function(p) {
  a <- bin_means[[p[1]]]
  b <- bin_means[[p[2]]]
  map_dfr(seq_along(ok_bins), function(i) {
    x <- a[, i]; y <- b[, i]
    r <- cor(x, y, method = "spearman")
    # bootstrap over genes
    bs <- replicate(nboot, {
      idx <- sample(length(x), replace = TRUE)
      cor(x[idx], y[idx], method = "spearman")
    })
    tibble(pair = paste(p, collapse = " vs "),
           bin = ok_bins[i],
           rho = r,
           lo = quantile(bs, 0.025),
           hi = quantile(bs, 0.975))
  })
})

p_time <- ggplot(cor_time, aes(bin, rho, colour = pair, fill = pair)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  geom_point() +
  theme_classic() +
  labs(x = "Pseudotime bin (Mitotic -> Pachytene)",
       y = "Spearman rho across genes",
       colour = NULL, fill = NULL)

print(p_time)


