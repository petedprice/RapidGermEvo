### PACKAGES ###
library(tidyverse)
library(igraph)
library(gplots)
library(ggpubr)
library(rtracklayer)
library(boot)
library(Seurat)
library(edgeR)

rm(list = ls())
sample_info <- read.csv("data/metadata_full.csv", header = F, 
                        col.names = c('sample', "species", "ed", "sex", "folder", 'ref', "mito")) %>% 
  mutate(stage = ifelse(ed == "ED17", "Early", "Late")) %>% 
  filter(species == "Mallard")

load('data/phe_gui_harmony_objects.RData')
load("data/gui_phe_metadatas_celltypes_harmony.RData")

objs <- lapply(names(objs), function(x){
  obj <- objs[[x]]
  obj <- AddMetaData(obj, mds[[x]])
  DefaultAssay(obj) <- "RNA"
  obj[['integrated']] <- NULL
  obj[['SCT']] <- NULL
  return(obj)
})

names(objs) <- names(mds)

load("data/seurat_objects/Integrated_harmony_objects.RData")
load("data/MF_metadatas_celltypes_harmony.RData")

int_objs <- sapply(names(int_objs), function(x){
  obj <- AddMetaData(int_objs[[x]], mds[[x]])
  obj = subset(obj, subset = (!grepl("Unknown", celltype)))
  Idents(obj) <- "celltype"
  print(paste0("done", x))
  DefaultAssay(obj) <- "RNA"
  obj[['integrated']] <- NULL
  obj[['SCT']] <- NULL
  return(obj)
})

names(int_objs) <- c("DuckF", "DuckM")


int_objs <- c(objs,int_objs)
int_objs$DuckF$species <- "Duck"
int_objs$DuckM$species <- "Duck"
rm(objs)
##########################

agg_objs <- lapply(int_objs, function(seur_obj){
  agg <- AggregateExpression(seur_obj, assays = 'RNA', group.by = c('sample', 'stage', 'celltype'), 
                             return.seurat = T)
  agg@meta.data$sex <- seur_obj@meta.data$sex[1]
  tmp_md <- seur_obj@meta.data %>% 
    group_by(sample, sex, stage, celltype) %>% 
    reframe(n_cells = dplyr::n()) %>% 
    mutate(name = paste(sample, stage, celltype, sep = "_"))
  counts <- tmp_md$n_cells
  names(counts) <- tmp_md$name
  
  #### ADDING METADATA NEEDS FIXING 
  agg <- AddMetaData(agg, counts, col.name = 'ncells')
  agg <- agg[,agg$ncells >= 10]
}) 

#########################################

DGE_species <- lapply(c("Guineafowl", 'Pheasant', 'Duck'), function(sp){
  print(sp)
  DGE_stages <- lapply(c("Early", "Late", "all"), function(st){
    print(st)
    if (st == "all"){
      objs_M <- int_objs[[paste0(sp, "M")]]
      objs_M@meta.data$celltype[objs_M@meta.data$celltype == "Sertoli" & 
                                  objs_M@meta.data$sex == "M"] <- "Supporting"
      DefaultAssay(objs_M) <- "RNA"
      objs_M <- JoinLayers(objs_M)
      objs_F <- int_objs[[paste0(sp, "F")]]
      DefaultAssay(objs_F) <- "RNA"
      objs_F <- JoinLayers(objs_F)
      objs_F@meta.data$celltype[objs_F@meta.data$celltype == "Granulosa" & 
                                  objs_F@meta.data$sex == "F"] <- "Supporting"
      agg_obj <- merge(agg_objs[[paste0(sp, "F")]], agg_objs[[paste0(sp, "M")]])
      DefaultAssay(agg_obj) <- 'RNA'
      agg_obj <- JoinLayers(agg_obj)
      agg_obj@meta.data$celltype[agg_obj@meta.data$celltype == "Sertoli" & 
                                   agg_obj@meta.data$sex == "M"] <- "Supporting"
      agg_obj@meta.data$celltype[agg_obj@meta.data$celltype == "Granulosa" & 
                                   agg_obj@meta.data$sex == "F"] <- "Supporting"
      
      
      ###### ######    
    } else {
      objs_M <- subset(int_objs[[paste0(sp, "M")]], stage == st)
      objs_M@meta.data$celltype[objs_M@meta.data$celltype == "Sertoli" & 
                                  objs_M@meta.data$sex == "M"] <- "Supporting"
      DefaultAssay(objs_M) <- "RNA"
      objs_M <- JoinLayers(objs_M)
      
      objs_F <- subset(int_objs[[paste0(sp, "F")]], stage == st)
      DefaultAssay(objs_F) <- "RNA"
      objs_F <- JoinLayers(objs_F)
      objs_F@meta.data$celltype[objs_F@meta.data$celltype == "Granulosa" & 
                                  objs_F@meta.data$sex == "F"] <- "Supporting"
      agg_obj <- merge(agg_objs[[paste0(sp, "F")]], agg_objs[[paste0(sp, "M")]])
      
      agg_obj_M <- subset(agg_objs[[paste0(sp, "M")]], stage == st)
      agg_obj_F <- subset(agg_objs[[paste0(sp, "F")]], stage == st)
      agg_obj <- merge(agg_obj_M, agg_obj_F)
      DefaultAssay(agg_obj) <- 'RNA'
      agg_obj <- JoinLayers(agg_obj)
      agg_obj@meta.data$celltype[agg_obj@meta.data$celltype == "Sertoli" & 
                                   agg_obj@meta.data$sex == "M"] <- "Supporting"
      agg_obj@meta.data$celltype[agg_obj@meta.data$celltype == "Granulosa" & 
                                   agg_obj@meta.data$sex == "F"] <- "Supporting"
      rm(agg_obj_F, agg_obj_M)
      
    }
    
    intersect_celltypes <- (table(agg_obj@meta.data$celltype, agg_obj@meta.data$sex) > 0)%>% 
      rowSums() %>% .[. ==2] %>% names()
    
    
    DGE_ct <- lapply(intersect_celltypes, function(x){
      
      print(x)
      
      M_cells <- filter(objs_M@meta.data, celltype == x)
      F_cells <- filter(objs_F@meta.data, celltype == x) 
  
      M_keep <- (rowSums(objs_M@assays$RNA$counts[,M_cells$cells] > 0) > (0.05 * length(M_cells$cells)))
      F_keep <- (rowSums(objs_F@assays$RNA$counts[,F_cells$cells] > 0) > (0.05 * length(F_cells$cells))) 
      
      keep <- unique(c(names(M_keep)[M_keep],  names(F_keep)[F_keep]))
      
      print(length(keep))
      
      dge_data <- agg_obj@assays$RNA$counts[rownames(agg_obj) %in% keep,agg_obj$celltype == x]
      
      sample_info <- agg_obj@meta.data[agg_obj@meta.data$celltype == x,c("sample", "sex", 'stage')]
      
      y_save <- DGEList(dge_data, samples=sample_info, group = sample_info$sex)
      print("cells checked")
      
      
      y <- y_save
      
      if (st == "all"){
        design <- if (st == "all") model.matrix(~ stage + sex, y$samples)
      } else {}
      design <- model.matrix(~(sex), y$samples)
      keep <- filterByExpr(y, design)
      print('filt by expr')
      print(sum(keep))
      print(length(keep))
      
      
      
      
      y <- y[keep,keep.lib.sizes=FALSE]
      
      y <- normLibSizes(y)
      y <- estimateDisp(y, design)
      
      fit <- glmQLFit(y, design, robust = T)
      qlf <- glmQLFTest(fit,  coef = "sexM")
      topTags = topTags(qlf)
      
      
      MF <- exactTest(y, pair = c("M", "F"))
      
      out <- list(logcpm = edgeR::cpm(y, log = T, prior.count = .0001),
                  cpm = edgeR::cpm(y, log = F),
                  exacttest = topTags(MF, n = nrow(MF)),
                  y = y, 
                  species = st, 
                  qlf = qlf)
      
      
      
      print("DGEs done")
      return(out)
    })
    names(DGE_ct) <- intersect_celltypes
    return(DGE_ct)
  })
  names(DGE_stages) <- c("Early", "Late", "all")
  return(DGE_stages)
})

names(DGE_species) <- c("Guineafowl", 'Pheasant', 'Duck')





DGE_sum <- lapply(names(DGE_species), function(sp){
  DGE_stage <- lapply(names(DGE_species[[sp]]), function(st){
    DGE_celltype <- lapply(names(DGE_species[[sp]][[st]]), function(ct){
      DGE <- DGE_species[[sp]][[st]][[ct]]$qlf$table %>% 
        mutate(FDR = p.adjust(PValue, method = "fdr")) %>%
        mutate(sig = ifelse(FDR < 0.05 & logFC > 1, "MB", 
                            ifelse(FDR < 0.05 & logFC < -1, "FB", 
                                   "UB"))) %>% 
        mutate(sig2 = ifelse(FDR < 0.05 & logFC > 1, "MB", 
                             ifelse(FDR < 0.05 & logFC < -1, "FB", 
                                    "UB"))) %>% 
        mutate(gene = rownames(.)) %>% 
        group_by(sig2) %>% 
        mutate(bias_strength = unfactor(cut(rank(abs(logFC)), 4, labels = c("", "+", "++", "+++")))) %>% 
        group_by(sig2, bias_strength) %>%
        mutate(bs_interval_min = min(logFC), 
               bs_interval_max = max(logFC)) %>%
        ungroup() %>% 
        mutate(bias_strength = ifelse(sig2 == "UB", "", bias_strength)) %>%
        mutate(celltype = ct) %>% 
        mutate(sig3 = paste0(sig2, bias_strength)) %>% 
        mutate(species = sp, 
               stage = st)
      rownames(DGE) <- NULL
      return(DGE)
    }) %>% 
      bind_rows()
    
    return(DGE_celltype)
    
  }) %>% 
    bind_rows()
  return(DGE_stage)

})  %>% 
  bind_rows()
table(DGE_sum$species, DGE_sum$stage, DGE_sum$celltype)
################

save(file = "data/DGE_data_gui_phe_apl.RData", DGE_sum, DGE_species)


################



######### TAU



tau_list <- lapply(c("Guineafowl", 'Pheasant', 'Duck'), function(sp){
  print(sp)
  objs_all <- list()
  
  objs_all$M <- int_objs[[paste0(sp, "M")]]
  DefaultAssay(objs_all$M) <- "RNA"
  objs_all$M <- JoinLayers(objs_all$M)
  objs_all$F <- int_objs[[paste0(sp, "F")]]
  DefaultAssay(objs_all$F) <- "RNA"
  objs_all$F <- JoinLayers(objs_all$F)
  agg_obj_all <- merge(agg_objs[[paste0(sp, "F")]], agg_objs[[paste0(sp, "M")]])
  DefaultAssay(agg_obj_all) <- 'RNA'
  agg_obj_all <- JoinLayers(agg_obj_all)
  
  
  
  agg_obj_ss <- agg_obj_all %>% 
    subset(celltype %in% c("Endothelial", "Epithelial", "Erythrocytes", "Germ", "Interstitial", "Monocyte", 
                            "Ovarian cortex", "Supporting", "Theca", "Epithelial", "Sertoli", "Granulosa"))
  agg_obj_ss@meta.data$celltype[agg_obj_ss@meta.data$celltype == "Germ" & 
                                  agg_obj_ss@meta.data$sex == "M"] <- "Male Germ"
  agg_obj_ss@meta.data$celltype[agg_obj_ss@meta.data$celltype == "Germ" & 
                                  agg_obj_ss@meta.data$sex == "F"] <- "Female Germ"
  agg_obj_ss@meta.data$celltype[agg_obj_ss@meta.data$celltype == "Supporting" & 
                                  agg_obj_ss@meta.data$sex == "M"] <- "Sertoli"
  agg_obj_ss@meta.data$celltype[agg_obj_ss@meta.data$celltype == "Supporting" & 
                                  agg_obj_ss@meta.data$sex == "F"] <- "Granulosa"
  
  
  table(agg_obj_ss$celltype, agg_obj_ss$sex)
  
  dge_data <- agg_obj_ss@assays$RNA$counts
  y <- DGEList(counts = dge_data, samples=agg_obj_ss@meta.data, group = agg_obj_ss@meta.data$celltype)
  design <- model.matrix(~celltype, y$samples)
  keep <- filterByExpr(y, design)
  y <- y[keep, , keep.lib.sizes=FALSE]
  y <- normLibSizes(y)
  y <- estimateDisp(y, design)
  dim(y)
  
  cpm <- edgeR::cpm(y, log = F)
  keep_list <- list()
  
  ########### MAYBE ADD FILTER TO BE EXPRESSED IN EARLY AND LATE STAGES???? JUST DO IT SEPERATE PER STAGE 
  for (ct in unique(agg_obj_ss$celltype)){
    print(ct)
    keep_tmp <- cpm[,y$samples$orig.ident[y$samples$celltype== ct]] >= 2
    keep1 <- rowSums(keep_tmp) >= (ncol(keep_tmp)/2)
    print(sum(keep1))
    
    if (ct == "Female Germ"){
      M_ct_exp <- rep(0, nrow(objs_all$M))
      names(M_ct_exp) <- rownames(objs_all$M)
      F_ct_exp <- rowSums(objs_all$F@assays$RNA$counts[,objs_all$F@meta.data$celltype == "Germ"] > 0)/ 
        sum(objs_all$F@meta.data$celltype == "Germ")
    } else if (ct == "Male Germ") {
      M_ct_exp <- rowSums(objs_all$M@assays$RNA$counts[,objs_all$M@meta.data$celltype == "Germ"] > 0)/ 
        sum(objs_all$M@meta.data$celltype == "Germ")
      F_ct_exp <- rep(0, nrow(objs_all$F))
      names(F_ct_exp) <- rownames(objs_all$F)
    } else {
      M_ct_exp <- rowSums(objs_all$M@assays$RNA$counts[,objs_all$M@meta.data$celltype == ct] > 0)/ 
        sum(objs_all$M@meta.data$celltype == ct)
      F_ct_exp <- rowSums(objs_all$F@assays$RNA$counts[,objs_all$F@meta.data$celltype == ct] > 0)/ 
        sum(objs_all$F@meta.data$celltype == ct)
    }  
    keep_df1 <- data.frame(gene = names(keep1), keep1 = keep1)
    keep_df2 <- data.frame(gene = names(M_ct_exp), Mpct.exp = M_ct_exp)
    keep_df3 <- data.frame(gene = names(F_ct_exp), Fpct.exp = F_ct_exp)
    all_keep_df <- merge(keep_df1, merge(keep_df2, keep_df3), all = T) %>% 
      mutate(celltype = ct)
    all_keep_df[is.na(all_keep_df)] <- 0
    keep_list[[ct]] <- all_keep_df
  }
  
  keep_df <- keep_list %>% 
    bind_rows() %>% 
    mutate(keep = ifelse((keep1 == 1 & ((Mpct.exp >= 0.05 | Fpct.exp >= 0.05))), "keep", "not"))
   #mutate(keep = ifelse(keep1 == T, "keep", "not"))
  
  
  
  keep <- keep_df %>%  
    group_by(gene) %>% reframe(keep = sum(keep == "keep", na.rm = T) > 0) %>% 
    filter(keep == T)
  
  y <- y[rownames(y$counts) %in% keep$gene,keep.lib.sizes=FALSE]
  y <- normLibSizes(y)
  y <- estimateDisp(y, design)
  cpm <- edgeR::cpm(y, log = F)
  lcpm <- edgeR::cpm(y, log = T)
  
  #########################################
  
  ########## CALCULATING TAU ---------------
  tau <- function(gn, cpm, y, keep_df){
    expression <- cpm[gn,]
    #expression <- log2(expression + 0.00001)
    sample <- y$samples$sample
    celltype <- y$samples$celltype
    taudata <- data.frame(exp = expression, sample = sample, 
                          celltype = celltype, gene = gn) %>% 
      group_by(celltype) %>% 
      summarise(mean = mean(exp)) %>% 
      merge(keep_df[keep_df$gene == gn,], by = 'celltype') %>% 
      mutate(mean_filt = ifelse(keep != "keep", 0, mean))
    taudata$Xhat <- taudata$mean/max(taudata$mean)
    taudata$tau <- sum(1-taudata$Xhat)/(nrow(taudata)-1)
    
    taudata$Xhat_filt <- taudata$mean_filt/max(taudata$mean_filt)
    taudata$tau_filt <- sum(1-taudata$Xhat_filt)/(nrow(taudata)-1)
    taudata$gene <- gn
    
    return(taudata)
    
  }
  
  taus_tmp <-lapply(rownames(cpm), tau, cpm = cpm, y = y, keep_df = keep_df)
  
  taus <- taus_tmp %>% 
    bind_rows() %>% 
    as.data.frame() %>% 
    mutate(ts = ifelse(tau_filt > 0.85, 'specific',
                       ifelse(tau_filt > 0.15 & tau_filt < 0.85, "intermediate", "universal"))) %>% 
    group_by(gene) %>% 
    mutate(ts2 = ifelse(ts == "specific" & length(which(Xhat_filt > 0.85)) == 1 & length(which(Xhat_filt < 0.85)) ==length(unique(celltype))-1, 
                        paste0(celltype[which.max(Xhat_filt)], "-specific"), ifelse(
                          ts == "specific" & length(which(Xhat_filt > 0.85)) > 1, paste0(c(celltype[which(Xhat_filt > 0.85)], "-mix"), collapse = ' '), ts)))
  
  
  tau_sum <- taus %>% 
    dplyr::select(ts2, ts,gene, tau_filt, tau) %>% 
    filter(!is.na(ts2)) %>% 
    unique() %>% 
    mutate(type = ifelse(grepl("mix", ts2), "mix", "uniq"))
  
  out <- list(tau_sum = tau_sum, taus = taus)
  return(out)
})

names(tau_list) <- c("Guineafowl", 'Pheasant', 'Duck')
tau_sum <- lapply(c("Guineafowl", 'Pheasant', 'Duck'), function(sp){
  out <- tau_list[[sp]]$tau_sum %>% 
    mutate(species = sp)
  return(out)
}) %>% 
  bind_rows()

######################################

## av expression 1 ##
agg_obj_av_exp <- lapply(int_objs, function(seur_obj){
  agg <- AggregateExpression(seur_obj, assays = 'RNA', group.by = c('sample', 'sex', 'stage'), 
                             return.seurat = T)
  return(agg)
  
}) 

av_exp_species <- lapply(c("Guineafowl", 'Pheasant', 'Duck'), function(sp){
  
  agg_obj_M <- agg_obj_av_exp[[paste0(sp, "M")]]
  agg_obj_M@meta.data$sex <- "M"
  agg_obj_F <- agg_obj_av_exp[[paste0(sp, "F")]]
  agg_obj_F@meta.data$sex <- 'F'
  agg_obj <- merge(agg_obj_M, agg_obj_F)
  agg_obj <- JoinLayers(agg_obj)
  
  dge_data <- agg_obj@assays$RNA$counts
  y <- DGEList(counts = dge_data, samples=agg_obj@meta.data, group = agg_obj@meta.data$sex)
  design <- model.matrix(~sex, y$samples)
  keep <- filterByExpr(y, design)
  y <- y[keep, , keep.lib.sizes=FALSE]
  y <- normLibSizes(y)

  cpm <- edgeR::cpm(y, log = F)
  av_exp <- data.frame(gene = y$counts %>% row.names(), 
                       av_exp = aveLogCPM(y), 
                       species = tolower(sp))
  return(av_exp)
}) %>% bind_rows()
  
DGE_sum$species <- tolower(DGE_sum$species)
tau_sum$species <- tolower(tau_sum$species)
tau_DGE <- merge(tau_sum, DGE_sum, by = c("species", "gene"), all = T)

#### Time series DGE by sex, pooled across whole tissue ####
time_tau_species <- lapply(c("Guineafowl", 'Pheasant', 'Duck'), function(sp){
  sex_level <- lapply(c("M", "F"), function(sex){
    agg_obj_tmp <- agg_obj_av_exp[[paste0(sp, sex)]]
    agg_obj_tmp@meta.data$sex <- "M"    
    
    dge_data <- agg_obj_tmp@assays$RNA$counts
    
    sample_info <- agg_obj_tmp@meta.data[,c("sample", "sex", 'stage')]
    
    y <- DGEList(dge_data, samples=sample_info, group = sample_info$stage)
    print("cells checked")
    
    design <- model.matrix(~stage, y$samples)
    keep <- filterByExpr(y, design)
    print('filt by expr')
    print(sum(keep))
    print(length(keep))
  
    y <- y[keep,keep.lib.sizes=FALSE]
    y <- normLibSizes(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = T)
    qlf <- glmQLFTest(fit)
    topTags = topTags(qlf)
    
    EL <- exactTest(y, pair = c("Early", "Late"))

    out <- list(logcpm = edgeR::cpm(y, log = T, prior.count = .0001),
                cpm = edgeR::cpm(y, log = F),
                exacttest = topTags(EL, n = nrow(EL)),
                y = y,
                species = sp,
                sex = sex,
                qlf = qlf)
    
    return(out)
  })
  names(sex_level) <- c("M", "F")
  return(sex_level)  

})
names(time_tau_species) <- c("Guineafowl", 'Pheasant', 'Duck')

time_tau_sum <- lapply(c("Guineafowl", 'Pheasant', 'Duck'), function(sp){
  sex_level <- lapply(c("M", "F"), function(sex){
    data = time_tau_species[[sp]][[sex]]
    data <- data$qlf$table %>% 
      mutate(FDR = p.adjust(PValue, method = "fdr")) %>%
      mutate(sig = ifelse(FDR < 0.05 & logFC > 1, "LB", 
                          ifelse(FDR < 0.05 & logFC < -1, "EB", 
                                 "UB"))) %>% 
      mutate(species = sp, 
             sex = sex, 
             gene = row.names(.)) 
    return(data)
  }) %>% 
    bind_rows()
  return(sex_level)
}) %>% 
  bind_rows()

row.names(time_tau_sum) <- NULL
time_tau_sum$species <- tolower(time_tau_sum$species)

time_tau_sum_joint <- 
  time_tau_sum %>% 
  group_by(species, gene) %>% 
  reframe(Male_time_FC = logFC[sex == 'M'],
          Female_time_FC = logFC[sex == 'F'],
          Male_time_sig = sig[sex == 'M'],
          Female_time_sig = sig[sex == 'F'])

###################


save(file = "data/DGE_data_har.RData", DGE_sum, tau_list, DGE_species, tau_sum, tau_DGE, av_exp_species, time_tau_sum, time_tau_sum_joint)


#####



