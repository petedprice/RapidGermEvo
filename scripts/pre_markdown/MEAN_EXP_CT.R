load('data/DGE_data_har.RData')
DGE_sum$species <- tolower(DGE_sum$species)
tau_sum$species <- tolower(tau_sum$species)

ct_mean_exp <- lapply(names(DGE_species), function(sp){
  cts <- DGE_species[[sp]]$all %>% names()
  tmp <- lapply(cts, function(ct){
    x <- DGE_species[[sp]]$all[[ct]]
    
    vars <- apply(x$cpm, 1, var)
    Fvar <- apply(x$cpm, 1, function(y){
      var(y[x$y$samples$sex == 'F'])
    })
    Fmean <- apply(x$cpm, 1, function(y){
      mean(y[x$y$samples$sex == 'F'])
    })
    Mvar <- apply(x$cpm, 1, function(y){
      var(y[x$y$samples$sex == 'M'])
    })
    Mmean <- apply(x$cpm, 1, function(y){
      mean(y[x$y$samples$sex == 'M'])
    })
    out <- data.frame(stage = 'all', celltype = ct, var = vars, Mvar = Mvar, Fvar = Fvar, Fmean = Fmean, Mmean = Mmean, gene = row.names(x$cpm), 
                      species = sp)
    return(out)
  }) %>% bind_rows()
}) %>% bind_rows() %>% 
  mutate(species = tolower(species))
row.names(ct_mean_exp) <- NULL

save(file = 'data/mean_exp_celltype.RData', ct_mean_exp)
