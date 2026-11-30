model_data <- Fig3_data %>% 
  merge(z) %>% 
  group_by(gene) %>%
  mutate(length = longest_trans_length) %>% 
  filter(gene_biotype == 'protein_coding') %>% 
  filter(!is.na(length)) %>% merge(av_exp_species) %>% 
  mutate(sig_HH41 = factor(sig_HH41, levels = c("UB", "NoExp", "MB", "FB"))) %>% 
  mutate(sig_HH45 = factor(sig_HH45, levels = c("UB", "NoExp", "MB", "FB"))) %>% 
  mutate(class = factor(class, levels = c("UB", "Switch", "MB", "FB"))) %>% 
  #filter(class != "Switch") %>% 
  mutate(
    class_timing = factor(
      ifelse(class == "UB", "UB", paste(class, stage_sig)),
      levels = c("UB", "MB Early only", "MB Late only", "MB Early & Late",
                 "FB Early only", "FB Late only", "FB Early & Late"))
  )

dNdS_data <- model_data %>% 
  merge(omegas) %>% 
  filter(dNdS > 0.001) %>% 
  filter(dS < 2) %>% 
  mutate(ldNdS = log(dNdS))


celltypes = c("Endothelial", "Interstitial", "Supporting", 'Germ')

dnds_ct_models <- lapply(celltypes, function(ct){
  tmp_model_data <- dNdS_data %>% 
    filter(celltype == ct) 

  models <- list()
  models[[1]] <-  tmp_model_data %>%
    glmmTMB(ldNdS ~ scale(length)+ av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[2]] <- tmp_model_data %>% 
    glmmTMB(ldNdS ~ class + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[3]] <- tmp_model_data %>%
    glmmTMB(ldNdS ~ sig_HH41 + sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[4]] <- tmp_model_data %>%
    glmmTMB(ldNdS ~ class + sig_HH41 * sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  
  aic <- AIC(models[[1]], models[[2]], models[[3]], models[[4]]) %>%
    mutate(
      delta_AIC  = AIC - min(AIC),
      AIC_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
      model      = 1:4
    ) %>%
    arrange(AIC)
  
  
  mod <- aic %>%
    filter(delta_AIC < 2) %>%
    arrange(df, AIC) %>% 
    dplyr::slice(1) %>% 
    pull(model)
  
  model_tidy <- tidy(models[[mod]], effects = "fixed", conf.int = TRUE) %>% 
    mutate(across(where(is.numeric), ~round(.x, 5)))
  
  plot_data_dnds <- model_tidy %>%
    filter(term != "(Intercept)") %>%
    mutate(
      term = recode(
        term,
        sig_HH45FB = "HH45 FB",
        sig_HH41FB = "HH41 FB",
        sig_HH45MB = "HH45 MB",
        sig_HH41MB = "HH41 MB",
        sig_HH45NoExp = "HH45 NoExp",
        sig_HH41NoExp = "HH41 NoExp",
        `scale(length)` = "Transcript length",
        av_exp = "Mean expression",
        `scale(GC)` = "GC content"
      )
    )
  
  model_plot <- ggplot(plot_data_dnds, aes(x = estimate, y = term, colour = p.value < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(
      aes(xmin = conf.low, xmax = conf.high),
      height = 0
    ) +
    geom_point(size = 3) +
    labs(
      x = expression(paste("Effect on log(", d[N]/d[S], ") (β)")),
      y = NULL
    ) +
    theme_classic() + 
    theme(legend.position = 'none') + 
    scale_colour_manual(values = c("TRUE" = "blue4", "FALSE" = "grey"))
  
  out <- list()
  out$models <- models
  out$final_model <- models[[mod]]
  out$celltype <- ct
  out$which_model <- mod
  out$tidy_model <- model_tidy
  out$model_plot <- model_plot
  return(out)
})

names(dnds_ct_models) <- celltypes
####################


mdf <- dnds_ct_models$Germ$final_model
summary(mdf)
emm41  <- emmeans(mdf, ~ sig_HH41)
pw41 <- pairs(emm41, adjust = "tukey") %>% summary(infer = TRUE) %>% 
  as.data.frame() %>% 
  mutate(stage = 'HH41')
emm45  <- emmeans(mdf, ~ sig_HH45)
pw45 <- pairs(emm45, adjust = "tukey") %>% summary(infer = TRUE) %>% 
  as.data.frame() %>% 
  mutate(stage = 'HH45')
emm_both  <- emmeans(mdf, ~ sig_HH41 + sig_HH45)
pw_both <- pairs(emm_both, adjust = "tukey") %>% summary(infer = TRUE) #%>% 
 # as.data.frame() %>% 
 # mutate_if(is.numeric, round, digits =4)

pw_both %>% 
  filter(contrast %in% c(
    "UB MB - UB FB", 
    "NoExp MB - NoExp FB", 
    "UB MB - NoExp FB", 
    "UB MB - NoExp FB", 
    "NoExp MB - UB FB", 
    "MB MB - FB FB"

    
  ))


write.csv(pw_both, "data/manuscript/supplementary_tables/dnds_emmeans_germ.csv")
############## piNpiS #############
piNpiS_data <- model_data %>% 
  merge(popgen_mkt[popgen_mkt$site == 'all',c("gene", "piNpiS", 'DoS', "sel")], by = 'gene') %>%
  filter(!is.infinite(piNpiS)) %>%
  filter(!is.na(piNpiS)) %>%
  filter(piNpiS > 0) %>% 
  mutate(lpiNpiS = log(piNpiS))

pinpis_ct_models <- lapply(celltypes, function(ct){
  tmp_model_data <- piNpiS_data %>% 
    filter(celltype == ct)
  models <- list()
  models[[1]] <-  tmp_model_data %>%
    glmmTMB(lpiNpiS ~  scale(length)+ av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[2]] <- tmp_model_data %>% 
    glmmTMB(lpiNpiS ~ class + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[3]] <- tmp_model_data %>%
    glmmTMB(lpiNpiS ~ sig_HH41 + sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[4]] <- tmp_model_data %>%
    glmmTMB(lpiNpiS ~ sig_HH41 * sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  aic <- AIC(models[[1]], models[[2]], models[[3]], models[[4]]) %>%
    mutate(
      delta_AIC  = AIC - min(AIC),
      AIC_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
      model      = 1:4
    ) %>%
    arrange(AIC)
  
  
  mod <- aic %>%
    filter(delta_AIC < 2) %>%
    arrange(df, AIC) %>% 
    dplyr::slice(1) %>% 
    pull(model)
  if (is.na(mod)) mod <- length(models)  
  
  model_tidy <- tidy(models[[mod]], effects = "fixed", conf.int = TRUE) %>% 
    mutate(across(where(is.numeric), ~round(.x, 5)))
  
  plot_data_dnds <- model_tidy %>%
    filter(term != "(Intercept)") %>%
    mutate(
      term = recode(
        term,
        sig_HH45FB = "HH45 FB",
        sig_HH41FB = "HH41 FB",
        sig_HH45MB = "HH45 MB",
        sig_HH41MB = "HH41 MB",
        sig_HH45NoExp = "HH45 NoExp",
        sig_HH41NoExp = "HH41 NoExp",
        `scale(length)` = "Transcript length",
        av_exp = "Mean expression",
        `scale(GC)` = "GC content"
      ),
      term = fct_reorder(term, estimate)
    )
  
  model_plot <- ggplot(plot_data_dnds, aes(x = estimate, y = term, colour = p.value < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(
      aes(xmin = conf.low, xmax = conf.high),
      height = 0
    ) +
    geom_point(size = 3) +
    labs(
      x = expression(paste("Effect on log(", π[N]/π[S], ") (β)")),
      y = NULL
    ) +
    theme_classic() + 
    theme(legend.position = 'none') + 
    scale_colour_manual(values = c("TRUE" = "blue4", "FALSE" = "grey"))
  
  out <- list()
  out$models <- models
  out$final_model <- models[[mod]]
  out$tidy_model <- model_tidy
  out$celltype <- ct
  out$which_model <- mod
  out$model_plot <- model_plot
  return(out)
})

names(pinpis_ct_models) <- celltypes

mdf <- pinpis_ct_models$Germ$final_model
summary(mdf)
emm41  <- emmeans(mdf, ~ sig_HH41)

pw41 <- pairs(emm41, adjust = "tukey") %>% summary(infer = TRUE) %>% 
  as.data.frame() %>% 
  mutate(stage = 'HH41')
emm45  <- emmeans(mdf, ~ sig_HH45)
pw45 <- pairs(emm45, adjust = "tukey") %>% summary(infer = TRUE) %>% 
  as.data.frame() %>% 
  mutate(stage = 'HH45')
emm_both  <- emmeans(mdf, ~ sig_HH45 * sig_HH41)

pw_both <- pairs(emm_both, adjust = "tukey") %>% summary(infer = TRUE) %>% 
  as.data.frame() %>% 
  mutate_if(is.numeric, round, digits =4)

write.csv(pw_both, "data/manuscript/supplementary_tables/pinpis_emmeans_germ.csv")


dnds_plots <- lapply(dnds_ct_models, function(model){
  return((model$model_plot + ggtitle(model$celltype)))
})


pinpis_plots <- lapply(pinpis_ct_models, function(model){
  return((model$model_plot))
})

dnds_all_plots <- ggarrange(plotlist = dnds_plots, labels = LETTERS, align = 'hv', nrow = 1)
pinpis_all_plots <- ggarrange(plotlist = pinpis_plots, labels = LETTERS[5:10], align = 'hv', nrow = 1)

model_plots <- ggarrange(dnds_all_plots, pinpis_all_plots, nrow = 2, heights = c(9,8))
ggsave("plots/manuscript/S3.png", width = 12, height = 4)
system("open plots/manuscript/S3.png")
## Model tables 
a <- dnds_ct_models %>%
  lapply(function(model){
    out <- 
      model$tidy_model %>% 
      mutate(celltype = model$celltype) %>% 
      select(celltype, everything()) %>% 
      mutate(equation = "")
    out$equation[1] = formula(model$final_model) %>% as.character() %>% paste0(., collapse = "")
    return(out)
  }) %>% 
  bind_rows()
b <- pinpis_ct_models %>%
  lapply(function(model){
    out <- 
      model$tidy_model %>% 
      mutate(celltype = model$celltype) %>% 
      select(celltype, everything()) %>% 
      mutate(equation = "")
    out$equation[1] = formula(model$final_model) %>% as.character() %>% paste0(., collapse = "")
    return(out)
  }) %>% 
  bind_rows()
c <- rbind(a,b)
write.csv(c, "data/manuscript/supplementary_tables/dnds_pinpis_models.csv", row.names = FALSE)

## chisqaured of selection levels ##
HH41_germ <- piNpiS_data %>% 
  filter(celltype == 'Germ') %>% 
  filter(sig_HH41 != "NoExp") %>% 
  mutate(sig_HH41 = unfactor(sig_HH41))

chi_HH41_germ <- table(HH41_germ$sel, HH41_germ$sig_HH41) %>% 
  chisq.test()
chi_HH41_germ
##
HH45_germ <- piNpiS_data %>% 
  filter(celltype == 'Germ') %>% 
  filter(sig_HH45 != "NoExp") %>% 
  mutate(sig_HH45 = unfactor(sig_HH45))

tab <- table(HH45_germ$sel, HH45_germ$sig_HH45)

chi_HH45_germ <-  tab %>%  
  chisq.test()
chi_HH45_germ
chi_HH45_germ$stdres
chi_HH45_germ$expected
chi_HH45_germ$observed
cramer_v(tab)

############
HH41_sup <- piNpiS_data %>% 
  filter(celltype == 'Supporting') %>% 
  filter(sig_HH41 != "NoExp") %>% 
  mutate(sig_HH41 = unfactor(sig_HH41))


chi_HH41_sup <- table(HH41_sup$sel, HH41_sup$sig_HH41) %>% 
  chisq.test()
chi_HH41_sup
##
HH45_sup <- piNpiS_data %>% 
  filter(celltype == 'Supporting') %>% 
  filter(sig_HH45 != "NoExp") %>% 
  mutate(sig_HH45 = unfactor(sig_HH45))


chi_HH45_sup <- table(HH45_sup$sel, HH45_sup$sig_HH45) %>% 
  chisq.test()
chi_HH45_sup

chi_list <- list(
  Germ_HH41 = list(chi = chi_HH41_germ, celltype = "Germ",       stage = "HH41"),
  Germ_HH45 = list(chi = chi_HH45_germ, celltype = "Germ",       stage = "HH45"),
  Sup_HH41  = list(chi = chi_HH41_sup,  celltype = "Supporting", stage = "HH41"),
  Sup_HH45  = list(chi = chi_HH45_sup,  celltype = "Supporting", stage = "HH45")
)

chi_sum_table <- purrr::map_dfr(chi_list, function(x) {
  chi <- x$chi
  obs <- as.data.frame(as.table(chi$observed), stringsAsFactors = FALSE)
  res <- as.data.frame(as.table(chi$stdres),   stringsAsFactors = FALSE)
  
  tibble::tibble(
    celltype  = x$celltype,
    stage    = x$stage,
    sel       = obs$Var1,
    sig       = obs$Var2,
    observed  = obs$Freq,
    std_resid = round(res$Freq, 2),
    chi_sq    = round(unname(chi$statistic), 2),
    df        = unname(chi$parameter),
    p_value   = round(chi$p.value, 3),
    cramers_v = round(rstatix::cramer_v(chi$observed), 3)
  )
})

write.csv(chi_sum_table, "data/manuscript/supplementary_tables/supp_table_chisq.csv", row.names = FALSE)

combos <- expand_grid(ct = c("Germ", "Supporting"), st = c("HH41", "HH45"))

chi_fig <- chi_sum_table %>% 
  ggplot(aes(x = sig, y = observed, fill = sel)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_classic() + 
  scale_fill_brewer(palette = 'Set1') + 
  labs(fill = "", y = 'Number of genes', x = "") + 
  facet_wrap(~celltype + stage, nrow = 1)

ggsave("plots/manuscript/sup_chi_dos.pdf", chi_fig)


############
#tau models 
tau_data <- model_data %>% 
  filter(!is.na(tau)) %>% 
  mutate()
tau_ct_models <- lapply(celltypes, function(ct){
  tmp_model_data <- tau_data %>% 
    filter(celltype == ct) 
  models <- list()
  models[[1]] <-  tmp_model_data %>%
    glmmTMB(tau ~ scale(length)+ av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[2]] <- tmp_model_data %>% 
    glmmTMB(tau ~ class + scale(length) + av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[3]] <- tmp_model_data %>%
    glmmTMB(tau ~ sig_HH41 + sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[4]] <- tmp_model_data %>%
    glmmTMB(tau ~ sig_HH41 * sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  comps <- anova(models[[1]], models[[2]], models[[3]], models[[4]])
  
  aic <- AIC(models[[1]], models[[2]], models[[3]], models[[4]]) %>%
    mutate(
      delta_AIC  = AIC - min(AIC),
      AIC_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
      model      = 1:4
    ) %>%
    arrange(AIC)
  
  
  mod <- aic %>%
    filter(delta_AIC < 2) %>%
    arrange(df, AIC) %>% 
    dplyr::slice(1) %>% 
    pull(model)
  if (is.na(mod)) mod <- length(models) 
  
  model_tidy <- tidy(models[[mod]], effects = "fixed", conf.int = TRUE) %>% 
    mutate(across(where(is.numeric), ~round(.x, 5)))
  
  plot_data_dnds <- model_tidy %>%
    filter(term != "(Intercept)") %>%
    mutate(
      term = recode(
        term,
        sig_HH45FB = "HH45 FB",
        sig_HH41FB = "HH41 FB",
        sig_HH45MB = "HH45 MB",
        sig_HH41MB = "HH41 MB",
        sig_HH45NoExp = "HH45 NoExp",
        sig_HH41NoExp = "HH41 NoExp",
        `scale(length)` = "Transcript length",
        `scale(GC)` = "GC content"
      ))
  
  model_plot <- ggplot(plot_data_dnds, aes(x = estimate, y = term, colour = p.value < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(
      aes(xmin = conf.low, xmax = conf.high),
      height = 0
    ) +
    geom_point(size = 3) +
    labs(
      x = expression(paste("Effect on log(", tau, ") (β)")),
      y = NULL
    ) +
    theme_classic() + 
    theme(legend.position = 'none') + 
    scale_colour_manual(values = c("TRUE" = "blue4", "FALSE" = "grey"))
  
  out <- list()
  out$models <- models
  out$final_model <- models[[mod]]
  out$celltype <- ct
  out$which_model <- mod
  out$tidy_model <- model_tidy
  out$model_plot <- model_plot
  return(out)
})

names(tau_ct_models) <- celltypes

mdf <- tau_ct_models$Germ$final_model
summary(mdf)
emm  <- emmeans(mdf, ~ class_timing)
grid <- as.data.frame(emm)
pw <- pairs(emm, adjust = "tukey") %>% summary(infer = TRUE)
pw

tau_plot <- lapply(tau_ct_models, function(model){
  return((model$model_plot))
})

tau_all_plots <- ggarrange(plotlist = tau_plot, labels = LETTERS, align = 'hv', nrow = 1)



###### SPM model ####
spm_data2 <- spm_data %>% 
  mutate(
    class_timing = factor(
      ifelse(class == "UB", "UB", paste(class, stage_sig)),
      levels = c("UB", "MB Early only", "MB Late only", "MB Early & Late",
                 "FB Early only", "FB Late only", "FB Early & Late"))
  ) %>% 
  filter(!is.na(spm)) %>% 
  mutate(sig_HH41 = factor(sig_HH41, levels = c("UB", "NoExp", "MB", "FB"))) %>%
  mutate(sig_HH45 = factor(sig_HH45, levels = c("UB", "NoExp", "MB", "FB")))

spm_ct_models <- lapply(celltypes, function(ct){
  tmp_model_data <- spm_data2 %>% 
    ungroup() %>%
    filter(celltype == ct) %>% 
    mutate(spm = (spm * (n() - 1) + 0.5) / n())
  
  models <- list()
  models[[1]] <-  tmp_model_data %>%
    glmmTMB(spm ~ scale(length)+ av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[2]] <- tmp_model_data %>% 
    glmmTMB(spm ~ class + scale(length) + av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[3]] <- tmp_model_data %>%
    glmmTMB(spm ~ sig_HH41 + sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[4]] <- tmp_model_data %>%
    glmmTMB(spm ~ sig_HH41 * sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = beta_family(link = "logit"), data = .)
  models[[4]] <- models[[3]]
  aic <- AIC(models[[1]], models[[2]], models[[3]], models[[4]]) %>%
    mutate(
      delta_AIC  = AIC - min(AIC),
      AIC_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
      model      = 1:4
    ) %>%
    arrange(AIC)
  
  
  mod <- aic %>%
    filter(delta_AIC < 2) %>%
    arrange(df, AIC) %>% 
    dplyr::slice(1) %>% 
    pull(model)
  if (is.na(mod)) mod <- length(models) 
  
  model_tidy <- tidy(models[[mod]], effects = "fixed", conf.int = TRUE) %>% 
    mutate(across(where(is.numeric), ~round(.x, 5)))
  
  plot_data_dnds <- model_tidy %>%
    filter(term != "(Intercept)") %>%
    mutate(
      term = recode(
        term,
        sig_HH45FB = "HH45 FB",
        sig_HH41FB = "HH41 FB",
        sig_HH45MB = "HH45 MB",
        sig_HH41MB = "HH41 MB",
        sig_HH45NoExp = "HH45 NoExp",
        sig_HH41NoExp = "HH41 NoExp",
        `scale(length)` = "Transcript length",
        av_exp = "Mean expression",
        `scale(GC)` = "GC content"
      ),
      term = fct_reorder(term, estimate)
    )
  
  model_plot <- ggplot(plot_data_dnds, aes(x = estimate, y = term, colour = p.value < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(
      aes(xmin = conf.low, xmax = conf.high),
      height = 0
    ) +
    geom_point(size = 3) +
    labs(
      x = expression(paste("Effect on log(", tau, ") (β)")),
      y = NULL
    ) +
    theme_classic() + 
    theme(legend.position = 'none') + 
    scale_colour_manual(values = c("TRUE" = "blue4", "FALSE" = "grey"))
  
  out <- list()
  out$models <- models
  out$final_model <- models[[mod]]
  out$celltype <- ct
  out$which_model <- mod
  out$tidy_model <- model_tidy
  out$model_plot <- model_plot
  return(out)
})

names(spm_ct_models) <- celltypes

mdf <- spm_ct_models$Germ$final_model
summary(mdf)
emm  <- emmeans(mdf, ~ sig_HH41)
grid <- as.data.frame(emm)
pw <- pairs(emm, adjust = "tukey") %>% summary(infer = TRUE)
pw

spm_plot <- lapply(spm_ct_models, function(model){
  return((model$model_plot))
})

tidy_spm <- spm_ct_models$Germ$tidy_model
write.csv(tidy_spm, "data/manuscript/supplementary_tables/spm_model.csv", row.names = FALSE)

spm_all_plot <- ggarrange(plotlist = spm_plot, labels = LETTERS, align = 'hv', nrow = 1)



gd_b <- gd %>% 
  mutate(
    class_timing = factor(
      ifelse(class == "UB", "UB", paste(class, stage_sig)),
      levels = c("UB", "MB Early only", "MB Late only", "MB Early & Late",
                 "FB Early only", "FB Late only", "FB Early & Late"))
  )

gd_models <- lapply(celltypes, function(ct){
  tmp_model_data <- gd_b %>% 
    filter(celltype == ct) %>% 
    filter(Sex == "Fnet") %>% 
    mutate(class = factor(class, levels = c("UB", "NoExp", "FB", "MB"))) %>% 
    mutate(sig_HH41 = factor(sig_HH41, levels = c("UB", "NoExp", "FB", "MB"))) %>%
    mutate(sig_HH45 = factor(sig_HH45, levels = c("UB", "NoExp", "FB", "MB"))) %>%
    filter(!is.na(scldc))
  models <- list()
  models[[1]] <-  tmp_model_data %>%
    glmmTMB(scldc ~ scale(length)+ av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[2]] <- tmp_model_data %>% 
    glmmTMB(scldc ~ class + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[3]] <- tmp_model_data %>%
    glmmTMB(scldc ~ sig_HH41 + sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  models[[4]] <- tmp_model_data %>%
    glmmTMB(scldc ~ sig_HH41 * sig_HH45 + scale(length) + av_exp + scale(GC) + (1|chromosome), family = gaussian(), data = .)
  

  aic <- AIC(models[[1]], models[[2]], models[[3]], models[[4]]) %>%
    mutate(
      delta_AIC  = AIC - min(AIC),
      AIC_weight = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
      model      = 1:4
    ) %>%
    arrange(AIC)
  
  
  mod <- aic %>%
    filter(delta_AIC < 2) %>%
    arrange(df, AIC) %>% 
    dplyr::slice(1) %>% 
    pull(model)
  if (is.na(mod)) mod <- length(models)   
  model_tidy <- tidy(models[[mod]], effects = "fixed", conf.int = TRUE) %>% 
    mutate(across(where(is.numeric), ~round(.x, 5)))
  
  # plot_data_dnds <- model_tidy %>%
  #   filter(term != "(Intercept)") %>%
  #   mutate(
  #     term = recode(
  #       term,
  #       sig_HH45FB = "HH45 FB",
  #       sig_HH41FB = "HH41 FB",
  #       sig_HH45MB = "HH45 MB",
  #       sig_HH41MB = "HH41 MB",
  #       sig_HH45NoExp = "HH45 NoExp",
  #       sig_HH41NoExp = "HH41 NoExp",
  #       `scale(length)` = "Transcript length",
  #       av_exp = "Mean expression",
  #       `scale(GC)` = "GC content"
  #     ),
  #     term = fct_reorder(term, estimate)
  #   )
  # 
  # model_plot <- ggplot(plot_data_dnds, aes(x = estimate, y = term, colour = p.value < 0.05)) +
  #   geom_vline(xintercept = 0, linetype = "dashed") +
  #   geom_errorbarh(
  #     aes(xmin = conf.low, xmax = conf.high),
  #     height = 0
  #   ) +
  #   geom_point(size = 3) +
  #   labs(
  #     x = expression(paste("Effect on log(", tau, ") (β)")),
  #     y = NULL
  #   ) +
  #   theme_classic() + 
  #   theme(legend.position = 'none') + 
  #   scale_colour_manual(values = c("TRUE" = "blue4", "FALSE" = "grey"))
  # 
  out <- list()
  out$models <- models
  out$final_model <- models[[mod]]
  out$celltype <- ct
  out$which_model <- mod
  out$tidy_model <- model_tidy
  #out$model_plot <- model_plot
  return(out)
})

names(gd_models) <- celltypes

mdf <- gd_models$Germ$final_model
summary(mdf)
emm  <- emmeans(mdf, ~ class_timing)
grid <- as.data.frame(emm)
pw <- pairs(emm, adjust = "tukey") %>% summary(infer = TRUE)
pw %>% 
  filter(p.value < 0.05)

tau_plot <- lapply(tau_ct_models, function(model){
  return((model$model_plot))
})

tau_all_plots <- ggarrange(plotlist = tau_plot, labels = LETTERS, align = 'hv', nrow = 1)
