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
