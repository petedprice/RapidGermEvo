ortho_long <- ortho_table %>% 
  dplyr::select('duck_gene', 'guineafowl_gene', 'pheasant_gene', 'HOG', "OG") %>% 
  pivot_longer(cols = c("duck_gene", "guineafowl_gene", 'pheasant_gene'), names_to = 'species', values_to = 'gene') %>% 
  mutate(species = str_split(species, "_", simplify = T)[,1])


tmp <- DGE_sum %>% 
  filter(stage != 'all') %>% 
  mutate(ED = ifelse(stage == "Early", "HH41", "HH45")) %>% 
  filter(celltype %in% c("Supporting", "Germ", "Interstitial", "Endothelial")) %>% 
  group_by(gene, celltype, species) %>% 
  reframe(sig = paste0(unique(sig)[order(unique(sig))], collapse = "")) %>% 
  mutate(sig = case_when(
    sig %in% c("MBUB", "UBMB") ~ "MB",
    sig %in% c("FBUB", "UBFB") ~ "FB",
    sig %in% c("MBFB", "FBMB") ~ "SWAP",
    .default = sig
  )) %>% 
  filter(sig != "SWAP") %>% 
  mutate(sig = factor(sig, levels = c("UB", "FB", "MB"))) 

to_data_base <- tmp %>% 
  merge(ortho_long, by = c('gene', 'species')) %>% 
  group_by(HOG, celltype) %>% 
  mutate(n = dplyr::n(),
         sign = length(unique(sig))) %>% 
  #filter(n == 3) %>% 
  reframe(
    n=n[1],
    sign = n_distinct(sig),
    sig2 = paste0(sig, collapse = "_"),
    class = ifelse(n ==3, case_when(
      all(sig == "FB") ~ "FB (3/3)",
      all(sig == "MB") ~ "MB (3/3)",
      sig[species == "duck"] == "MB" &
        sum(sig[species != "duck"] == "MB") == 1 ~ "MB (2/3)",
      sig[species == "duck"] == "FB" &
        sum(sig[species != "duck"] == "FB") == 1 ~ "FB (2/3)",
      sig[species == "duck"] == "MB" &
        all(sig[species != "duck"] != "MB") ~ "MB (1/3)",
      sig[species == "duck"] == "FB" &
        all(sig[species != "duck"] != "FB") ~ "FB (1/3)",
  
  
  
  
      sig[species == "duck"] == "FB" &
        ("MB" %in% sig[species != "duck"]) ~ "FB_to_MB",
  
      sig[species == "duck"] == "UB" &
        (sig[species == 'guineafowl'] == "FB"| sig[species == 'pheasant'] == "FB") ~ "UB_to_FB",
      sig[species == "duck"] == "UB" &
        (sig[species == 'guineafowl'] == "MB"| sig[species == 'pheasant'] == "MB") ~ "UB_to_MB",
  
      all(sig == "UB") ~ "UB (3/3)",
  
      TRUE ~ "other"
    ), "na")
      
    ) %>%  mutate(class = factor(class, 
                        levels = c("FB (3/3)", "FB (2/3)", "FB (1/3)", "MB (3/3)", "MB (2/3)", "MB (1/3)", "UB (3/3)", "UB_to_FB", 'UB_to_MB', "na"))
  ) %>% 
  merge(ortho_long[ortho_long$species == 'duck',c("HOG", "OG", "gene")]) %>%
  merge(z, by = 'gene') %>%
  filter(!chr %in% c("Z", "W", "Unknown"))

