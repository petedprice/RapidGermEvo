library(tidyverse)
library(ape)
library(stringr)
library(plyranges) 
library(rtracklayer)
select <- dplyr::select
rename <- dplyr::rename 

rm = list(ls())

z <- import('data/genome_files/gffs/Anas_platyrhynchos.gff') %>% as.data.frame() %>% 
  dplyr::select(gene, ID) %>% 
  unique() 
zn <- import('data/genome_files/gffs/Numida_meleagris.gff') %>% as.data.frame() %>% 
  dplyr::select(gene, ID) %>% 
  unique() 
zp <- import('data/genome_files/gffs/Phasianus_colchicus.gff') %>% as.data.frame() %>% 
  dplyr::select(gene, ID) %>% 
  unique() 

N0 <- read.table("data/omegas/N0.tsv", sep = '\t', header = T) %>% 
  dplyr::select(OG, HOG, `Anas_platyrhynchos.protein_longest`, 
                `Numida_meleagris.protein_longest`, 
                `Phasianus_colchicus.protein_longest`)

ortho_table <- N0 %>% 
  filter(!grepl(',', Anas_platyrhynchos.protein_longest)) %>% 
  filter(!grepl(',', Numida_meleagris.protein_longest)) %>% 
  filter(!grepl(',', Phasianus_colchicus.protein_longest)) %>% 
  filter(!(Phasianus_colchicus.protein_longest %in% c(" ", "") & 
             Numida_meleagris.protein_longest %in% c(" ", "") &
             Anas_platyrhynchos.protein_longest %in% c(" ", "")
  )) %>% 
  merge(z %>% dplyr::rename(duck_gene = gene), by.y = 'ID', by.x = 'Anas_platyrhynchos.protein_longest') %>% 
  merge(zn %>% dplyr::rename(guineafowl_gene = gene), by.y = 'ID', by.x = 'Numida_meleagris.protein_longest') %>% 
  merge(zp %>% dplyr::rename(pheasant_gene = gene), by.y = 'ID', by.x = 'Phasianus_colchicus.protein_longest')

write.csv(ortho_table, "data/ortho_table.csv")

get_omega_func <- function(x, species){
  split1 <- str_split(x, "/")[[1]]
  sp <- str_split(split1[length(split1)], "_")[[1]][1] %>% paste0(collapse = "_")
  HOG <- str_split(split1[length(split1)], "_")[[1]][2]
  sp_name <- species[sp]
  #sp_name <- sp
  x_lines <- readLines(x)
  start <- which(x_lines == 'dN & dS for each branch')+4
  end <- grep("tree length for dN:", x_lines)-2
  indx <- c(start:end)
  
  data <- x_lines[indx] %>% 
    strsplit(., " ") %>% 
    sapply(., function(x) x[x != ""]) %>% t() %>% 
    as.data.frame() %>% 
    dplyr::rename(branch = V1, t = V2, N = V3, S = V4, `dNdS` = V5, 
                  dN = V6, dS = V7, `N*dN` = V8, `S*dS` = V9)
  data$species_node <- str_split(data$branch, "\\.", simplify = T)[,3]
  data$species_node_name <- "node"
  
  branch_check_indx <- grep('tree length =', x_lines)+2
  branch_check <- x_lines[c(branch_check_indx, branch_check_indx+2)] %>% 
    strsplit(., "")
  
  bc_numbers <- branch_check[[1]]
  bc_names <- branch_check[[2]]
  writeLines(bc_numbers, "tmp_bc_numbers.txt")
  writeLines(bc_names, "tmp_bc_names.txt")
  
  bc_numbers_tree <- read.tree("tmp_bc_numbers.txt")$tip.label
  bc_names_tree <- read.tree("tmp_bc_names.txt")$tip.label
  names(bc_names_tree) <- bc_numbers_tree
  
  #use this naming to change species_node_name 
  data$species_node_name <- bc_names_tree[data$species_node]
  
  species_dNdS <- data %>% 
    filter(species_node_name == sp_name) %>% 
    select(dNdS) %>% 
    as.numeric()
  
  ssdata <- data %>% 
    filter(as.numeric(dNdS) == as.numeric(species_dNdS))
  species_dS <- sum(as.numeric(ssdata$dS))
  species_dN <- sum(as.numeric(ssdata$dN))
  species_N <- sum(as.numeric(ssdata$N))
  species_S <- sum(as.numeric(ssdata$S))
  NdN <- sum(as.numeric(ssdata$N) * as.numeric(ssdata$dN))
  SdS <- sum(as.numeric(ssdata$S) * as.numeric(ssdata$dS))
  out_data <- data.frame(species = sp, species_sci = sp_name, dS = species_dS, 
                         dN = species_dN, NdN = NdN, SdS = SdS, N = species_N, S = species_S,
                         dNdS = species_dNdS, HOG = HOG)
  return(out_data)
  
}

branch_folders <- list.files("data/omegas/pergene_branch_model_summaries/", full.names = T,  
                             pattern = '_branch_models')
#Duck
duck <- c("A_pla")
names(duck) <- c("duck")
branch_files <- list.files(branch_folders, full.names = T, recursive = T, pattern = "duck")
duck_omegas <- lapply(branch_files, get_omega_func, species = duck) %>% 
  bind_rows() %>% 
  merge(N0[,c('OG', 'HOG', 'Anas_platyrhynchos.protein_longest')], 
        all.y = F, by.x = 'HOG', by.y = 'HOG') %>% 
  merge(z, by.x = 'Anas_platyrhynchos.protein_longest', by.y = 'ID') %>% 
  dplyr::rename(protein_longest = Anas_platyrhynchos.protein_longest)

#Pheasant
pheasant <- c("P_col")
names(pheasant) <- c("pheasant")
ph_branch_files <- list.files(branch_folders, full.names = T, recursive = T, pattern = "pheasant")
pheasant_omegas <- lapply(ph_branch_files, get_omega_func, species = pheasant) %>% 
  bind_rows() %>% 
  merge(N0[,c('OG', 'HOG', 'Phasianus_colchicus.protein_longest')], 
        all.y = F, by.x = 'HOG', by.y = 'HOG') %>% 
  merge(zp, by.x = 'Phasianus_colchicus.protein_longest', by.y = 'ID') %>% 
  dplyr::rename(protein_longest = Phasianus_colchicus.protein_longest)

#Guineafowl
guineafowl <- c("N_mel")
names(guineafowl) <- c("guineafowl")
g_branch_files <- list.files(branch_folders, full.names = T, recursive = T, pattern = "guineafowl")
guineafowl_omegas <- lapply(g_branch_files, get_omega_func, species = guineafowl) %>% 
  bind_rows() %>% 
  merge(N0[,c('OG', 'HOG', 'Numida_meleagris.protein_longest')], 
        all.y = F, by.x = 'HOG', by.y = 'HOG') %>% 
  merge(zn, by.x = 'Numida_meleagris.protein_longest', by.y = 'ID') %>% 
  dplyr::rename(protein_longest = Numida_meleagris.protein_longest)


duck_omegas %>% 
  dplyr::rename(Anas_platyrhynchos.protein_longest = protein_longest) %>% 
  write.table(., "data/omega_genes.csv", sep = ',')

all_omegas <- rbind(guineafowl_omegas, 
                    pheasant_omegas, 
                    duck_omegas)

write.table(all_omegas, "data/all_sp_omega_genes.csv", sep = ',')
dim(all_omegas)
