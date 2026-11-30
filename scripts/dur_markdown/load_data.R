#DGE data
load('data/DGE_data_har.RData')
DGE_sum$species <- tolower(DGE_sum$species)
tau_sum$species <- tolower(tau_sum$species)
tau_DGE <- merge(tau_sum, DGE_sum, by = c("species", "gene"), all = T)



#Markers
markers <- read.csv("data/markers.csv") %>% 
  filter(Use == "Yes") 
#Omegas
omegas <- read.csv("data/all_sp_omega_genes.csv") %>% 
  filter(dN > 0, 
         dS > 0,
         dS < 2, 
         dNdS < 5 & dNdS > 0.00001)



#Graph data
load("data/graph_data.RData")
#popgen and mkt test stats 
load('data/POPGEN_MKT.RData')
#GC content for each gene 
load("data/GC_content.RData")
#Load UMAP Plot data
load("data/UMAP_PLOT_DATA.RData")
#Load germline UMAP plot data 
load("data/germ_stage_umap.RData")
#Read orthotable in 
ortho_table <- read.csv("data/ortho_table.csv", row.names = 1)
#Load annotation data
load("data/annotation_data.RData")
#Additional metadata 
load("data/additional_metadata.RData")
#load cell type mean expresion 
load("data/mean_exp_celltype.RData")
#Load germ mds
load('data/sperm_mds.RData')


celltypes <- lapply(plot_data, function(x){return(x$UMAP$celltype%>% unique())}) %>% unlist() %>% unique() %>% 
  .[is.na(suppressWarnings(as.numeric(.)))]
celltypes <- celltypes[!grepl("Unknown", celltypes)]
species_colours <- setNames(c("#332288", "#88CCEE", "#44AA99", "#FF7F00", "#999933", "#117733",
                              "#CC6677", "#882255", "#E41A1C", "#377EB8", "#4DAF4A",
                              "#984EA3", "#DDCC90",  "#A65628", "#FFFF20", "grey20"), 
                            celltypes)
species_colours <- c(species_colours, "#984EA3")
names(species_colours)[length(species_colours)] <- "Supporting"
plot_data <- lapply(plot_data, function(x){
  x$UMAP$celltype = factor(x$UMAP$celltype, levels = names(species_colours))
  return(x)
})


sex_bias_col = list(UB = 'grey30', FB = 'red4', MB = "blue3")

stage_cols = list(HH41 = '#E8A23C', HH45 = '#3B7A9E', 
                  Early = '#E8A23C', Late = '#3B7A9E')




