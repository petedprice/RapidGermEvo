library(ggplot2)
library(ggtree)
library(ape)
library(patchwork)
library(ggimage)
library(aplot)
library(dplyr)

transparent_theme <- theme(
  panel.background = element_rect(fill = "transparent", colour = NA),
  plot.background  = element_rect(fill = "transparent", colour = NA)
)


trees <- read.nexus("data/trees/output.nex")
mcc <- maxCladeCred(trees)
keep <- c("Anas_platyrhynchos", "Numida_meleagris", "Phasianus_colchicus")
tree <- keep.tip(mcc, keep)
tree$tip.label <- c("Anas_platyrhynchos" = "Duck",
                    "Numida_meleagris"   = "Guineafowl",
                    "Phasianus_colchicus" = "Pheasant")[tree$tip.label]


img_paths <- data.frame(
  label = c("Guineafowl", "Pheasant", "Duck"),
  image = c("plots/animal_vectors/guineafowl.svg",
            "plots/animal_vectors/pheasant.svg",
            "plots/animal_vectors/mallard.svg")
)
bar_len <- 10   # length of the bar in million years


tree_plot <- ggtree(tree, ladderize = FALSE, linewidth = 0.8) %<+% img_paths +
  geom_tiplab(aes(image = image), geom = "image", size = c(0.23,0.23,0.37), offset = c(31,31,41)) +
  geom_segment(x = 0, xend = 0+bar_len, y = 0.4, yend = 0.4, linewidth = 0.8) +
  annotate("text", x = 30, y = 0.05, label = paste(bar_len, "MYA"), size = 3) +
  theme_tree() +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.7))) + 
  transparent_theme

tree_plot

species_order <- rev(get_taxa_name(tree_plot))



# ---- 2. Dot matrix data ----
dot_data <- data.frame(
  species = rep(species_order, 9),
  category = rep(c("FB3", "FB2a", "FB2b", "FB1", "MB3", "MB2a", "MB2b", "MB1", "UB"), each = 3),
  x_pos = rep(c(1, 1.8, 2.2, 3, 4, 4.8, 5.2, 6, 7), each = 3),
  filled = c(
    TRUE,  TRUE,  TRUE,    # FB (3/3)
    TRUE,  FALSE, TRUE,    # FB (2/3)a
    FALSE, TRUE,  TRUE,    # FB (2/3)b
    FALSE, FALSE, TRUE,    # FB (1/3)
    TRUE,  TRUE,  TRUE,    # MB (3/3)
    TRUE,  FALSE, TRUE,    # MB (2/3)a
    FALSE, TRUE,  TRUE,    # MB (2/3)b
    FALSE, FALSE, TRUE,    # MB (1/3)
    FALSE, FALSE, FALSE    # UB
  )
) %>% 
  mutate(class = case_when(
    category == 'FB3' ~ "FB (3/3)",
    category %in% c('FB2a', 'FB2b') ~ "FB (2/3)",
    category == 'FB1' ~ "FB (1/3)",
    category == 'MB3' ~ "MB (3/3)",
    category %in% c('MB2a', 'MB2b') ~ "MB (2/3)",
    category == 'MB1' ~ "MB (1/3)",
    category == 'UB' ~ "UB (3/3)"
  ))

dot_data$y_pos <- rep(seq_along(species_order), 9)
dot_data$group <- c(rep("FB", 12), rep("MB", 12), rep("UB", 3))

# Combined variable: coloured-by-group when filled, white/empty when not
dot_data <- dot_data %>%
  mutate(fill_group = ifelse(filled, group, "empty"))

# ---- 3. Connecting lines, carrying group through for colour ----
line_data <- dot_data %>%
  filter(filled) %>%
  group_by(x_pos, group) %>%
  filter(n() > 1) %>%
  summarise(y_min = min(y_pos), y_max = max(y_pos), .groups = "drop")

# ---- 4. Colour scale: reuse sex_bias_col, add white for empty dots ----
matrix_fill_col <- c(sex_bias_col, empty = "white")

# ---- 5. Matrix plot ----
matrix_plot <- ggplot() +
  geom_segment(data = line_data,
               aes(x = x_pos, xend = x_pos, y = y_min, yend = y_max, colour = group),
               linewidth = 1) +
  geom_point(data = dot_data,
             aes(x = x_pos, y = y_pos, fill = fill_group, colour = group),
             shape = 21, size = 2.5, stroke = 1) +
  scale_fill_manual(values = matrix_fill_col, guide = "none") +
  scale_colour_manual(values = sex_bias_col, guide = "none") +
  scale_x_continuous(
    breaks = 1:7,
#    breaks = c(1, 2.25, 3.5, 4.5, 5.75, 7, 8),
    labels = c("FB (3/3)", "FB (2/3)", "FB (1/3)", "MB (3/3)", "MB (2/3)", "MB (1/3)", "UB (3/3)"),
    limits = c(0.4, 7.6),
    expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(0.5, length(species_order) + 0.5), expand = c(0, 0)) +
  theme_void() +
  theme(
    axis.text.x = element_text(size = 11, margin = margin(t = 5), angle = 0),
    axis.ticks.x = element_line(colour = "black"),
    plot.margin = margin(l = 0)
  )

matrix_plot


tree_plot   <- tree_plot   + transparent_theme
matrix_plot <- matrix_plot + transparent_theme

# ---- 6. Combine with tree ----
final_plot <- tree_plot + matrix_plot +
  plot_layout(widths = c(1, 5))

ggsave(file = 'plots/manuscript/figure3_phylo_panel.pdf', final_plot,  width = 7, height = 2)
#system("open plots/manuscript/figure3_phylo_panel.pdf")
