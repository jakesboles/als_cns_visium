library(tidyverse)
library(ggplot2)
library(paletteer)

setwd("/projects/b1169/boles/als_cns_visium/")

plots_dir <- "figures/supp6/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

st_modules <- read.csv("results/wgcna_consensus/modules.csv") %>%
  dplyr::select(c(gene_name, module)) %>% 
  mutate(module = case_when(module == "brown" ~ "Spatial module 1",
                            module == "green" ~ "Spatial module 2",
                            module == "yellow" ~ "Spatial module 3",
                            module == "blue" ~ "Spatial module 4",
                            .default = module))

scrna_modules <- read.csv("../als_cns_scrnaseq/results/wgcna_consensus/Microglia/modules.csv") %>%
  dplyr::select(c(gene_name, module)) %>% 
  mutate(module = case_when(module == "blue" ~ "MG module 1",
                            module == "turquoise" ~ "MG module 2",
                            module == "green" ~ "MG module 3",
                            .default = module))

tab <- full_join(st_modules,
                 scrna_modules,
                 by = "gene_name") %>%
  replace(is.na(.), "dropped") # %>% 
  # mutate(module.x = if_else(module.x == "yellow", module.x, "gold"),
  #        module.y = if_else(module.y %in% c("blue", "turquoise"), module.y, "gold"))

colors1 <- unique(tab[,2])
colors2 <- unique(tab[,3])

n1 <- length(colors1)
n2 <- length(colors2)

p_tab <- matrix(0, nrow = n1, ncol = n2)
count_tab <- matrix(0, nrow = n1, ncol = n2)

bonf <- n1 * n2

for (k in 1:n1){
  for(j in 1:n2){
    
    members1 <- tab[,2] == colors1[k]
    members2 <- tab[,3] == colors2[j]
    
    p_tab[k, j] = bonf * (fisher.test(members1, members2, alternative = "greater")$p.value)
    
    count_tab[k, j] = length(intersect(tab$gene[members1], tab$gene[members2]))
  }
}

p_tab_long <- p_tab %>%
  as.data.frame()

colnames(p_tab_long) <- colors2
rownames(p_tab_long) <- colors1

count_tab_long <- count_tab %>% 
  as.data.frame()

colnames(count_tab_long) <- colors2
rownames(count_tab_long) <- colors1

# count_tab %>%
#   as.data.frame() %>%
#   rownames_to_column(var = "y") %>%
#   mutate(y = as.numeric(y)) %>%
#   mutate(y = (n1 + 1) - y) %>%
#   pivot_longer(2:(ncol(count_tab) + 1),
#                names_to = "x")
# 
# count_tab_long$x <- str_replace_all(count_tab_long$x, "V", "")
# count_tab_long$x <- as.numeric(count_tab_long$x)

p_tab_long <- p_tab_long %>%
  rownames_to_column(var = "colors1") %>%
  pivot_longer(2:(ncol(p_tab_long) + 1),
               names_to = "colors2")
p_tab_long$colors1 <- factor(p_tab_long$colors1,
                             levels = rev(unique(p_tab_long$colors1)))
p_tab_long$colors2 <- factor(p_tab_long$colors2,
                             levels = unique(p_tab_long$colors2))

count_tab_long <- count_tab_long %>% 
  rownames_to_column(var = "colors1") %>% 
  pivot_longer(2:(ncol(count_tab_long) + 1),
               names_to = "colors2")
count_tab_long$colors1 <- factor(count_tab_long$colors1,
                             levels = rev(unique(count_tab_long$colors1)))
count_tab_long$colors2 <- factor(count_tab_long$colors2,
                             levels = unique(count_tab_long$colors2))

colnames(p_tab_long) <- c("colors1", "colors2", "p")
colnames(count_tab_long) <- c("colors1", "colors2", "count")

full_join(p_tab_long,
          count_tab_long) %>% 
  filter(count != 0) %>%
  mutate(p = if_else(p < 0.05, "True", "False")) %>%
  ggplot(aes(x = colors2,
             y = colors1)) +
  geom_point(aes(color = log10(count),
                 size = p)) +
  # scale_fill_manual(values = c("gray60", "gold")) + 
  labs(x = "scRNAseq MG modules",
       y = "Visium modules",
       size = "Adjusted\np < 0.05?",
       color = "Genes overlapping\n(log10)") + 
  ggtitle("Gene overlap between scRNAseq and Visium modules") +
  scale_color_paletteer_c("grDevices::Viridis", direction = 1) + 
  scale_size_manual(values = c(0.3, 2)) +
  theme_minimal() +
  rotate_x_text(90) +
  theme_als_project(title_size = 7) + 
  theme(legend.box.spacing = unit(0.01, "cm"))
save_figure(last_plot(),
            filename = paste0(plots_dir, "wgcna_gene_overlap.pdf"),
            height = 2.1, width = 4)

# p <- p_tab_long %>%
#   mutate(value = if_else(value > 0.05, "False", "True")) %>%
#   ggplot(aes(x = colors2, y = colors1)) + 
#   geom_tile(aes(fill = value), color = "black") +
#   scale_fill_manual(values = c("gray60", "gold")) + 
#   # rasterize(
#   # geom_text(data = count_tab_long, aes(x = x, y = y, label = value),
#   #           size = 5/.pt),
#   # dpi = 1600
#   # ) +
#   labs(x = "scRNAseq MG modules",
#        y = "Visium modules",
#        fill = "Adjusted\np < 0.05?") + 
#   ggtitle("Gene overlap between scRNAseq and Visium modules") +
#   theme_minimal() +
#   rotate_x_text(90) +
#   theme_als_project(title_size = 7) + 
#   theme(legend.box.spacing = unit(0.01, "cm"))
# save_figure(p,
#             filename = paste0(plots_dir, "wgcna_gene_overlap.pdf"),
#             height = 2.1, width = 4)
