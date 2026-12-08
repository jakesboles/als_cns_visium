library(tidyverse)
library(ggplot2)
library(paletteer)

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_csdn_scrnaseq/r_scripts/plot_theme.R")

plots_dir <- "figures/supp5/"
dir.create(plots_dir)

p_df <- read.csv("results/wgcna_cross_modality/pvals_Microglia_into_spatial.csv") %>% 
  pivot_longer(!X,
               names_to = "metric", values_to = "pval")
z_df <- read.csv("results/wgcna_cross_modality/observed_Microglia_into_spatial.csv") %>% 
  pivot_longer(!X,
               names_to = "metric", values_to = "obs")

full_join(p_df,
          z_df,
          by = c("X", "metric")) %>% 
  mutate(pval = p.adjust(pval)) %>% 
  mutate(sig = case_when(pval < 0.001 ~ "***",
                         pval < 0.01 ~ "**",
                         pval < 0.05 ~ "*", 
                         TRUE ~ "")) %>% 
  mutate(X = case_when(X == "turquoise" ~ "MG module 1",
                       X == "blue" ~ "MG module 2",
                     X == "green" ~ "MG module 3",
                     TRUE ~ X)) %>%
  # group_by(X) %>%
  # mutate(obs = scale(obs)[,1]) %>%
  ggplot(aes(x = X,
             y = metric)) + 
  geom_tile(aes(fill = obs)) + 
  geom_text(aes(label = sig),
            size = 5 / .pt) +
  scale_fill_paletteer_c("grDevices::Plasma") +
  labs(x = "scRNAseq MG module",
       y = "Module preservation metric",
       fill = "Observed\nstatistic") +
  ggtitle("Preservation of MG modules in Visium data") +
  theme_minimal() + 
  theme_als_project(title_size = 7) + 
  rotate_x_text(90) + 
  theme(legend.box.spacing = unit(0.01, "cm"),
        plot.title = element_text(margin = margin(b = 1, "cm")))
save_figure(last_plot(),
            filename = paste0(plots_dir, "module_preservation_with_scrnaseq_heatmap.pdf"),
            height = 2, width = 3.5)
