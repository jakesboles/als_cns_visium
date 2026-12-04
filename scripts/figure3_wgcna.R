library(Seurat)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(paletteer)
library(BPCells)
library(ggbeeswarm)
library(scCustomize)
library(ggpubr)
library(scales)

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

in_dir <- paste0("results/wgcna_consensus/")

plots_dir <- "figures/figure3/"

mois <- c("yellow")
# moi_names <- c("ALS module 1", "ALS module 2")
# moi_colors <- c("#3B3B98", "#8C510A")
moi_colors <- c("#F0A500")

# kME plots ---------------------------------------------------------------

modules <- read.csv(paste0(in_dir, "modules.csv"))

for (i in seq_along(mois)){
  
  modules %>% 
    filter(color == mois[i]) %>% 
    arrange(desc(!!sym(paste0("kME_", mois[i])))) %>% 
    mutate(gene_name = fct_inorder(gene_name)) %>% 
    slice_head(n = 25) %>%
    ggplot(aes(x = !!sym(paste0("kME_", mois[i])),
               y = gene_name)) + 
    geom_col(color = "black",
             fill = moi_colors[i],
             linewidth = 0.25) + 
    scale_y_discrete(limits = rev) + 
    scale_x_continuous(expand = c(0, 0),
                       n.breaks = 4) + 
    labs(x = "kME") +
    ggtitle(paste0("Top gene members")) +
    theme_linedraw() + 
    theme_als_project(title_size = 7) +
    theme(axis.title.y = element_blank(),
          axis.title.x = element_text(margin = margin(t = 0.025, unit = "cm")),
          legend.title = element_blank(),
          legend.position = "none",
          axis.ticks.y = element_blank(),
          plot.title = element_text(margin = margin(b = 0.05, unit = "cm")),
          # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
          strip.text = element_text(face = "bold", color = "black"),
          axis.text.y = element_text(size = 5),
          plot.margin = margin(0, 0, 0, 0))
  save_figure(last_plot(),
              filename = paste0(plots_dir, "wgcna_module", i, "_kme_bars.pdf"),
              height = 2, width = 1.25)
}

# Make Seurat object ------------------------------------------------------

meta <- readRDS("data/04_spot_annotation/metadata.rds")

raw_mat <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
raw_mat <- raw_mat[, rownames(meta)]

images <- readRDS("data/04_spot_annotation/images.rds")

obj <- CreateSeuratObject(counts = raw_mat, meta.data = meta, assay = "Spatial")
obj@images <- images

cca <- readRDS("data/05_integration/cca.rds")
cca@cell.embeddings <- cca@cell.embeddings[rownames(meta), ]
obj[["cca"]] <- cca

obj <- obj %>%
  subset(region %in% c("WM", "GM"))

obj$compartment <- paste0(obj$tissue, "_", obj$region)

obj <- NormalizeData(obj)

scores <- read.csv(paste0(in_dir, "module_scores_ucell.csv"))

obj <- AddMetaData(obj,
                   scores)

# Spatial FeaturePlots ------------------------------------------------------------

module_grad <-c("#1C1C1C", "#4D3A20", "#805C21", "#B77F1A", "#F0A500")

example_images <- c("JSB146.4", "AN72.8", "AN67.7", "AN72.4")

example_module <- "yellow"

SpatialFeaturePlot(obj,
                   images = example_images,
                   features = paste0(example_module, "_UCell_kNN"),
                   # colors_use = viridis_inferno_light_high,
                   image.alpha = 0,
                   pt.size = 5,
                   ncol = 2,
                   keep.scale = "all") 

# Expression plots ---------------------------------------------------

scores <- scores %>%
  mutate(group = factor(group,
                        levels = c("Control", "sALS", "C9orf72"),
                        labels = c("Control", "sALS", "C9orf72-ALS")),
         compartment = paste0(tissue, "_", region),
         compartment = factor(compartment, 
                              levels = sort(unique(compartment)),
                              labels = sort(unique(compartment)) %>% str_replace_all("_", " ") %>% str_to_upper()))



pb <- scores %>%
  group_by(sample, group, compartment) %>%
  mutate(across(where(is.numeric), median)) %>%
  distinct(sample, compartment, .keep_all = T)

p1 <- pb %>%
  ggplot(aes(x = group,
             y = !!sym(paste0(mois[i], "_UCell_kNN")))) + 
  geom_quasirandom(aes(color = group),
                   shape = 16,
                   size = 1,
                   alpha = 0.7) + 
  stat_summary(fun = mean,
               geom = "crossbar",
               linewidth = 0.1) +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               linewidth = 0.12,
               width = 0.6) +
  facet_wrap(. ~ compartment,
             nrow = 1) + 
  scale_color_manual(values = c("#b8b0a8", "#0CAA00", "#CC00FF")) + 
  # labs(y = paste0(str_to_title(mois[i]), " module score")) +
  theme_linedraw() +
  theme_als_project() +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "none",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

p2 <- scores %>% 
  ggplot(aes(x = group,
             y = !!sym(paste0(mois[i], "_UCell_kNN")))) + 
  geom_violin(aes(fill = group),
              linewidth = 0.25) + 
  facet_wrap(. ~ tissue,
             nrow = 1) + 
  scale_fill_manual(values = c("#b8b0a8", "#0CAA00", "#CC00FF")) + 
  # labs(y = paste0(str_to_title(mois[i]), " module score")) +
  theme_linedraw() +
  theme_als_project() +
  rotate_x_text(45) +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "none",
        axis.ticks.x = element_blank(),
        strip.text = element_blank())

p1 + p2 + 
  plot_layout(ncol = 1) &
  theme(panel.spacing = unit(0, "pt"),
        plot.margin = margin(t = 0, b =))
save_figure(last_plot(),
            filename = paste0(plots_dir, "wgcna_module", i, "_expression_patch.pdf"),
            height = 2, width = 1.5)

for (i in seq_along(mois)){
  p <- ggplot(data = scores,
              aes(x = group,
                  y = !!sym(paste0(mois[i], "_UCell_kNN")))) + 
    geom_violin(aes(fill = group),
                linewidth = 0.25,
                show.legend = F) + 
    stat_summary(data = pb,
                 fun = mean,
                 geom = "crossbar",
                 linewidth = 0.1) +
    # stat_summary(data = pb,
    #              fun.data = mean_se,
    #              geom = "errorbar",
    #              linewidth = 0.2,
    #              width = 0.6) +
    geom_quasirandom(data = pb,
                     aes(color = group),
                     shape = 16,
                     size = 1,
                     alpha = 0.6,
                     show.legend = F) + 
    facet_grid(region ~ tissue) +
    geom_pwc(data = pb, 
             method = "tukey_hsd",
             hide.ns = T,
             label = "p.signif",
             label.size = 5 / .pt,
             tip.length = 0,
             vjust = 0.5,
             step.increase = 0.05) +
    scale_fill_manual(values = c("#D6D2CF", "#79D073", "#E373FF")) + 
    scale_color_manual(values = c("#514E4C", "#065500", "#660080")) +
    scale_y_log10() +
    labs(y = "Module score") + 
    ggtitle(paste0("Module ", i, " expression")) +
    theme_linedraw() + 
    theme_als_project(title_size = 7) +
    rotate_x_text(45) +
    theme(axis.title.x = element_blank(),
          legend.title = element_blank(),
          legend.position = "none",
          axis.ticks.x = element_blank(),
          panel.spacing = unit(0, "cm"),
          strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
          plot.margin = margin(0, 0, 0, 0),
          plot.title = element_text(margin = margin(b = 1, "cm")))
  save_figure(p,
              filename = paste0(plots_dir, "wgcna_module", i, "_expression.pdf"),
              height = 2, width = 1.5)
}

