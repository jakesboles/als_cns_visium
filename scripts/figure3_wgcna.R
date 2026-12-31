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

plots_dir <- "figures/supp6/"

mois <- c("brown", "green", "yellow", "blue")
moi_names <- c("ALS module 1", "ALS module 2", "ALS module 3", "ALS module 4")
# moi_colors <- c("#3B3B98", "#8C510A")
moi_colors <- mois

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
    ggtitle(paste0("ALS spatial module ", i)) +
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
              height = 2, width = 0.9)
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

# module_grad <-c("#1C1C1C", "#4D3A20", "#805C21", "#B77F1A", "#F0A500")

example_images <- c("JSB146.4", "AN72.8", "AN67.7", "AN72.4")

for (i in seq_along(mois)){
  
  p <- SpatialFeaturePlot(obj,
                          images = example_images,
                          features = paste0(mois[i], "_UCell_kNN"),
                          # colors_use = viridis_inferno_light_high,
                          image.alpha = 0,
                          pt.size = 5,
                          ncol = 2,
                          keep.scale = "all") +
    plot_layout(guides = "collect") &
    ggtitle(NULL) &
    guides(fill = guide_colorbar(direction = "vertical")) & 
    theme(legend.title = element_blank(),
          legend.text = element_blank(),
          legend.ticks = element_blank()) 
  save_figure(p,
              filename = paste0(plots_dir, "wgcna_module", i, "_spatial_feature.pdf"),
              height = 2, width = 3)
}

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
    facet_wrap(. ~ compartment, 
               nrow = 1) +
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
    ggtitle(paste0("Spatial module ", i, " expression")) +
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
              height = 2, width = 2.35)
}

# ORA results -------------------------------------------------------------

wrap_n <- c(20, 22, 23, 33)

for (i in seq_along(mois)){
  
  ora <- read.csv(paste0(in_dir, mois[i], "_ora.csv"))
  
  ora %>%
    filter(Count > 10 & p.adjust < 0.05 &
             str_detect(X, "GOBP|GOMF|GOCC")) %>%
    mutate(db = str_split_i(X, "_", i = 1) %>% 
             str_remove_all("GO"),
           path = str_remove_all(X, "GOBP_|GOMF_|GOCC_")) %>%
    mutate(path = paste0(str_replace_all(path, "_", " "), " (", db, ")")) %>%
    arrange(desc(FoldEnrichment)) %>%
    mutate(path = fct_inorder(path)) %>%
    slice_head(n = 6) %>% 
    ggplot(aes(y = path,
               x = FoldEnrichment)) +
    geom_col(aes(fill = Count),
             linewidth = 0.25,
             color = "black") + 
    scale_fill_gradientn(
      colours = c("#E6E6E6", mois[i])) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_discrete(labels = label_wrap(width = wrap_n[i]),
                     limits = rev)  +
    labs(x = "Fold enrichment",
         fill = "# genes\nshared") +
    ggtitle(paste0("Module ", i, " pathway enrichment")) +
    theme_linedraw() + 
    theme_als_project(title_size = 7) +
    theme(plot.margin = margin(0, 0, 0, 0),
          plot.title = element_text(margin = margin(b = 1, "cm")),
          legend.box.spacing = unit(0.05, "cm"),
          axis.title.y = element_blank(),
          axis.title.x = element_text(margin = margin(t = 0.025, unit = "cm")),
          axis.text.y = element_text(size = 5),
          axis.ticks.y = element_blank())
  save_figure(last_plot(),
              filename = paste0(plots_dir, "wgcna_module", i, "_ora.pdf"),
              height = 2, width = 2.6)
}
