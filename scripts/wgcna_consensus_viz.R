library(tidyverse)
library(ggplot2)
library(Seurat)
library(scCustomize)
library(paletteer)
library(BPCells)
library(ggbeeswarm)
library(ggpubr)

setwd("/projects/b1169/boles/als_cns_visium")

results_dir <- "results/wgcna_consensus/"
data_dir <- "data/wgcna_consensus/"

filter <- "_2pct" # change to _2pct if wanting to use data from the WGCNA using genes expressed in >2% of spots rather than default 5%

scores <- read.csv(paste0(results_dir, "module_scores_ucell", filter, ".csv"))

scores <- scores %>%
  mutate(group = factor(group,
                        levels = c("Control", "sALS", "C9orf72"),
                        labels = c("Control", "sALS", "C9orf72-ALS")),
         compartment = paste0(tissue, "_", region),
         compartment = factor(compartment,
                              levels = sort(unique(compartment)),
                              labels = sort(unique(compartment)) %>% str_replace_all("_", " ") %>% str_to_upper()))

# One row per donor per compartment
pb <- scores %>%
  group_by(sample, group, compartment) %>%
  mutate(across(where(is.numeric), median)) %>%
  distinct(sample, compartment, .keep_all = T)

modules <- read.csv(paste0(results_dir, "modules", filter, ".csv"))

mois <- setdiff(unique(modules$color), "grey") # change to a specific subset once real module colors are known

for (i in seq_along(mois)){

# kME bar chart
modules %>%
  filter(color == mois[i]) %>%
  arrange(desc(!!sym(paste0("kME_", mois[i])))) %>%
  mutate(gene_name = fct_inorder(gene_name)) %>%
  slice_head(n = 30) %>%
  ggplot(aes(x = !!sym(paste0("kME_", mois[i])),
             y = gene_name)) +
  geom_col(color = "black",
           fill = mois[i]) +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "kME") +
  theme_linedraw(base_size = 12) +
  theme(axis.title.y = element_blank(),
        legend.title = element_blank(),
        legend.position = "none",
        strip.text = element_text(face = "bold", color = "black"),
        strip.background = element_rect(fill = "gray", color = "black"))
ggsave(filename = paste0(results_dir, mois[i], "_kme_bars", filter, ".png"),
       units = "in", dpi = 600,
       height = 6, width = 2.5)

# Spot-level module score violin
scores %>%
  ggplot(aes(x = group,
             y = !!sym(paste0(mois[i], "_UCell_kNN")))) +
  geom_violin(aes(fill = group)) +
  facet_wrap(. ~ compartment,
             nrow = 1) +
  scale_fill_manual(values = c("#b8b0a8", "#0CAA00", "#CC00FF")) +
  labs(y = paste0(str_to_title(mois[i]), " module score")) +
  theme_linedraw(base_size = 12) +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
        strip.text = element_text(face = "bold", color = "black"),
        strip.background = element_rect(fill = "gray", color = "black"))
ggsave(filename = paste0(results_dir, mois[i], "_expression_spot", filter, ".png"),
       units = "in", dpi = 600,
       height = 3, width = 7)

# fit <- lmer(green_UCell_kNN ~ group * compartment + (1|sample),
#           data = pb)
#
# joint_tests(fit)

# Pseudobulk module score plot with pairwise comparisons
pb %>%
  ggplot(aes(x = group,
             y = !!sym(paste0(mois[i], "_UCell_kNN")))) +
  geom_quasirandom(aes(fill = group),
                   shape = 21,
                   size = 4,
                   alpha = 0.7) +
  stat_summary(fun = mean,
               geom = "crossbar") +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               linewidth = 1.2,
               width = 0.6) +
  facet_wrap(. ~ compartment,
             nrow = 1) +
  geom_pwc(method = "tukey_hsd",
           hide.ns = T,
           label = "p.signif",
           # label.size = 5 / .pt,
           tip.length = 0,
           vjust = 0.5,
           step.increase = 0.05) +
  scale_fill_manual(values = c("#b8b0a8", "#0CAA00", "#CC00FF")) +
  labs(y = paste0(str_to_title(mois[i]), " module score")) +
  theme_linedraw(base_size = 12) +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
        strip.text = element_text(face = "bold", color = "black"),
        strip.background = element_rect(fill = "gray", color = "black"))
ggsave(filename = paste0(results_dir, mois[i], "_expression_pseudobulk", filter, ".png"),
       units = "in", dpi = 600,
       height = 3, width = 7)
}

# Reconstruct the Seurat object consensus WGCNA was run on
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

obj <- AddMetaData(obj,
                   scores)

# Spatial feature plot of one example module's score
example_images <- c("JSB146.4", "AN72.8", "AN67.7", "AN72.4")

example_module <- "yellow"

SpatialFeaturePlot(obj,
                   images = example_images,
                   features = paste0(example_module, "_UCell_kNN"),
                   # colors_use = viridis_inferno_light_high,
                   image.alpha = 0,
                   pt.size = 3,
                   ncol = 2)
ggsave(filename = paste0(results_dir, "yellow_spatial_expression.png"),
       units = "in", dpi = 600,
       height = 8, width = 8)
