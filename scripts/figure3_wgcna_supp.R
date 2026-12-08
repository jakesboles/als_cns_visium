suppressMessages({
  library(ggplot2)
  library(tidyverse)
  library(patchwork)
  library(hdWGCNA)
  library(Seurat)
})

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

data_dir <- "data/wgcna_consensus/"
plots_dir <- "figures/supp5/"
dir.create(plots_dir, recursive = T, showWarnings = F)

wgcna_name <- "wgcna_consensus"

# Dendrogram + soft power -- redrawn from the saved hdWGCNA experiment ------

wgcna_experiment <- readRDS(paste0(data_dir, "wgcna_experiment.rds"))

dummy_mat <- matrix(0,
                    nrow = length(wgcna_experiment$wgcna_genes),
                    ncol = 3,
                    dimnames = list(wgcna_experiment$wgcna_genes,
                                    paste0("spot", 1:3)))

obj <- CreateSeuratObject(counts = dummy_mat)
obj@misc[[wgcna_name]] <- wgcna_experiment
obj <- SetActiveWGCNA(obj, wgcna_name)

# PlotDendrogram() draws with base graphics (WGCNA::plotDendroAndColors),
# not a ggplot object, so it has to be captured inside a pdf()/dev.off()
# device block rather than passed through save_figure().
pdf(file = paste0(plots_dir, "wgcna_dendrogram.pdf"),
    height = 4, width = 4, bg = "white")
PlotDendrogram(obj, main = "Consensus WGCNA dendrogram")
dev.off()

plot_list <- PlotSoftPowers(obj,
                            text_size = 5 / .pt,
                            point_size = 3)

compartment_labels <- c("MCX GM", "MCX WM", "SC GM", "SC WM")

p_list <- lapply(seq_along(compartment_labels), function(i){
  plot_list[[i]][[1]] +
    ggtitle(paste0("Soft power: ", compartment_labels[i])) +
    theme_als_project(title_size = 7) +
    theme(plot.title = element_text(hjust = 0.5))
})

p <- wrap_plots(p_list, nrow = 2)
save_figure(p,
           filename = paste0(plots_dir, "wgcna_soft_powers.pdf"),
           height = 3, width = 4.4)

# LMM significance heatmap ---------------------------------------------
# NOT USED
# wgcna_consensus_analysis.R saved the fitted lmer() models
# (lmer_stats.rds) but never saved module identity alongside them --
# cols[i]/color[i] there were derived from module_scores_ucell.csv's
# own column order and never persisted. Re-deriving that same order
# here from the same CSV (identical logic, same source file) recovers
# which list element is which module without refitting anything.

scores <- read.csv(paste0("results/wgcna_consensus/module_scores_ucell.csv"))
cols <- colnames(scores)[str_detect(colnames(scores), "UCell_kNN")]
modules_ordered <- str_remove_all(cols, "_UCell_kNN")

fit <- readRDS(paste0(data_dir, "lmer_fits.rds"))

if (length(fit) != length(modules_ordered)){
  stop("length(fit) (", length(fit), ") from lmer_stats.rds does not match ",
       "the number of UCell module score columns in module_scores_ucell.csv ",
       "(", length(modules_ordered), ") -- this script assumes the two line ",
       "up positionally (the order wgcna_consensus_analysis.R built them in ",
       "originally). Check whether module_scores_ucell.csv has changed since ",
       "lmer_stats.rds was last saved.")
}

# jt <- list()
sig_df <- matrix(nrow = length(fit),
                 ncol = 4)

for (i in seq_along(fit)){
  jt <- joint_tests(fit[[i]])
  
  sig_df[i, 1] <- modules_ordered[i]
  sig_df[i, c(2:4)] <- jt$p.value
}

sig_df <- sig_df %>% 
  as.data.frame()
colnames(sig_df) <- c("module", "group", "compartment", "group:compartment")


plot_df <- sig_df %>% 
  pivot_longer(!module, 
               names_to = "model.term",
               values_to = "p.value") %>%
  mutate(p.value = as.numeric(p.value)) %>%
  mutate(p.value = p.adjust(p.value)) %>% 
  mutate(sig = case_when(p.value < 0.001 ~ "***",
                         p.value < 0.01 ~ "**",
                         p.value < 0.05 ~ "*",
                         .default = "ns"),
         model.term = factor(model.term,
                             levels = c("group", "compartment", "group:compartment"),
                             labels = c("Group", "Compartment", "Group x Compartment")))

# Order modules by strongest signal, most significant at top -- this is
# the part meant to visually justify focusing on blue/turquoise.
module_order <- plot_df %>%
  group_by(module) %>%
  summarise(min_p = min(p.value)) %>%
  arrange(min_p) %>%
  pull(module)

label_colors <- setNames(rep("black", length(module_order)), module_order)
# label_colors[mois] <- moi_colors

plot_df %>%
  group_by(model.term) %>%
  mutate(scaled = scale(p.value)[1]) %>% 
mutate(module = factor(module, levels = module_order)) %>%
  ggplot(aes(y = model.term, x = module)) +
  geom_tile(aes(fill = -log10(p.value)), color = "black") +
  geom_text(aes(label = sig)) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "-log10(padj)") +
  theme_minimal() +
  theme_als_project() +
  rotate_x_text(90) +
  theme(axis.ticks = element_blank())
