library(tidyverse)
library(ggrepel)
library(scCustomize)
library(ComplexUpset)
library(ggplot2)
library(reshape2)
library(paletteer)
library(ggbeeswarm)
library(ggrastr)
library(scales)

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

plots_dir0 <- "figures/"

results_dir <- "results/deseq2_by_compartment"

# Stacked bars of DEGs by region ------------------------------------------

plots_dir <- paste0(plots_dir0, "figure3/")
dir.create(plots_dir,
           showWarnings = F,
           recursive = T)

get_degs <- function(df,
                     pval_cutoff,
                     logfc_cutoff){
  genes <- df %>% 
    filter(padj < pval_cutoff & 
             abs(log2FoldChange) > logfc_cutoff) %>% 
    pull(X)
  
  return(genes)
}

p_thresh <- 0.05
lfc_thresh <- log2(1.5)

degs <- list()

dirs <- list.dirs(results_dir,
                  full.names = T,
                  recursive = F)

region <- str_split_i(dirs, "/", i = 3)

df <- matrix(nrow = length(dirs),
              ncol = 5)

for (i in seq_along(dirs)){
  
  c9 <- read.csv(paste0(dirs[i], "/C9orf72_vs_Control.csv"))
  sals <- read.csv(paste0(dirs[i], "/sALS_vs_Control.csv"))
  
  c9_degs <- get_degs(c9,
                      pval_cutoff = p_thresh,
                      logfc_cutoff = lfc_thresh)
  sals_degs <- get_degs(sals,
                        pval_cutoff = p_thresh,
                        logfc_cutoff = lfc_thresh)
  
  shared <- intersect(sals_degs,
                      c9_degs)
  
  c9_only <- setdiff(c9_degs,
                     sals_degs)
  
  sals_only <- setdiff(sals_degs,
                       c9_degs)
  
  df[i, ] <- c(region[i], length(shared), length(c9_only), length(sals_only), length(union(sals_degs, c9_degs)))
  
}

df <- as.data.frame(df)
colnames(df) <- c("region", "shared", "c9_only", "sals_only", "total")

df <- df %>% 
  mutate(tissue = str_split_i(region, "_", i = 1),
         compartment = str_split_i(region, "_", i = 2))

df %>%
  pivot_longer(c(shared, c9_only, sals_only)) %>%
  mutate(total = as.numeric(total),
         value = as.numeric(value)) %>%
  arrange(desc(total)) %>% 
  mutate(region = fct_inorder(region)) %>%
  mutate(name = factor(name, 
                       levels = c("sals_only", "c9_only", "shared"),
                       labels = c("sALS", "C9orf72-ALS", "Shared"))) %>%
  ggplot(aes(x = region,
             y = value)) +
  ggrastr::rasterize(
    geom_bar(aes(fill = name),
             stat = "identity",
             linewidth = 0),
    dpi = 600) + 
  scale_fill_manual(values = c("#0CAA00", "#CC00FF", "darkslategrey")) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(
    labels = function(x) str_replace_all(x, "_", " ") %>% str_to_upper()
  ) +
  guides(fill = guide_legend(direction = "vertical",
                             override.aes = list(color = NA))) +
  ylab("# DEGs") + 
  labs(fill = "DEGs versus\ncontrol in:") +
  ggtitle("DEGs by compartment") +
  theme_linedraw() +
  theme_als_project(title_size = 7) + 
  rotate_x_text(90) + 
  theme(axis.title.x = element_blank(),
        legend.box.spacing = unit(0.01, "cm"),
        legend.text = element_text(margin = margin(r = 0.1, unit = "cm")),
        legend.title = element_text(margin = margin(b = 0.05, unit = "cm")),
        plot.margin = margin(0, 0, 0, 0))
save_figure(last_plot(),
            filename = paste0(plots_dir, "deseq2_bars_by_compartment.pdf"),
            height = 1.75, width = 2.2)

# Fold-change scatter between any two DESeq2 comparisons --------------------
# Modeled on als_cns_scrnaseq/r_scripts/deseq_viz2.R's plot_fc_scatter() --
# a function rather than a fixed block, so any two (compartment, contrast)
# comparisons can be plotted against each other without editing the body
# each time. Uses the same raw (non-LFC-shrunk) results CSVs and "X" gene
# column as the bar chart above, and the same p_thresh/lfc_thresh already
# defined up top, so "DEG" means the same thing in every plot this script
# makes. Only genes significant in at least one of the two comparisons are
# plotted (same as the sibling repo's version), not the whole transcriptome
# background.
#
# Departure from the sibling repo's version: the top label_n genes (by
# distance from the origin -- see below) are labeled directly on the plot
# via ggrepel, colored to match their sig_group so a labeled gene's color
# still says which comparison(s) it's significant in.

plots_dir <- paste0(plots_dir0, "supp5/")
dir.create(plots_dir,
           showWarnings = F,
           recursive = T)

plot_fc_scatter <- function(compartment_1, contrast_1, compartment_2, contrast_2,
                            label_1 = paste(compartment_1, contrast_1),
                            label_2 = paste(compartment_2, contrast_2),
                            label_n = 20){

  path_1 <- paste0(results_dir, "/", compartment_1, "/", contrast_1, ".csv")
  path_2 <- paste0(results_dir, "/", compartment_2, "/", contrast_2, ".csv")

  missing <- c(path_1, path_2)[!file.exists(c(path_1, path_2))]
  if (length(missing) > 0){
    stop(paste0("Missing DESeq2 results file(s): ",
                paste(missing, collapse = ", ")))
  }

  res_1 <- read.csv(path_1) %>%
    dplyr::select(X, log2FoldChange, padj)
  res_2 <- read.csv(path_2) %>%
    dplyr::select(X, log2FoldChange, padj)

  df <- inner_join(res_1, res_2, by = "X", suffix = c("_1", "_2"))

  df <- df %>%
    mutate(sig_1 = !is.na(padj_1) & padj_1 < p_thresh & abs(log2FoldChange_1) > lfc_thresh,
           sig_2 = !is.na(padj_2) & padj_2 < p_thresh & abs(log2FoldChange_2) > lfc_thresh,
           sig_group = case_when(
             sig_1 & sig_2 ~ "Both",
             sig_1 & !sig_2 ~ label_1,
             !sig_1 & sig_2 ~ label_2,
             TRUE ~ "Neither"
           )) %>%
    filter(sig_group != "Neither")

  # Ranked by Euclidean distance from the origin, not by either axis alone
  # -- that rewards a gene for being an outlier on EITHER comparison (or
  # both), rather than always favoring whichever comparison happens to have
  # larger fold changes overall.
  label_df <- df %>%
    # filter(sig_group == "Both") %>%
    mutate(dist = sqrt(log2FoldChange_1^2 + log2FoldChange_2^2)) %>%
    group_by(sig_group) %>%
    slice_max(dist, n = label_n) %>%
    ungroup()

  ggplot(df, aes(x = log2FoldChange_1, y = log2FoldChange_2, color = sig_group)) +
    ggrastr::rasterize(
      geom_point(size = 0.5),
      dpi = 1600) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_label_repel(data = label_df,
                    aes(label = X, color = sig_group),
                    size = 4/.pt, show.legend = F, max.overlaps = Inf) +
    labs(x = paste0("log2FC (", label_1, ")"),
        y = paste0("log2FC (", label_2, ")"),
        color = "Significant in") +
    theme_linedraw() +
    theme_als_project(title_size = 7) +
    theme(axis.text = element_text(color = "black"),
          legend.box.spacing = unit(0.05, "cm"),
          legend.title = element_text(margin = margin(b = 0.05, unit = "cm")),
          plot.title = element_text(margin = margin(b = 1, "cm")))
}

p <- plot_fc_scatter("mcx_wm", "sALS_vs_Control", "mcx_wm", "C9orf72_vs_Control",
                     label_1 = "sALS", label_2 = "C9orf72-ALS",
                     label_n = 10) + 
  scale_color_manual(values = c("darkslategray", "#CC00FF", "#0CAA00")) + 
  ggtitle("MCX WM DEGs in ALS")
save_figure(p,
            filename = paste0(plots_dir, "multivolcano_mcx_wm_sals_vs_c9als.pdf"),
            width = 3.5, height = 3)

p <- plot_fc_scatter("mcx_wm", "sALS_vs_Control", "mcx_gm", "sALS_vs_Control",
                label_1 = "White matter", label_2 = "Gray matter",
                label_n = 10) + 
  scale_color_manual(values = c("darkslategray", "#B5652E", "#5E87B0")) + 
  ggtitle("MCX DEGs in sALS vs controls")
save_figure(p,
            filename = paste0(plots_dir, "multivolcano_mcx_wm_vs_gm_sals.pdf"),
            width = 3.5, height = 3)

p <- plot_fc_scatter("mcx_wm", "C9orf72_vs_Control", "sc_wm", "C9orf72_vs_Control",
                label_1 = "Motor cortex", label_2 = "Spinal cord",
                label_n = 10) + 
  scale_color_manual(values = c("darkslategray", "#0073C2", "#EFC000")) + 
  ggtitle("WM DEGs in C9orf72 vs controls")
save_figure(p,
            filename = paste0(plots_dir, "multivolcano_mcx_wm_vs_sc_wm_c9als.pdf"),
            width = 3.5, height = 3)

# Upset plot of DEGs across all 8 sets ---------------------------------------
# 4 compartments (mcx GM, mcx WM, sc GM, sc WM) x 2 contrasts (sALS vs
# Control, C9orf72 vs Control) = 8 DEG sets, all pairwise/higher-order
# overlaps shown. Ported from als_cns_scrnaseq/r_scripts/deseq_viz2.R's
# ComplexUpset-based microglia upset plot (file_paths -> missing-file check
# -> per-set DEG lists -> intersect_df membership matrix -> upset() with a
# custom intersection_matrix/theme), generalized from that script's 4 sets
# (2 tissues x 2 groups) to this project's 8 (2 tissues x 2 anatomical
# compartments x 2 groups).
#
# The sibling script's version also colors specific "shared" intersections
# (a highlight_group fill + matching upset_query() calls on the matrix) --
# deliberately dropped here rather than mechanically extended, since that
# logic was a fully-specified AND/NOT condition across exactly 2 tissues x
# 2 groups (4 sets), and there's no single obvious way to generalize it to
# 4 compartments x 2 groups (8 sets): a literal extension (e.g. requiring
# significance in all 4 compartments for one contrast) is a much stricter
# condition than the original 2-tissue version and would likely highlight
# almost nothing. Everything else about the sibling script's structure and
# styling (labeller, matrix geom, theme) is kept as close to the original
# as possible.

file_paths <- c(
  sALS_mcx_gm = paste0(results_dir, "/mcx_gm/sALS_vs_Control.csv"),
  `C9-ALS_mcx_gm` = paste0(results_dir, "/mcx_gm/C9orf72_vs_Control.csv"),
  sALS_mcx_wm = paste0(results_dir, "/mcx_wm/sALS_vs_Control.csv"),
  `C9-ALS_mcx_wm` = paste0(results_dir, "/mcx_wm/C9orf72_vs_Control.csv"),
  sALS_sc_gm = paste0(results_dir, "/sc_gm/sALS_vs_Control.csv"),
  `C9-ALS_sc_gm` = paste0(results_dir, "/sc_gm/C9orf72_vs_Control.csv"),
  sALS_sc_wm = paste0(results_dir, "/sc_wm/sALS_vs_Control.csv"),
  `C9-ALS_sc_wm` = paste0(results_dir, "/sc_wm/C9orf72_vs_Control.csv")
)

missing <- file_paths[!file.exists(file_paths)]
if (length(missing) > 0){
  stop(paste0("Missing DESeq2 results file(s): ",
              paste(missing, collapse = ", "),
              " -- check whether deseq2_by_compartment.R's abundance filter ",
              "skipped this compartment."))
}

list_names <- names(file_paths)

list <- lapply(file_paths, read.csv)
names(list) <- list_names

# Same DEG definition (p_thresh/lfc_thresh, defined at the top of this
# script) as the bar chart and fold-change scatter above, not the sibling
# script's own hardcoded 0.05/log2(1.5) -- this script already
# parameterizes both, so every plot it makes should stay in sync if either
# threshold ever changes.
for (i in seq_along(list)){
  list[[i]] <- list[[i]] %>%
    filter(padj < p_thresh &
             abs(log2FoldChange) > lfc_thresh) %>%
    pull(X)
}

genes <- unique(list_c(list))

intersect_df <- data.frame(gene = genes)
for (i in seq_along(list)){

  col <- list_names[i]

  intersect_df <- intersect_df %>%
    mutate(x = if_else(gene %in% list[[i]], T, F)) %>%
    dplyr::rename(!!sym(col) := "x")
}

pdf(file = paste0(plots_dir, "regional_degs_upset.pdf"),
    height = 1.75, width = 2.5)

upset(intersect_df, list_names,
      set_sizes = F,
      min_size = 15,
      keep_empty_groups = F,
      stripes = "white",
      wrap = T,
      encode_sets = F,
      height_ratio = 0.9,
     labeller = ggplot2::as_labeller(c(
       "sALS_mcx_gm" = "sALS MCX GM",
       "C9-ALS_mcx_gm" = "C9orf72-ALS MCX GM",
       "sALS_mcx_wm" = "sALS MCX WM",
       "C9-ALS_mcx_wm" = "C9orf72-ALS MCX WM",
       "sALS_sc_gm" = "sALS SC GM",
       "C9-ALS_sc_gm" = "C9orf72-ALS SC GM",
       "sALS_sc_wm" = "sALS SC WM",
       "C9-ALS_sc_wm" = "C9orf72-ALS SC WM"
     )),
     matrix = (intersection_matrix(
       geom = geom_point(shape = 19, size = 1),
       segment = geom_segment(linewidth = 0.5),
       outline_color = list(active = "white", inactive = "white")
     )),
     base_annotations = list(
       'Intersection size' = intersection_size(text = list(size = 0),
                                               width = 0.75) +
         scale_y_continuous(expand = c(0, 0)) +
         ylab("# DEGs")
     ),
     queries = list(
       upset_query(intersect = c("C9-ALS_mcx_wm", "sALS_mcx_wm"),
                   color = "#93BDE6", fill = "#93BDE6"),
                   # only_components = "intersections_matrix"),
       upset_query(intersect = c("C9-ALS_mcx_gm", "sALS_mcx_gm"),
                   color = "#B5652E", fill = "#B5652E"),
                   # only_components = "intersections_matrix"),
       upset_query(intersect = c("C9-ALS_mcx_wm", "C9-ALS_sc_wm"),
                   color = "#93BDE6", fill = "#93BDE6")
                   # only_components = "intersections_matrix")
       # upset_query(intersect = c("sALS_mcx_wm", "sALS_sc_wm"),
                   # color = "#93BDE6", fill = "#93BDE6"),
       # upset_query(intersect = c("sALS_mcx_wm", "sALS_sc_wm", "C9-ALS_mcx_wm"),
                   # color = "#93BDE6", fill = "#93BDE6")
       # upset_query(intersect = c("sALS_mcx_wm", "sALS_mcx_gm", "C9-ALS_mcx_wm", "C9-ALS_mcx_gm"),
                   # color = "#0073C2", fill = "#0073C2")
     ),
     theme = upset_modify_themes(
       list(
         'Intersection size' = theme_linedraw() + theme_als_project() +
           theme(panel.border = element_rect(color = "black", fill = "transparent"),
                 axis.title.x = element_blank(),
                 axis.text.x = element_blank(),
                 axis.ticks.x = element_blank(),
                 panel.grid = element_blank(),
                 plot.margin = margin(t = 0, r = 0, b = 1, l = 0, unit = "pt")),
         'intersections_matrix' = theme_als_project() +
           theme(axis.text = element_text(color = "black"),
                 axis.title.x = element_blank(),
                 axis.title.y = element_blank(),
                 panel.border = element_rect(color = "black", fill = "transparent"),
                 plot.margin = margin(t = 1, r = 0, b = 0, l = 0, unit = "pt"))
       )
     )
) +
  ggtitle("Regional DEG overlap") +
  theme_als_project(title_size = 7) + 
  theme(plot.title = element_text(margin = margin(b = -0.5)),
        plot.margin = margin(0, 0, 0, 0))
dev.off()

# GSEA plots --------------------------------------------------------------

# Brings in deseq2_gsea.R's output (results/deseq2_by_compartment/<compartment>/
# <contrast>_GSEA.csv) in both tissues and both groups.
# GSEA()'s own default pvalueCutoff already restricts what deseq2_gsea.R
# saved to nominally significant pathways, so no additional significance
# filtering is applied here beyond picking the top N per comparison.
# "top_n" pathways are taken per comparison, then the union of those
# across all 4 comparisons is plotted so the same pathway's behavior can
# be compared across tissue/group even if it wasn't top-ranked in every
# comparison.

gsea_files <- expand.grid(compartment = c("mcx_gm", "mcx_wm", "sc_gm", "sc_wm"),
                          contrast = c("sALS_vs_Control", "C9orf72_vs_Control"),
                          stringsAsFactors = F) %>%
  mutate(path = paste0(results_dir, "/", compartment, "/", contrast,
                       "_GSEA.csv"),
         group = if_else(contrast == "sALS_vs_Control", "sALS", "C9orf72-ALS"))

missing <- gsea_files$path[!file.exists(gsea_files$path)]
if (length(missing) > 0){
  stop(paste0("Missing GSEA results file(s) for ", celltype, ": ",
              paste(missing, collapse = ", "),
              " -- check whether deseq2_gsea.R has been run for this ",
              "cell type/tissue/contrast."))
}

gsea_all <- gsea_files %>%
  mutate(data = map(path, read.csv)) %>%
  unnest(data)

top_pathways <- gsea_all %>%
  filter(compartment != "sc_gm" & 
           setSize > 50 &
           str_detect(X, "REACTOME")) %>%
  group_by(compartment, contrast) %>%
  slice_max(NES, n = 5) %>%
  ungroup() %>%
  pull(ID) %>%
  unique()

plot_df <- gsea_all %>%
  filter(ID %in% top_pathways)

pathway_order <- plot_df %>%
  group_by(ID) %>%
  summarize(mean_abs_nes = mean(abs(NES))) %>%
  arrange(mean_abs_nes) %>%
  pull(ID)

plot_df <- plot_df %>%
  mutate(ID = factor(ID, levels = pathway_order))

# plot_df %>% 
#   mutate(compartment = factor(compartment,
#                               levels = c("mcx_wm", "mcx_gm", "sc_wm", "sc_gm"),
#                               labels = c("MCX WM", "MCX GM", "SC WM", "SC GM"))) %>%
#   ggplot(aes(x = NES, y = ID)) +
#   geom_segment(aes(xend = 0, yend = ID)) +
#   geom_quasirandom(aes(color = compartment, shape = group), size = 3) +
#   geom_vline(xintercept = 0, color = "grey50") +
#   labs(x = "Normalized enrichment score", y = NULL,
#        color = "Compartment", shape = "Group",
#        title = "Top upregulated pathways") +
#   scale_shape_manual(values = c(19, 15)) +
#   scale_color_manual(values = c("gold", "goldenrod3", "dodgerblue2", "midnightblue")) +
#   theme_linedraw(base_size = 12) +
#   theme(axis.text = element_text(color = "black"),
#         plot.title = element_text(hjust = 0.5))

plot_df %>% 
  mutate(compartment = factor(compartment,
                              levels = c("mcx_wm", "mcx_gm", "sc_wm", "sc_gm"),
                              labels = c("MCX\nWM", "MCX\nGM", "SC\nWM", "SC\nGM")),
         group = factor(group, levels = c("sALS", "C9orf72-ALS")),
         ID = str_remove_all(ID, "REACTOME_") %>% str_replace_all("_", " ")) %>% 
  ggplot(aes(x = group, y = ID, fill = NES)) + 
  geom_tile(color = "gray60") + 
  scale_fill_paletteer_c("grDevices::YlOrRd",
                         direction = -1) + 
  scale_y_discrete(expand = c(0, 0),
                   labels = label_wrap(width = 40)) +
  scale_x_discrete(expand = c(0, 0)) +
  facet_wrap(. ~ compartment,
             strip.position = "top",
             nrow = 1) +
  theme_minimal() + 
  rotate_x_text(90) +
  theme_als_project() + 
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 5),
        panel.spacing = unit(0, "cm"),
        strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
        legend.box.spacing = unit(0.01, "cm"),
        legend.spacing.y = unit(0.01, "cm"),
        plot.margin = margin(0, 0, 0, 0),
        plot.title = element_text(margin = margin(b = 1, "cm")),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
save_figure(last_plot(),
            filename = paste0(plots_dir, "de_ora_heatmap.pdf"),
            height = 3, width = 3.25)
