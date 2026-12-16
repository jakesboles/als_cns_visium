library(paletteer)
library(ggplot2)
library(tidyverse)
library(ComplexHeatmap)

setwd("/projects/b1169/boles/als_cns_visium")

in_dir0 <- "results/08_nmf/microglia_subtypes/"

plots_dir <- "figures/supp7/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

runs <- c("mcx_whole", "sc_whole")
ks <- c(15, 18)
titles <- c("MCX", "SC")

# Factor loadings vs cell type predictions --------------------------------

factor_orders <- list()

for (i in seq_along(runs)){
  
  dir <- list.dirs(paste0(in_dir0, runs[i]),
                   recursive = F)
  
  df <- read.csv(paste0(dir, "/cell_type_fractions_mean/n_fact", ks[i], ".csv"))
  
  head(df)
  
  if (runs[i] == "mcx_whole") {
  colnames(df) <- str_replace_all(colnames(df), "mean_cell_type_factorsfact_", "mA")
  }
  
  if (runs[i] == "sc_whole") { 
    colnames(df) <- str_replace_all(colnames(df), "mean_cell_type_factorsfact_", "sA")
  }
  
  df <- df %>% 
    mutate(X = case_when(str_detect(X, "Microglia1") ~ "CST3+ MG",
                         str_detect(X, "Microglia2") ~ "HSPA1A+ MG",
                         str_detect(X, "Microglia3") ~ "TNFRSF14+ MG",
                         str_detect(X, "Microglia4") ~ "LGALS1+ MG",
                         str_detect(X, "Microglia5") ~ "NR4A2+ MG",
                         .default = X) %>% 
             str_replace_all("Proliferating", "Prolif.")) %>%
    column_to_rownames("X") %>%
    as.matrix()
  
  # argmax for ordering heatmap
  # round 1: order factors by their dominant cell type's row position
  row_order <- order(apply(df, 1, which.max))
  df1 <- df[row_order, ]
  
  # round 2: now order cell types by their dominant factor, using the NEW row order
  col_order <- order(apply(df1, 2, which.max))
  df2 <- df1[, col_order]
  
  # round 3 (optional, often converges after 1-2 passes): re-check row order given new columns
  row_order2 <- order(apply(df2, 1, which.max))
  df_final <- df2[row_order2, ]
  
  factor_orders[[i]] <- colnames(df_final)
  
  p <- ComplexHeatmap::pheatmap(df_final, 
                                          cluster_cols = F, 
                                          cluster_rows = F,
                                          border_color = "gray60",
                                          color = paletteer_c("grDevices::Purple-Yellow", 30, -1),
                                          scale = "none",
                                          # main = "MCX NMF factors",
                                          fontsize = 6,
                                          heatmap_legend_param = list(
                                            title = "Loading",
                                            legend_height = unit(2, "cm"),         # Shorter vertical color bar
                                            grid_width = unit(2.5, "mm"),          # Thinner vertical color bar
                                            title_gp = gpar(fontsize = 6, fontface = "plain"), # Smaller title text
                                            labels_gp = gpar(fontsize = 6),         # Smaller tick label text
                                            direction = "horizontal",
                                            title_position = "lefttop",
                                            labels_rot = 90
                                          ),
                                          column_title = paste0(titles[i], " NMF factors"))
  
  pdf(file = paste0(plots_dir, "nmf_factor_heatmap_", runs[i], ".pdf"),
      height = 3.7, width = 2.4,
      bg = "white")
  
  draw(
    p,
    heatmap_legend_side = "bottom",
    column_title_gp = gpar(fontface = "plain")
  )
  
  dev.off()
  
}

# Factor expression in group x compartment --------------------------------

for (i in seq_along(runs)) {
  
  in_dir <- paste0(in_dir0, runs[i], "/")
  
  meta <- read.csv(paste0(in_dir, "base_spot_metadata.csv"), row.names = 1) %>%
    rownames_to_column("barcode")
  
  # check.names = FALSE: 08_nmf.py leaves factor columns as bare numeric-
  # looking strings (e.g. "1".."15") after stripping its own
  # "mean_nUMI_factors" prefix -- without this, read.csv() would silently
  # reprefix them to "X1".."X15".
  loadings <- read.csv(paste0(in_dir, "n_fact", ks[i], "_location_factors.csv"),
                       row.names = 1, check.names = FALSE) %>%
    rownames_to_column("barcode")
  
  factor_ids <- setdiff(colnames(loadings), "barcode")
  
  full <- inner_join(meta, loadings, by = "barcode")
  
  full <- full %>%
    mutate(group = factor(group, levels = c("Control", "sALS", "C9orf72"),
                          labels = c("Control", "sALS", "C9orf72-ALS")),
           region = factor(region, levels = sort(unique(region))))
  
  if (runs[i] == "mcx_whole") {
    colnames(full) <- str_replace_all(colnames(full), "fact_", "mA")
  }

  if (runs[i] == "sc_whole") {
    colnames(full) <- str_replace_all(colnames(full), "fact_", "sA")
  }
  
  full %>% 
    pivot_longer(matches("[ms]A[0-9]+"),
                 names_to = "factor",
                 values_to = "loading") %>%
    group_by(region, group, factor) %>% 
    summarize(loading = mean(loading)) %>% 
    ungroup() %>%
    mutate(factor = factor(factor,
                           levels = factor_orders[[i]])) %>%
    # group_by(celltype) %>%
    # mutate(prop_q05 = scale(prop_q05)[,1]) %>%
    ggplot(aes(y = group,
               x = factor)) + 
    facet_wrap(. ~ region, 
               ncol = 1,
               strip.position = "right") + 
    geom_tile(aes(fill = loading),
              color = "gray60") + 
    scale_y_discrete(expand = c(0, 0),
                     limits = rev) +
    scale_x_discrete(expand = c(0, 0)) +
    # scale_fill_gradient2() +
    scale_fill_paletteer_c("grDevices::Heat", direction=-1) + 
    # labs(fill = "Z-scored\nproportion\n(q05)") +
    labs(fill = "Mean location\nfactor") +
    ggtitle(paste0(titles[i], " NMF factors by group x compartment")) +
    theme_minimal() + 
    theme_als_project(title_size = 7) + 
    rotate_x_text(90) +
    theme(axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks = element_blank(),
          panel.spacing = unit(0, "cm"),
          strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
          legend.box.spacing = unit(0.01, "cm"),
          legend.spacing.y = unit(0.01, "cm"),
          legend.position = "bottom",
          legend.text = element_text(angle = 90, vjust = 0.5, hjust = 1),
          plot.margin = margin(0, 0, 0, 0),
          plot.title = element_text(margin = margin(b = 1, "cm")),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
  
  save_figure(last_plot(),
              filename = paste0(plots_dir, "nmf_factor_heatmap_by_region_", runs[i], ".pdf"),
      height = 1.6, width = 2)
  
}

colnames(full) %>% 
  str_detect("[ms]A[0-9]+")
