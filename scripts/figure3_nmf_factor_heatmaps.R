library(paletteer)
library(ggplot2)
library(tidyverse)
library(ComplexHeatmap)

setwd("/projects/b1169/boles/als_cns_visium")

in_dir0 <- "results/08_nmf/microglia_subtypes/"

plots_dir <- "figures/figure3/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

runs <- c("mcx_whole", "sc_whole")
ks <- c(15, 18)
titles <- c("MCX", "SC")

p_list <- list()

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
