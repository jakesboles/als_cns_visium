suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(SPOTlight)
  library(scCustomize)
  library(patchwork)
  library(ggbeeswarm)
  library(ggpubr)
  library(paletteer)
})

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

in_dir <- "results/08_nmf/"

plots_dir <- "figures/figure3/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

# Draft scatterpie figure (unused draft)

label_type <- "microglia_subtypes"
tissue_target <- "sc"

if (tissue_target == "mcx") { 
  k <- 15
}

if (tissue_target == "sc") { 
  k <- 18
}

# Load 04's Visium object

visium_meta <- readRDS("data/04_spot_annotation/metadata.rds")
visium_counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
visium_counts <- visium_counts[, rownames(visium_meta)]
visium_images <- readRDS("data/04_spot_annotation/images.rds")

visium_obj <- CreateSeuratObject(counts = visium_counts, meta.data = visium_meta, assay = "Spatial")
visium_obj@images <- visium_images

obj <- subset(visium_obj,
              tissue == tissue_target)

# Get NMF location factors

loadings <- read.csv(paste0(in_dir, label_type, "/", tissue_target, "_whole/n_fact", k, "_location_factors.csv"),
                     row.names = 1, check.names = FALSE)

obj <- AddMetaData(obj, loadings)

# sample_target <- "JSB146-1"
sample_target <- "JSB164-4"

df <- obj@meta.data

p_list <- list()

factors <- colnames(loadings)

for (i in seq_along(factors)){
  
  n <- factors[i] %>% 
    str_remove_all("fact_")
  
  p_list[[i]] <- df %>% 
    filter(code == sample_target & 
             region %in% c("GM", "WM")) %>%
    ggplot(aes(x = pxl_col_in_fullres,
               y = -pxl_row_in_fullres)) +
    ggrastr::rasterize(
    geom_point(aes(color = log1p(!!sym(factors[i]))),
               shape = 16,
               size = 0.3),
    dpi = 1600) + 
    scale_color_paletteer_c("grDevices::PurpOr", direction = -1) +
    # ggtitle(paste0("mvA", n)) +
    theme_void() + 
    theme_als_project(title_size = 6) +
    umap_theme + 
    theme(axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          legend.title = element_blank(),
          legend.text = element_blank(),
          legend.ticks = element_blank())
  # save_figure(p_list[[i]],
  #             filename = paste0("figures/figure3/nmf_factor_spatial_mcx", n, ".pdf"),
  #             height = 1.2, width = 1.5)
  
}

# MCX plots
design <- "
AABBCCDDEEFFGGHH
AABBCCDDEEFFGGHH
#IIJJKKLLMMNNOO#
#IIJJKKLLMMNNOO#
"

p <- wrap_plots(p_list,
           design = design,
           guides = "collect")
save_figure(p,
            filename = "figures/figure3/nmf_factor_spatial_plot_mcx.pdf",
            height = 4, width = 12)

# SC plots
p <- wrap_plots(p_list,
                nrow = 2,
                guides = "collect")
save_figure(p,
            filename = "figures/figure3/nmf_factor_spatial_plot_sc.pdf",
            height = 4, width = 12)

