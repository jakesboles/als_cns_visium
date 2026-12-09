suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(scCustomize)
  library(patchwork)
  library(BPCells)
  library(ggrastr)
})

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

visium_meta <- readRDS("data/04_spot_annotation/metadata.rds")
visium_counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
visium_counts <- visium_counts[, rownames(visium_meta)]
visium_images <- readRDS("data/04_spot_annotation/images.rds")

visium_obj <- CreateSeuratObject(counts = visium_counts, meta.data = visium_meta, assay = "Spatial")
visium_obj@images <- visium_images

# Spatial plot by compartment ---------------------------------------------

plots_dir <- "figures/figure3/"
dir.create(plots_dir,
           showWarnings = F,
           recursive = T)

visium_meta %>%
  str()

cols <- c(
  `Gray matter`             = "#B5652E",  # terracotta
  `White matter`             = "#93BDE6",  # light blue (kept)
  Meninges       = "#E6DCC8",
  `Nerve bundle` = "#A8A29A"
)

mcx_cols <- c(
  `Gray matter`             = "#8A4A22",  # teracotta
  `White matter`             = "#5E87B0",  # medium blue
  Meninges       = "#E6DCC8",  # pale sand
  `Nerve bundle` = "#A8A29A"   # warm mid-gray
)

sc_cols <- c(
  `Gray matter`             = "#DE9C6C",  # teracotta
  `White matter`             = "#B3D1EE",  # medium blue
  Meninges       = "#E6DCC8",  # pale sand
  `Nerve bundle` = "#A8A29A"   # warm mid-gray
)

visium_region_plot <- function(id){
  p <- visium_meta %>% 
    filter(code == id) %>% 
    mutate(region = case_when(region == "WM" ~ "White matter",
                              region == "GM" ~ "Gray matter",
                              TRUE ~ region)) %>%
    mutate(region = factor(region,
                           levels = c("Gray matter", "White matter", "Meninges", "Nerve bundle"))) %>%
    ggplot(aes(x = array_col,
               y = array_row)) + 
    rasterize(
      geom_point(aes(color = region),
                 size = 0.1),
      dpi = 1200
    ) + 
    scale_color_manual(values = cols) +
    guides(color = guide_legend(ncol = 1, # ncol = 1 for MFs
                                override.aes = list(size = 2))) + 
    theme_void() + 
    theme_als_project() +
    umap_theme +
    theme(axis.text = element_blank(),
          axis.title.y = element_blank(),
          axis.title.x = element_blank(),
          legend.title = element_blank(),
          legend.box.spacing = unit(0.01, "cm"),
          legend.text = element_text(margin = margin(r = 0.1, unit = "cm")))
  
  return(p)
}

sc_plot <- visium_region_plot("AN72-4")
mcx_plot <- visium_region_plot("JSB146-7")

full_plot <- mcx_plot + sc_plot + 
  plot_layout(ncol = 1,
              guides = "collect") & 
  theme(legend.position = "bottom")

save_figure(full_plot,
            paste0(plots_dir, "compartment_spatial_plot.pdf"),
            height = 7, width = 5)
# Deliberately large to resize the panels in Illustrator. 
# Text size will remain the same but the plots will shrink by 4x at least

# QC plots akin to SC in supp 1 -------------------------------------------

plots_dir <- "figures/supp5/"
dir.create(plots_dir)

qc_theme <- theme(
  axis.text.x = element_blank(),
  axis.ticks.x = element_blank(),
  legend.title = element_blank(),
  axis.title.x = element_blank(),
  strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
  plot.margin = margin(0, 0, 0, 0),
  plot.title = element_text(margin = margin(b = 1, "cm")),
  legend.box.spacing = unit(0.05, "cm")
)

qc_plot <- function(var,
                    title,
                    ylab,
                    log = c(T, F)){
  
  p <- visium_meta %>% 
    mutate(group = factor(group,
                          levels = c("Control", "sALS", "C9orf72"),
                          labels = c("Control", "sALS", "C9orf72-ALS")),
           tissue = factor(tissue, 
                           levels = c("mcx", "sc"),
                           labels = c("MCX", "SC"))) %>%
    arrange(group) %>%
    mutate(sample = fct_inorder(sample)) %>%
    ggplot(aes(x = sample,
               y = {{var}})) + 
    ggrastr::rasterize(
      geom_violin(aes(fill = group),
                  linewidth = 0.25),
      dpi = 600) +
    facet_wrap(. ~ tissue,
               ncol = 1) + 
    scale_fill_manual(values = c("#b8b0a8", "#0CAA00", "#CC00FF")) + 
    labs(y = ylab) + 
    ggtitle(title) +
    theme_linedraw() + 
    theme_als_project(title_size = 7) +
    qc_theme
  
  if (isTRUE(log)) { 
    p <- p + scale_y_log10()
  }
  
  return(p)
  
}

p_umi <- qc_plot(nCount_Spatial,
        "Counts per spot",
        "# UMIs per spot",
        T)

p_feature <- qc_plot(nFeature_Spatial,
                     "Unique genes per spot",
                     "# genes per spot",
                     T)

p_mito <- qc_plot(percent_mito,
                  "Mitochondrial genes per spot",
                  "% mitochondrial\ngenes per spot",
                  F)

p_qc <- p_umi + p_feature + p_mito + 
  plot_layout(ncol = 3,
              guides = "collect") & 
  theme(legend.position = "bottom",
        legend.box.spacing = unit(0.1, "cm"))

save_figure(p_qc,
            filename = paste0(plots_dir, "spatial_qc.pdf"),
            height = 2.2, width = 4.7)
