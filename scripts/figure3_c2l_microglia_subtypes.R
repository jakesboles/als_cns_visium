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

plots_dir <- "figures/figure3/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

# Draft scatterpie figure (unused draft)

label_type <- "microglia_subtypes"

# Load 04's Visium object

visium_meta <- readRDS("data/04_spot_annotation/metadata.rds")
visium_counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
visium_counts <- visium_counts[, rownames(visium_meta)]
visium_images <- readRDS("data/04_spot_annotation/images.rds")

visium_obj <- CreateSeuratObject(counts = visium_counts, meta.data = visium_meta, assay = "Spatial")
visium_obj@images <- visium_images

# Per-section scatterpie ------------------------------------------------------

mcx_c2l <- read.csv(paste0("results/07_c2l/mcx_", label_type, "/c2l_spot_metadata.csv"),
                    row.names = 1)
sc_c2l <- read.csv(paste0("results/07_c2l/sc_", label_type, "/c2l_spot_metadata.csv"),
                   row.names = 1)

s <- AddMetaData(visium_obj, rbind(mcx_c2l %>% dplyr::select(matches("Microglia")) %>%
                                     dplyr::select(starts_with("q05")),
                                   sc_c2l %>% dplyr::select(matches("Microglia")) %>%
                                     dplyr::select(starts_with("q05"))))

# Analyze microglia prediction akin to WGCNA's module scores --------------

mcx_tab <- mcx_c2l %>% 
  dplyr::select(matches("Microglia")) %>%
  dplyr::select(starts_with("q05")) %>%
  rownames_to_column("barcode")

sc_tab <- sc_c2l %>% 
  dplyr::select(matches("Microglia")) %>%
  dplyr::select(starts_with("q05")) %>%  
  rownames_to_column("barcode")

tab <- rbind(mcx_tab,
             sc_tab)

df <- visium_meta %>% 
  rownames_to_column("barcode") %>% 
  left_join(tab,
            by = "barcode") %>% 
  filter(region %in% c("WM", "GM")) %>% 
  pivot_longer(contains("Microglia"),
               names_to = "celltype",
               values_to = "prop_q05") %>% 
  mutate(celltype = case_when(str_detect(celltype, "Microglia1") ~ "CST3+",
                              str_detect(celltype, "Microglia2") ~ "HSPA1A+",
                              str_detect(celltype, "Microglia3") ~ "TNFRSF14+",
                              str_detect(celltype, "Microglia4") ~ "LGALS1+",
                              str_detect(celltype, "Microglia5") ~ "NR4A2+")) %>% 
  mutate(compartment = paste0(tissue, "_", region) %>% 
           factor(levels = c("mcx_GM", "mcx_WM", "sc_GM", "sc_WM"),
                  labels = c("MCX GM", "MCX WM", "SC GM", "SC WM")),
         group = factor(group,
                        levels = c("Control", "sALS", "C9orf72"),
                        labels = c("Control", "sALS", "C9orf72-ALS")))

meds <- df %>% 
  group_by(code, compartment, group, celltype) %>% 
  summarize(prop_q05 = median(prop_q05))

ggplot(data = df,
       aes(x = group,
           y = prop_q05)) + 
  geom_violin(aes(fill = group),
              linewidth = 0.25,
              show.legend = F) + 
  stat_summary(data = meds,
               fun = mean,
               geom = "crossbar",
               linewidth = 0.1) +
  # stat_summary(data = pb,
  #              fun.data = mean_se,
  #              geom = "errorbar",
  #              linewidth = 0.2,
  #              width = 0.6) +
  geom_quasirandom(data = meds,
                   aes(color = group),
                   shape = 16,
                   size = 1,
                   alpha = 0.6,
                   show.legend = F) + 
  facet_grid(celltype ~ compartment,
             scales = "free_y") +
  geom_pwc(data = meds, 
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
  labs(y = "Proportion (q05)") + 
  ggtitle("Predicted per-spot microglial abundance") +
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
save_figure(last_plot(),
            filename = paste0(plots_dir, "microglia_subtypes_c2l_dots.pdf"),
            height = 3, width = 2.3)


df %>% 
  group_by(tissue, region, group, celltype) %>% 
  summarize(prop_q05 = median(prop_q05)) %>% 
  ungroup() %>%
  mutate(tissue = factor(tissue, 
                         levels = c("mcx", "sc"),
                         labels = c("MCX", "SC"))) %>%
  # group_by(celltype) %>%
  # mutate(prop_q05 = scale(prop_q05)[,1]) %>%
  ggplot(aes(y = group,
             x = celltype)) + 
  # facet_wrap(. ~ compartment, 
  #            ncol = 1,
  #            strip.position = "right") + 
  facet_grid(tissue ~ region) +
  geom_tile(aes(fill = prop_q05),
            color = "gray60") + 
  scale_y_discrete(expand = c(0, 0),
                   limits = rev) +
  scale_x_discrete(expand = c(0, 0)) +
  # scale_fill_gradient2() +
  scale_fill_paletteer_c("grDevices::ag_Sunset", direction=-1) + 
  # labs(fill = "Z-scored\nproportion\n(q05)") +
  labs(fill = "Median\nq05") +
  ggtitle("Predicted per-spot MG subtype abundance") +
  theme_minimal() + 
  theme_als_project(title_size = 7) + 
  rotate_x_text(30) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks = element_blank(),
        panel.spacing = unit(0, "cm"),
        strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
        legend.box.spacing = unit(0.01, "cm"),
        legend.spacing.y = unit(0.01, "cm"),
        legend.text = element_text(margin = margin(l = 1)),
        plot.margin = margin(0, 0, 0, 0),
        plot.title = element_text(margin = margin(b = 1, "cm")),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
save_figure(last_plot(),
            filename = paste0(plots_dir, "microglia_subtypes_c2l_heatmap.pdf"),
            height = 1.25, width = 2.75)

# Spatial plot of LGALS1 MGs ----------------------------------------------

# large patchwork to help pick sections
br_samples <- s@meta.data %>% 
  filter(tissue == "mcx") %>% 
  pull(code) %>% 
  unique()
br_n <- length(br_samples)
sc_samples <- s@meta.data %>% 
  filter(tissue == "sc") %>% 
  pull(code) %>% 
  unique()
sc_n <- length(sc_samples)

br_p <- SpatialFeaturePlot(s,
                       images = str_replace_all(br_samples, "-", "."),
                       features = "q05_Microglia4",
                       image.alpha = 0,
                       ncol = 4,
                       pt.size = 3.5) &
  # scale_fill_manual(values = celltype_cols) &
  # plot_layout(guides = "collect") &
  # ggtitle(NULL) & 
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))
ggsave(filename = paste0(plots_dir, "c2l_mg4_q05_brain_big.png"),
       br_p,
       units = "in", dpi = 600,
       height = 15, width = 20)

sc_p <- SpatialFeaturePlot(s,
                       images = str_replace_all(sc_samples, "-", "."),
                       features = "q05_Microglia4",
                       image.alpha = 0,
                       ncol = 4,
                       pt.size = 3.5) &
  # scale_fill_manual(values = celltype_cols) &
  # plot_layout(guides = "collect") &
  # ggtitle(NULL) & 
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))
ggsave(filename = paste0(plots_dir, "c2l_mg4_q05_sc_big.png"),
       sc_p,
       units = "in", dpi = 600,
       height = 15, width = 20)

SpatialFeaturePlot(s,
                   images = c("JSB147.1", "AN72.1"),
                   features = "q05_Microglia4",
                   image.alpha = 0,
                   pt.size = 3,
                   ncol = 2) & 
  scale_fill_paletteer_c(palette = "grDevices::YlOrRd", direction = -1,
                         limits = c(0, 1.2))
