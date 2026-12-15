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

# Draft scatterpie figure -- one mcx section, one sc section. Not wired up
# to save anything yet, per explicit request -- just the code to look at
# interactively. Same example sections as figure3_spatial_overview.R
# (JSB146-7 for mcx, AN72-4 for sc), for consistency with that figure.

label_type <- "microglia_subtypes"  # fewer, coarser cell types -- ~13-14 categories
# is already a lot of pie slices to read; the
# microglia_subtypes label set would make this
# illegible (same reasoning as c2l_downstream_
# analysis.R's choice, and matching the ~13-
# category scale gatelabNW/als_immune_public's
# own scatterpie script used)

# Load 04's full CNS Seurat object (same BPCells pattern as
# figure3_spatial_overview.R) ------------------------------------------------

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

# make_scatterpie <- function(tissue, section) {
# 
#   message(paste0(tissue, ": ", section))
# 
#   s <- subset(visium_obj, code == section)
# 
#   # 07c's per-combo metadata -- prop_q05_<celltype> columns are already
#   # normalized composition (fraction of that spot's estimated cells),
#   # the right shape for pie slices. Joined explicitly by barcode, not
#   # cbind()'d -- same reasoning as c2l_downstream_analysis.R's own fix:
#   # nothing should be trusted to stay in matching row order across two
#   # independently-read tables.
#   if (tissue == "mcx") { 
#     c2l <- mcx_c2l
#   }
#   
#   if (tissue == "sc") {
#     c2l <- sc_c2l
#   }
#   
#   c2l <- c2l %>%
#     rownames_to_column("barcode") %>%
#     dplyr::select(barcode, starts_with("prop_q05_"))
# 
#   s_meta <- s@meta.data %>%
#     rownames_to_column("barcode") %>%
#     inner_join(c2l, by = "barcode")
#   message(paste0(nrow(s_meta), " of ", ncol(s), " ", section, " spots matched to C2L predictions"))
# 
#   rownames(s_meta) <- s_meta$barcode
# 
#   coords <- as.matrix(GetTissueCoordinates(s, image = str_replace_all(section, "-", ".")))[,c(1,2)]
#   colnames(coords) <- c("coord_y", "coord_x")
#   class(coords) <- "numeric"
# 
#   # plotSpatialScatterpie() matches x/y positionally, not by rowname --
#   # force props into coords' own row order explicitly rather than
#   # trusting s_meta/coords to already agree.
#   props <- s_meta[rownames(coords), ] %>%
#     dplyr::select(starts_with("prop_q05_"))
#   colnames(props) <- str_remove_all(colnames(props), "prop_q05_")
# 
#   # Defensive -- SPOTlight expects every spot to have a valid (nonzero)
#   # pie; matches gatelabNW/als_immune_public's own scatterpie script.
#   props$None <- ifelse(rowSums(props) == 0, 1, 0)
# 
#   plotSpatialScatterpie(
#     x = coords,
#     y = props,
#     cell_types = colnames(props),
#     img = FALSE,
#     pie_scale = 0.4   # unverified starting point -- tune against the
#                        # actual rendered plot; gatelabNW's own script
#                        # used 0.215 at a different spot density/figure size
#   ) +
#     scale_fill_manual(values = DiscretePalette_scCustomize(length(colnames(props)),
#                                                             "polychrome")) +
#     scale_y_reverse() +
#     # ggtitle(paste0(section, " (", tissue, ") -- Cell2Location composition")) +
#     theme_void() + 
#     theme_als_project() + 
#     umap_theme
# }
# 
# sections <- c(mcx = "JSB146-7", sc = "AN72-4")
# 
# p_mcx <- make_scatterpie("mcx", sections["mcx"])
# p_sc <- make_scatterpie("sc", sections["sc"])
# 
# p_mcx
# p_sc

# Unified cell-type palette for MCX + SC spatial deconvolution plots
# Unified cell-type palette for MCX + SC (spatial C2L + snRNA UMAP)
celltype_cols <- c(
  # Excitatory neurons
  `L2-3 EN` = "#BDD9EF",
  `L4 EN` = "#7DAFDB",
  `L5 IT EN` = "#3D80C2",
  `L5 ET EN` = "#2A5A9C",
  `L5-6 NP EN` = "#6A63AE",
  `L6 IT EN` = "#2E8AA6",
  `L6 CT EN` = "#6BB8C8",
  `L6b EN` = "#1F4D5E",
  `EN` = "#4C8FCB",
  `MN` = "#2B337A",
  `SN` = "#5FA3A8",
  # Inhibitory neurons
  `PVALB IN` = "#1F6B5C",
  `SST IN` = "#4F9A5E",
  `VIP IN` = "#9BBF4C",
  `LAMP5 IN` = "#CFE3A8",
  `CXCL14 IN` = "#A69B2E",
  `NPY IN` = "#4E6B2A",
  `RELN IN` = "#9FD0BE",
  `COL15A1 IN` = "#5FA79A",
  `IN` = "#5E9E6C",
  # Glia
  `Astrocyte` = "#E8D27A",
  `Ependymal` = "#9C7A1E",
  `Oligodendrocyte` = "#C8C8C8",
  `OPC` = "#8F8A84",
  `Schwann cell` = "#5E5A57",
  # Vascular / stromal
  `Endothelial cell` = "#8A6688",
  `Pericyte` = "#A98CB4",
  `Smooth muscle cell` = "#5C3F5E",
  `Meninges` = "#B48A5E",
  # Myeloid
  `Microglia` = "#E07A2E",
  `Macrophage` = "#8E3B2E",
  `Monocyte` = "#F6B88A",
  `Proliferating myeloid cell` = "#C8503A",
  # Lymphoid
  `T-cell` = "#D95F99",
  `B-cell` = "#9E3D6E",
  `NK cell` = "#F08DBA"
)

# scale_color_manual(values = celltype_cols)  # or scale_fill_manual

# Use the same named vector for both plots; ggplot only shows levels present:
# scale_color_manual(values = celltype_cols)  # or scale_fill_manual

s <- AddMetaData(visium_obj, rbind(mcx_c2l %>% dplyr::select("dominant_cell_type_q05"),
                                   sc_c2l %>% dplyr::select("dominant_cell_type_q05")))

# big patchwork to help me pick good sections
br_samples <- s@meta.data %>% 
  filter(tissue == "mcx") %>% 
  pull(code) %>% 
  unique()
br_n <- length(br_samples)
sc_samples <- s@meta.data %>% 
  filter(tissue == "sc") %>% 
  pull(code) %>% 
  unique()
sc_n <- length(sc_samples) 4

br_p <- SpatialDimPlot(s,
                       images = str_replace_all(br_samples, "-", "."),
                       group.by = "dominant_cell_type_q05",
                       image.alpha = 0,
                       ncol = 4,
                       pt.size = 3.5) &
  scale_fill_manual(values = celltype_cols) &
  plot_layout(guides = "collect") &
  # ggtitle(NULL) & 
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))
ggsave(filename = paste0(plots_dir, "c2l_brain_big.png"),
       br_p,
       units = "in", dpi = 600,
       height = 15, width = 20)

sc_p <- SpatialDimPlot(s,
                       images = str_replace_all(sc_samples, "-", "."),
                       group.by = "dominant_cell_type_q05",
                       image.alpha = 0,
                       ncol = 4,
                       pt.size = 3.5) &
  scale_fill_manual(values = celltype_cols) &
  plot_layout(guides = "collect") &
  # ggtitle(NULL) & 
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))
ggsave(filename = paste0(plots_dir, "c2l_sc_big.png"),
       sc_p,
       units = "in", dpi = 600,
       height = 15, width = 20)


SpatialDimPlot(s,
               images = c("JSB146.1", "JSB164.4"),
               group.by = "dominant_cell_type_q05",
               image.alpha = 0,
               ncol = 1,
               pt.size = 5) &
  scale_fill_manual(values = celltype_cols) &
  plot_layout(guides = "collect") &
  ggtitle(NULL) & 
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0))
save_figure(last_plot(),
            filename = paste0(plots_dir, "c2l_predictions2.pdf"),
            height = 8, width = 4)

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
  group_by(compartment, group, celltype) %>% 
  summarize(prop_q05 = median(prop_q05)) %>% 
  ungroup() %>%
  # group_by(celltype) %>%
  # mutate(prop_q05 = scale(prop_q05)[,1]) %>%
  ggplot(aes(y = group,
             x = celltype)) + 
  facet_wrap(. ~ compartment, 
             ncol = 1,
             strip.position = "right") + 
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
        plot.margin = margin(0, 0, 0, 0),
        plot.title = element_text(margin = margin(b = 1, "cm")),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
save_figure(last_plot(),
            filename = paste0(plots_dir, "microglia_subtypes_c2l_heatmap.pdf"),
            height = 2.8, width = 2.3)
