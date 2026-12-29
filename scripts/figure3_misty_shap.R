library(tidyverse)
library(ggplot2)
library(ggrastr)
library(ggrepel)

setwd("/projects/b1169/boles/als_cns_visium")

plots_dir <- "figures/figure3/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

TARGET <- "Microglia4"
sections <- read_csv("data/09_misty/09a_setup/sections.csv", show_col_types = FALSE)
shap_sum <- read_csv(paste0("results/09_misty/09e_shap/", TARGET, "/shap_summary.csv"), show_col_types = FALSE)

# names(readRDS(sections$file[1]))  # check: the region vector may not be called "region"
raw_cor <- map_dfr(seq_len(nrow(sections)), function(i) {
  v <- readRDS(sections$file[i])
  X <- bind_cols(v$views$comp_juxta, v$views$comp_para, v$views$lig_para_res)
  map_dfr(c("all", "GM", "WM"), function(r) {
    keep <- if (r == "all") v$region %in% c("GM", "WM") else v$region == r
    y <- v$views$comp[[TARGET]][keep]
    stopifnot(length(y) == sum(keep))
    Xr <- X[keep, , drop = FALSE]
    Xr <- Xr[, apply(Xr, 2, sd) > 0, drop = FALSE]
    tibble(tissue = sections$tissue[i], code = sections$code[i], region = r,
           predictor = colnames(Xr),
           raw_rho = as.numeric(cor(Xr, y, method = "spearman")))
  })
})

raw_sum <- raw_cor %>%
  group_by(tissue, region, predictor) %>%
  summarize(median_raw_rho = median(raw_rho), .groups = "drop") %>% 
  dplyr::rename("Predictor" = "predictor")


# Structural predictors only ----------------------------------------------
# check names(shap_sum) and adjust the join/column names if they differ
df <- shap_sum %>%
  filter(model == "struct" & 
           region != "all") %>%
  inner_join(raw_sum, by = c("tissue", "region", "Predictor"))

# Renaming vector for plots
labs <- c(
  "Oligodendrocyte" = "Oligo.",
  "Microglia1" = "CST3+",
  "Microglia2" = "HSPA1A+",
  "Microglia3" = "TNFRSF14+",
  "Microglia4" = "LGALS1+",
  "Microglia5" = "NR4A2+",
  "Endothelial cell" = "Endo.",
  "Pericyte" = "Peri.",
  "Macrophage" = "Mac.",
  "Proliferating myeloid cell" = "Prolif. mye.",
  "Astrocyte" = "Astro.",
  "NK cell" = "NK",
  "T cell" = "T",
  "L2 3 EN" = "L2/3 EN",
  "L5 6 NP EN" = "L5/6 NP EN",
  "Smooth muscle cell" = "SMC",
  "Meninges" = "Men.",
  "Ependymal" = "Epend.",
  "B cell" = "B",
  "Monocyte" = "Mono.",
  "Schwann cell" = "Schwann"
)

# Color type vector
celltype_cols <- c(
  # Excitatory neurons
  `L2/3 EN` = "#BDD9EF",
  `L4 EN` = "#7DAFDB",
  `L5 IT EN` = "#3D80C2",
  `L5 ET EN` = "#2A5A9C",
  `L5/6 NP EN` = "#6A63AE",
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
  `Astro.` = "#E8D27A",
  `Epend.` = "#9C7A1E",
  `Oligo.` = "#C8C8C8",
  `OPC` = "#8F8A84",
  `Schwann` = "#5E5A57",
  # Vascular / stromal
  `Endo.` = "#8A6688",
  `Peri.` = "#A98CB4",
  `SMC` = "#5C3F5E",
  `Men.` = "#B48A5E",
  # Myeloid
  `LGALS1+` = "#E07A2E",
  `TNFRSF14+` = "#E07A2E",
  `CST3+` = "#E07A2E",
  `NR4A2+` = "#E07A2E",
  `HSPA1A+` = "#E07A2E",
  `Mac.` = "#8E3B2E",
  `Mono.` = "#F6B88A",
  `Prolif. mye.` = "#C8503A",
  # Lymphoid
  `T` = "#D95F99",
  `B` = "#9E3D6E",
  `NK` = "#F08DBA"
)

volcano_df <- df %>%
  filter(region != "all" & 
           view == "para.comp") %>%
  mutate(predictor = str_replace_all(predictor, "_", " ") %>% 
           str_replace_all(labs),
         median_mean_abs_shap = median_mean_abs_shap * 1000)

volcano_labs <- volcano_df %>%
  mutate(rank = abs(median_raw_rho)) %>%
  slice_max(order_by = rank,
            n = 7,
            by = c(tissue, region))

# volcano plots of rho vs |SHAP|
volcano_df %>% 
  ggplot(aes(x = median_raw_rho,
             y = median_mean_abs_shap)) + 
  geom_vline(xintercept = 0,
             color = "gray60",
             linewidth = 0.5,
             linetype = "dashed") +
  facet_grid(tissue ~ region,
             labeller = labeller(tissue = function(X) str_to_upper(X))) + 
  geom_point(aes(color = predictor),
             show.legend = F,
             size = 0.5) + 
  ggrepel::geom_text_repel(data = volcano_labs,
                            aes(label = predictor,
                                color = predictor),
                            size = 5 / .pt,
                           show.legend = F,
                           seed = 42,                    # reproducible layout
                           # force = 5,
                           # force_pull = 0.5,
                           max.overlaps = Inf,            # never drop a label
                           box.padding = 0.6,             # space around label
                           point.padding = 0.4,           # space around the point it's labeling
                           min.segment.length = 0.5,        # always draw the leader line
                           # THIS is the part that avoids all points, not just labeled ones:
                           max.time = 5,
                           max.iter = 100000,
                           fontface = "bold") +
  scale_color_manual(values = celltype_cols) +
  scale_x_continuous(breaks = c(-.5, 0, .5)) +
  labs(y = "Median averaged |SHAP| (1e3)",
       x = "Median rho between predictor in paraview and LGALS1+ MG") +
  ggtitle("Paraview predictor directionality vs importance") +
  theme_linedraw() + 
  theme_als_project(title_size = 7) + 
  theme(plot.title = element_text(margin = margin(b = 0.1, "cm")),
        strip.text = element_text(margin = margin(1, 2, 1, 2)),
        panel.spacing = unit(0.1, "lines"))
save_figure(last_plot(),
            filename = paste0(plots_dir, "misty_shap_volcanoes.pdf"),
            height = 2, width = 3)

# multivolcano comparing regions
df %>% 
  filter(region != "all" & 
           !str_detect(Predictor, "lx_") & 
           view == "para.comp") %>% 
  mutate(predictor = str_replace_all(predictor, "_", " ") %>% 
           str_replace_all(labs)) %>%
  dplyr::select(c(tissue, predictor, median_rho, region, view)) %>%
  pivot_wider(names_from = "region",
              values_from = "median_rho") %>%
  ggplot(aes(x = WM, y = GM)) + 
  # geom_abline(linetype = "dashed", colour = "grey60") +
  geom_hline(yintercept = 0, 
             color = "grey60",
             linewidth = 0.5,
             linetype = "dashed") +
  geom_vline(xintercept = 0, 
             color = "grey60",
             linewidth = 0.5,
             linetype = "dashed") +
  geom_point(aes(color = predictor),
             show.legend = F) +
  ggrepel::geom_text_repel(aes(label = predictor, 
                               color = predictor), 
                           size = 5 / .pt, 
                           max.overlaps = 30,
                           show.legend = F,
                           fontface = "bold",
                           max.time = 5,
                           max.iter = 100000,
                           seed = 42) +
  scale_color_manual(values = celltype_cols) +
  scale_x_continuous(limits = c(-1, 1)) + 
  scale_y_continuous(limits = c(-1, 1)) +
  ggtitle("Median rho between predictor in paraview & signed SHAP") +
  facet_wrap(. ~ tissue,
             nrow = 1,
             labeller = labeller(tissue = function(X) str_to_upper(X))) +
  theme_linedraw() + 
  theme_als_project(title_size = 7) + 
  theme(plot.title = element_text(margin = margin(b = 0.1, "cm")),
        strip.text = element_text(margin = margin(1, 2, 1, 2)),
        panel.spacing = unit(0.1, "lines"))
save_figure(last_plot(),
            filename = paste0(plots_dir, "misty_shap_regional_multivolcano.pdf"),
            height = 2.5, width = 3.65)

# Ligand predictors -------------------------------------------------------
df <- shap_sum %>%
  filter(model == "struct_ligres" & 
           region != "all" & 
           view == "para.ligres") %>%
  inner_join(raw_sum, by = c("tissue", "region", "Predictor"))

df %>%
  mutate(median_mean_abs_shap = median_mean_abs_shap * 1000) %>%
  ggplot(aes(x = median_raw_rho,
             y = median_mean_abs_shap)) + 
  geom_vline(xintercept = 0,
             color = "gray60",
             linewidth = 0.5,
             linetype = "dashed") +
  facet_grid(tissue ~ region,
             labeller = labeller(tissue = function(X) str_to_upper(X))) + 
  geom_point(size = 0.5) + 
  # ggrepel::geom_text_repel(data = volcano_labs,
  #                          aes(label = predictor,
  #                              color = predictor),
  #                          size = 5 / .pt,
  #                          show.legend = F,
  #                          seed = 42,                    # reproducible layout
  #                          # force = 5,
  #                          # force_pull = 0.5,
  #                          max.overlaps = Inf,            # never drop a label
  #                          box.padding = 0.6,             # space around label
  #                          point.padding = 0.4,           # space around the point it's labeling
  #                          min.segment.length = 0.5,        # always draw the leader line
  #                          # THIS is the part that avoids all points, not just labeled ones:
  #                          max.time = 5,
  #                          max.iter = 100000,
  #                          fontface = "bold") +
  # scale_color_manual(values = celltype_cols) +
  scale_x_continuous(breaks = c(-.1, 0, .1)) +
  labs(y = "Median averaged |SHAP| (1e-3)",
       x = "Median rho between predictor in paraview and LGALS1+ MG") +
  ggtitle("Paraview predictor directionality vs importance") +
  theme_linedraw() + 
  theme_als_project(title_size = 7) + 
  theme(plot.title = element_text(margin = margin(b = 0.1, "cm")),
        strip.text = element_text(margin = margin(1, 2, 1, 2)),
        panel.spacing = unit(0.1, "lines"))
save_figure(last_plot(),
            filename = paste0("figures/supp7/misty_ligands_shap_regional_multivolcano.pdf"),
            height = 2.3, width = 2.1)
