library(tidyverse)
library(ggplot2)
library(ggrepel)

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

plots_dir <- "figures/figure3/"

importances <- read.csv("results/09_misty/09d_aggregate/importances_aggregated.csv")

# Renaming vector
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
  "L5 6 NP EN" = "L5-6 NP EN",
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

df <- importances %>% 
  filter(model == "struct" & 
           region != "all" & 
           view == "juxta.comp") %>% 
  mutate(predictor = str_remove_all(Predictor, "cp_|cj_")) %>%
  mutate(predictor = str_replace_all(predictor, "_", " ") %>% 
           str_replace_all(labs))

# Bar charts of MistyR importances ----
df %>% 
  filter(Target == "Microglia4") %>% 
  mutate(group = paste0(tissue, "-", region)) %>%
  mutate(group2 = paste0(group, "-", predictor)) %>%
  # slice_max(order_by = Importance,
  #           n = 10,
  #           by = group) %>% 
  filter(Importance > 0) %>%
  arrange(desc(Importance)) %>% 
  mutate(group2 = fct_inorder(group2),
         group = factor(group,
                        levels = c("mcx-GM", "mcx-WM", "sc-GM", "sc-WM"),
                        labels = c("MCX GM", "MCX WM", "SC GM", "SC WM"))) %>% 
  ggplot(aes(x = Importance,
             y = group2)) + 
  geom_col(aes(fill = predictor),
           show.legend = F) + 
  facet_wrap(. ~ group,
             scales = "free",
             nrow = 1) + 
  scale_fill_manual(values = celltype_cols) +
  scale_y_discrete(limits = rev,
                   labels = \(x) str_split_i(x, "-", i = 3)) +
  scale_x_continuous(expand = c(0, 0)) +
  ggtitle("Regional predictive importance in the juxtaview neighborhood for LGALS1+ MG") +
  labs(x = "Mean standardized importance") +
  theme_linedraw() + 
  theme_als_project(base_size = 6,
                    title_size = 7) + 
  theme(plot.title = element_text(margin = margin(b = 1)),
        axis.title.y = element_blank(),
        strip.text = element_text(margin = margin(1, 2, 1, 2)),
        axis.ticks.y = element_blank())
save_figure(last_plot(),
            filename = paste0(plots_dir, "misty_importance_bars.pdf"),
            height = 1.4, width = 4)

# XY plot of importances in each region ----
xy_plot_df <- df %>% 
  filter(Target == "Microglia4") %>% 
  dplyr::select(c(tissue, region, predictor, Importance)) %>% 
  pivot_wider(names_from = "region",
              values_from = "Importance") %>% 
  mutate(tissue = factor(tissue, 
                         levels = c("mcx", "sc"),
                         labels = c("MCX", "SC")))
  
xy_plot_labs <- xy_plot_df %>% 
  filter(GM > 0 | WM > 0)

xy_plot_df %>% 
  ggplot(aes(x = WM,
             y = GM)) + 
  geom_hline(yintercept = 0, colour = "grey60",
             linetype = "dashed",
             linewidth = 0.5) +
  geom_vline(xintercept = 0, colour = "grey60",
             linetype = "dashed",
             linewidth = 0.5) +
  geom_point(aes(color = predictor),
             show.legend = F) + 
  ggrepel::geom_label_repel(data = xy_plot_labs,
                            aes(color = predictor,
                                label = predictor),
                            show.legend = F,
                            size = 4 / .pt,
                            fontface = "bold",
                            label.padding = unit(0.1, "lines")) +
  
  scale_color_manual(values = celltype_cols) +
  ggtitle("Mean standardized importance for LGALS1+ MG predictors") +
  facet_wrap(. ~ tissue,
             nrow = 1) +
  theme_linedraw() + 
  theme_als_project(base_size = 6,
                    title_size = 7) + 
  theme(strip.text = element_text(margin = margin(1, 2, 1, 2)),
        plot.title = element_text(margin = margin(b = 1)))
save_figure(last_plot(),
            filename = paste0(plots_dir, "misty_importance_corr.pdf"),
            height = 1.6, width = 3)

# heatmap of importances split by tissue/region ----

lims <- range(df$Importance[df$Target == "Microglia4"], na.rm = TRUE)   # e.g. c(-1, 5)

df %>% 
  filter(Target == "Microglia4") %>%
  mutate(predictor = factor(predictor,
                            levels = names(celltype_cols))) %>%
  ggplot(aes(y = region,
             x = predictor)) + 
  facet_wrap(. ~ tissue,
             ncol = 1,
             strip.position = "right",
             labeller = labeller(tissue = function(X) str_to_upper(X))) + 
  geom_tile(aes(fill = Importance),
            color = "black") + 
  scale_fill_gradientn(
    colours = c("#1B6F78", "#E6E2DA", "#E9A63F", "#8C4F00"),
    values  = scales::rescale(scales::pseudo_log_trans(sigma = 0.5)$transform(
      c(lims[1], 0, 1, lims[2]))),
    limits  = lims,
    trans   = scales::pseudo_log_trans(sigma = 0.5),
    breaks  = c(-0.5, 0, 0.5, 1, 2, 4),
    na.value = "white"
  ) +
  scale_y_discrete(expand = c(0, 0),
                   limits = rev) + 
  scale_x_discrete(expand = c(0, 0)) +
  labs(fill = "Mean\nstandardized\nimportance") +
  ggtitle("Predictive importance of cells\nin the juxtaview for LGALS1+ MG") +
  theme_minimal() + 
  theme_als_project(title_size = 7,
                    base_size = 6) + 
  rotate_x_text(90) + 
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.text = element_text(margin = margin(1, 2, 1, 2)),
        legend.box.spacing = unit(0.01, "lines"),
        plot.title = element_text(margin = margin(b = 0.1, "cm")),
        panel.spacing = unit(0, "lines"),
        axis.text.y = element_text(margin = margin(r = 1)),
        axis.text.x = element_text(size = 5))
save_figure(last_plot(),
            filename = paste0(plots_dir, "misty_importance_heatmap_juxtaview.pdf"),
            height = 1.3, width = 3.75)  

# Plot of ligands on remaining variance  ----------------------------------

df <- importances %>% 
  filter(model == "struct_ligres" & 
           str_detect(Predictor, "lx_") & 
           region != "all" & 
           Target == "Microglia4") %>%
  mutate(predictor = str_remove_all(Predictor, "lx_"))

df %>% 
  mutate(group = paste0(tissue, "-", region)) %>%
  mutate(group2 = paste0(group, "-", predictor)) %>%
  slice_max(order_by = Importance,
            n = 10,
            by = group) %>%
  filter(Importance > 0) %>%
  arrange(desc(Importance)) %>% 
  mutate(group2 = fct_inorder(group2),
         group = factor(group,
                        levels = c("mcx-GM", "mcx-WM", "sc-GM", "sc-WM"),
                        labels = c("MCX GM", "MCX WM", "SC GM", "SC WM"))) %>% 
  ggplot(aes(x = Importance,
             y = group2)) + 
  geom_col() + 
  facet_wrap(. ~ group,
             scales = "free",
             nrow = 2) + 
  # scale_fill_manual(values = celltype_cols) +
  scale_y_discrete(limits = rev,
                   labels = \(x) str_split_i(x, "-", i = 3)) +
  scale_x_continuous(breaks = ~ unique(round(pretty(.))),
                     expand = c(0, 0)) +  
  ggtitle("Regional predictive importance in the paraview neighborhood for LGALS1+ MG") +
  labs(x = "Mean standardized importance") +
  theme_linedraw() + 
  theme_als_project(base_size = 6,
                    title_size = 7) + 
  theme(plot.title = element_text(margin = margin(b = 1)),
        axis.title.y = element_blank(),
        strip.text = element_text(margin = margin(1, 2, 1, 2)),
        axis.ticks.y = element_blank())
save_figure(last_plot(),
            filename = paste0("figures/supp7/misty_ligands_importance_bars.pdf"),
            height = 2.3, width = 2.1)
