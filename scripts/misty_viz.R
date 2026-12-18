library(tidyverse)
library(ggplot2)
library(ggbeeswarm)
library(ggpubr)
library(rstatix)
library(ggrastr)
library(data.table)
library(tidytext)


setwd("/projects/b1169/boles/als_cns_visium")

in_dir <- "results/09_misty/09d_aggregate/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

# Delta R2 for model selection --------------------------------------------

rsq <- read.csv(paste0(in_dir, "delta_r2_nested.csv"))

head(rsq)

rsq_plotting_df <- rsq %>% 
  filter(region != "all") %>% 
  group_by(nested_model, tissue, group, code, region) %>% 
  summarize(delta_R2 = mean(delta_R2)) %>%
  mutate(nested_model = factor(nested_model,
                               levels = c("struct_path", "struct_lig", "struct_ligres"),
                               labels = c("+ PROGENy pathways", "+ L/R pairs", "+ L/R pairs (adjusted)")),
         tissue = factor(tissue,
                         levels = c("mcx", "sc"),
                         labels = c("MCX", "SC"))) %>%
  ungroup()
  

rsq_stats_from0 <- rsq_plotting_df %>%
  group_by(nested_model, tissue, region) %>%
  t_test(delta_R2 ~ 1, mu = 0) %>%          # Use wilcox_test(value ~ 1, mu = 0) for non-parametric
  adjust_pvalue(method = "holm") %>%     # Adjust across all groups
  add_significance("p.adj") %>%
  add_xy_position(x = "nested_model")


p <- rsq_plotting_df %>% 
  mutate(compartment = paste0(tissue, " ", region)) %>%
  ggplot(aes(y = nested_model,
             x = delta_R2)) + 
  geom_vline(xintercept = 0,
             color = "gray60",
             linetype = "solid") +
  ggrastr::rasterize(
  geom_quasirandom(aes(color = nested_model),
                   show.legend = F,
                   size = 0.1),
  dpi = 1600) + 
  # geom_text(data = rsq_stats_from0,
  #           aes(y = y.position,
  #               label = p.adj.signif,
  #               x = nested_model)) +
  facet_wrap(. ~ compartment,
             nrow = 1) +
  labs(x = "\u0394R\u00b2 from composition only model") +
  scale_x_continuous(breaks = c(0, 1, 2)) +
  scale_y_discrete(limits = rev) +
  ggtitle("Change in variance explained in LGALS1+ MG abundance\nby additional molecular features") +
  theme_linedraw() + 
  theme_als_project(title_size = 7) + 
  theme(axis.title.y = element_blank(),
        strip.text = element_text(margin = margin(t = 1, b = 1, l = 2, r = 2)),
        plot.title = element_text(margin = margin(b = 1)))
save_figure(p,
            filename = "figures/supp7/misty_model_deltaR2.pdf",
            height = 1, width = 3.5)

# rsq %>% 
#   filter(region != "all" & target == "Microglia4") %>%
#   group_by(nested_model, tissue, group, code, region) %>%
#   summarize(struct = mean(multi_R2_struct),
#             nested = mean(multi_R2_nested)) %>% 
#   pivot_longer(c(struct, nested),
#                names_to = "model",
#                values_to = "r2") %>%
#   mutate(model = if_else(model == "struct", 
#                          "struct",
#                          nested_model)) %>%
#   ungroup() %>% 
#   distinct(tissue, group, code, region, model,
#            .keep_all = T) %>%
#   mutate(model = factor(model,
#                                levels = c("struct", "struct_path", "struct_lig", "struct_ligres"),
#                         labels = c("Cell composition", "+ PROGENy pathways", "+ L/R pairs", "+ L/R pairs (adjusted)"))) %>%
#   ggplot(aes(x = model,
#              y = r2)) + 
#   facet_grid(tissue ~ region) +
#   # geom_hline(yintercept = 0,
#   #            color = "gray60",
#   #            linetype = "dashed") +
#   geom_quasirandom(aes(color = model),
#                    show.legend = F) + 
#   geom_pwc(method = "wilcox_test",
#            ref.group = "Cell composition") +
#   stat_summary(fun = mean,
#                geom = "crossbar",
#                color = "black") +
#   labs(y = "R\u00b2") +
#   ggtitle("Variance explained in LGALS1+ MG abundance") +
#   theme_linedraw() + 
#   theme_als_project(title_size = 7) + 
#   theme(axis.title.x = element_blank())

# Etc ---------------------------------------------------------------------

cell_target <- "Microglia4"

# imp <- read.csv(paste0(in_dir, "importances_aggregated.csv"))

imp <- fread(paste0(in_dir, "importances.csv.gz")) %>%
as_tibble() %>%
filter(model %in% c("struct", "struct_ligres"), region %in% c("GM", "WM"), view != "intra")

view_lab <- c(juxta.comp = "Cell types, direct neighbors",
              para.comp = "Cell types, wider neighborhood",
              para.ligres = "Ligands, composition-adjusted")

mg4_imp <- imp %>%
  filter(Target == cell_target, model == "struct_ligres", view != "intra") %>%
  mutate(prefix = str_extract(Predictor, "^(cj|cp|lx)(?=_)"),
         predictor = str_remove(Predictor, "^(cj|cp|lx)_"),
         view_label = view_lab[view])
table(mg4_imp$view_label)

# view weight in the meta-model, for the panel titles
vw <- read.csv(paste0(in_dir, "contributions_stats.csv")) %>%
  filter(target == cell_target, model == "struct_ligres", view %in% names(view_lab)) %>%
  dplyr::select(tissue, region, view, fraction)

plot_mg4 <- function(t, r, n = 10) {
  mg4_imp %>%
    filter(tissue == t, region == r) %>%
    left_join(vw, by = c("tissue", "region", "view")) %>%
    mutate(panel = paste0(view_label, " (view weight ", round(100 * fraction), "%)")) %>%
    group_by(panel) %>% slice_max(Importance, n = n) %>% ungroup() %>%
    mutate(lvl = factor(paste(panel, predictor, sep = "||"),
                        levels = paste(panel, predictor, sep = "||")[order(panel, Importance)])) %>%
    ggplot(aes(Importance, lvl)) + geom_col() +
    facet_wrap(~ panel, scales = "free", ncol = 1) +
    scale_y_discrete(labels = function(v) sub("^.*\\|\\|", "", v)) +
    labs(x = "Standardized importance within view (mean across donors)", y = NULL,
         title = paste0(cell_target, " predictors: ", t, " ", r)) +
    theme_classic()
}
plot_mg4("sc", "all")

self_imp <- imp %>%
  filter(model == "struct", region != "all", view %in% c("juxta.comp", "para.comp")) %>%
  mutate(prefix = if_else(view == "juxta.comp", "cj_", "cp_")) %>%
  group_by(tissue, region, code, view, Target) %>%
  mutate(rank = rank(-Importance, ties.method = "min"),
         n_pred = n()) %>%
  filter(Predictor == paste0(prefix, Target)) %>%
  ungroup() %>%
  select(tissue, region, code, view, Target, self_z = Importance, self_rank = rank, n_pred)

# per cell type: how dominant is "own neighbors" as a predictor, across donors
self_summary <- self_imp %>%
  group_by(tissue, region, view, Target) %>%
  summarize(n_donors = n(),
            median_self_z = median(self_z),
            frac_top1 = mean(self_rank == 1),
            .groups = "drop") %>%
  group_by(tissue, region, view) %>%
  mutate(rank_among_targets = rank(-median_self_z)) %>%
  ungroup()

self_summary %>% filter(Target == "Microglia4") %>% print(width = Inf)

# Microglia4 vs every other cell type, paired by donor
mg4_vs_others <- self_imp %>%
  group_by(tissue, region, view, code) %>%
  summarize(mg4 = self_z[Target == "Microglia4"][1],
            others_median = median(self_z[Target != "Microglia4"]),
            .groups = "drop") %>%
  filter(!is.na(mg4)) %>%
  group_by(tissue, region, view) %>%
  summarize(n = n(),
            median_diff = median(mg4 - others_median),
            frac_higher = mean(mg4 > others_median),
            p = wilcox.test(mg4, others_median, paired = TRUE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, "BH"))
mg4_vs_others

# plot: median self-importance per cell type, Microglia4 highlighted
self_summary %>%
  mutate(view = recode(view, juxta.comp = "Direct neighbors", para.comp = "Wider neighborhood"),
         is_mg4 = Target == "Microglia4") %>%
  group_by(tissue, region, view) %>%
  mutate(Target = tidytext::reorder_within(Target, median_self_z, interaction(tissue, region, view))) %>%
  ggplot(aes(median_self_z, Target, fill = is_mg4)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  tidytext::scale_y_reordered() +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey70")) +
  facet_wrap(~ tissue + region + view, scales = "free_y", ncol = 4) +
  labs(x = "Median importance of the cell type's own neighbors (mistyR, standardized within target)",
       y = NULL, title = "Self-neighborhood importance by cell type (composition-only model)") +
  theme_classic(base_size = 8)
