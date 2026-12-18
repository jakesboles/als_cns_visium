library(tidyverse)
library(ggplot2)
library(ggbeeswarm)

setwd("/projects/b1169/boles/als_cns_visium")

in_dir <- "results/09_misty/09d_aggregate/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

# Delta R2 for model selection --------------------------------------------

rsq <- read.csv(paste0(in_dir, "delta_r2_nested.csv"))

head(rsq)

rsq %>% 
  filter(region != "all") %>% 
  group_by(nested_model, tissue, group, code, region) %>% 
  summarize(delta_R2 = mean(delta_R2)) %>%
  mutate(nested_model = factor(nested_model,
                               levels = c("struct_path", "struct_lig", "struct_ligres"),
                               labels = c("+ PROGENy pathways", "+ L/R pairs", "+ L/R pairs (adjusted)")),
         tissue = factor(tissue,
                         levels = c("mcx", "sc"),
                         labels = c("MCX", "SC"))) %>%
  ggplot(aes(x = nested_model,
             y = delta_R2)) + 
  facet_grid(tissue ~ region) +
  geom_hline(yintercept = 0,
             color = "gray60",
             linetype = "dashed") +
  geom_quasirandom(aes(color = nested_model),
                   show.legend = F) + 
  labs(y = "\u0394R\u00b2") +
  ggtitle("Change in variance explained in LGALS1+ MG abundance\nby additional molecular features") +
  theme_linedraw() + 
  theme_als_project(title_size = 7) + 
  theme(axis.title.x = element_blank())

# Etc ---------------------------------------------------------------------

cell_target <- "Microglia4"

imp <- read.csv(paste0(in_dir, "importances_aggregated.csv"))

# imp <- fread(cmd = paste0("zcat ", paste0(in_dir, "importances.csv.gz"), " | awk -F, 'NR == 1 || /", TARGET, "/'")) %>%
# as_tibble() %>%
# filter(Target == cell_target, model %in% c("struct", "struct_ligres"), region %in% c("GM", "WM"), view != "intra")

view_lab <- c(juxta.comp = "Cell types, direct neighbors",
              para.comp = "Cell types, wider neighborhood",
              para.ligres = "Ligands, composition-adjusted")

mg4_imp <- imp %>%
  filter(Target == cell_target, model == "struct_ligres", region %in% c("GM", "WM"), view != "intra") %>%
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
plot_mg4("sc", "WM")
