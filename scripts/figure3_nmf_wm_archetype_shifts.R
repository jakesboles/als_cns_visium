library(paletteer)
library(ggplot2)
library(tidyverse)
library(ggridges)
library(glmmTMB)
library(emmeans)
library(multcomp)
library(patchwork)

setwd("/projects/b1169/boles/als_cns_visium")

in_dir0 <- "results/08_nmf/microglia_subtypes/"

plots_dir <- "figures/figure3/"

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

runs <- c("mcx_whole", "sc_whole")
ks <- c(15, 18)

ridge_theme <- theme(axis.title.y = element_blank(),
                     # axis.text.y = element_blank(),
                     legend.title = element_blank(),
                     axis.ticks.x = element_line(color = "black"),
                     axis.text.x = element_text(color = "black"),
                     axis.title.x = element_text(color = "black"),
                     legend.text = element_text(color = "black"),
                     legend.position = "none",
                     plot.title = element_text(margin = margin(b = 1, "cm")),
                     axis.ticks.y = element_blank())

i <- 1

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

full %>% 
  pivot_longer(contains("fact"),
               names_to = "factor",
               values_to = "loading") %>% 
  group_by(region, group, factor) %>% 
  summarize(loading = mean(loading)) %>% 
  ungroup() %>%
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
  scale_fill_paletteer_c("grDevices::ag_Sunset", direction=-1) + 
  # labs(fill = "Z-scored\nproportion\n(q05)") +
  labs(fill = "Median\nq05") +
  ggtitle("Predicted per-spot MG subtype abundance") +
  theme_minimal() + 
  theme_als_project(title_size = 7) + 
  rotate_x_text(45) +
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

df <- full %>% 
  filter(region == "WM") %>%
  mutate(across(starts_with("fact"),
                .fns = \(x) if_else(x == 0, 1e-4, x))) %>%
  mutate(cont = fact_1 / (fact_1 + fact_5 + fact_12))
  

pb <- df %>% 
  group_by(group,sample,region) %>% 
  summarize(cont = mean(cont))
# mutate(cont = fact_1 / (fact_1 + fact_8 + fact_9)) %>%
  # pull(cont) %>% 
  # range()

p_mcx <- df %>% 
  ggplot(aes(x = cont,
             y = group)) +
  geom_density_ridges(aes(height = after_stat(ndensity),
                          fill = group),
                      # stat = "binline",
                      # draw_baseline = F,
                      alpha = 0.7,
                      linewidth = 0.25) + 
  geom_point(data = pb,
             aes(x = cont,
                 y = group,
                color = group),
             shape = 16,
             size = 1,
             alpha = 0.6,
             show.legend = F,
             position = position_nudge(y = 0.25)) +
  # facet_wrap(. ~ region,
  # ncol = 1) +
  ggtitle("LGALS1+ MG niche in MCX WM") +
  labs(x = "mA1 / (mA1 + mA5 + mA12)") +
  scale_y_discrete(expand = c(0, 0),
                   limits = rev) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_fill_manual(values = c("#D6D2CF", "#79D073", "#E373FF")) + 
  scale_color_manual(values = c("#514E4C", "#065500", "#660080")) + 
  guides(fill = guide_legend(override.aes = list(color = NA))) +
  # theme_ridges() +
  theme_linedraw() +
  theme_als_project(title_size = 7) + 
  ridge_theme

stats_agg <- pb %>%
  transmute(sample, group,
            w = .data[["cont"]],
            y = qlogis(pmin(pmax(w, 1e-4), 1 - 1e-4)))

fit <- lm(y ~ group, data = stats_agg) 
spec <- pairwise ~ group

joint_tests(fit)

rg <- update(ref_grid(fit), tran = "logit")
emmeans(rg, spec, type = "response")

# SC ridge plot -----------------------------------------------------------

i <- 2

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

full %>% 
  pivot_longer(contains("fact"),
               names_to = "factor",
               values_to = "loading") %>% 
  group_by(region, group, factor) %>% 
  summarize(loading = mean(loading)) %>% 
  ungroup() %>%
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
  scale_fill_paletteer_c("grDevices::ag_Sunset", direction=-1) + 
  # labs(fill = "Z-scored\nproportion\n(q05)") +
  labs(fill = "Median\nq05") +
  ggtitle("Predicted per-spot MG subtype abundance") +
  theme_minimal() + 
  theme_als_project(title_size = 7) + 
  rotate_x_text(45) +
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

df <- full %>% 
  filter(region == "WM") %>%
  mutate(across(starts_with("fact"),
                .fns = \(x) if_else(x == 0, 1e-4, x))) %>%
  mutate(cont = fact_15 / (fact_17 + fact_15 + fact_4))


pb <- df %>% 
  group_by(group,sample) %>% 
  summarize(cont = mean(cont))
# mutate(cont = fact_1 / (fact_1 + fact_8 + fact_9)) %>%
# pull(cont) %>% 
# range()
p_sc <- df %>% 
  ggplot(aes(x = cont,
             y = group)) +
  geom_density_ridges(aes(height = after_stat(ndensity),
                          fill = group),
                      # stat = "binline",
                      # draw_baseline = F,
                      alpha = 0.7,
                      linewidth = 0.25) + 
  geom_point(data = pb,
             aes(x = cont,
                 y = group,
                 color = group),
             shape = 16,
             size = 1,
             alpha = 0.6,
             show.legend = F,
             position = position_nudge(y = 0.25)) +
  # facet_wrap(. ~ region,
  # ncol = 1) + 
  ggtitle("LGALS1+ MG niche in SC WM") +
  labs(x = "sA15 / (sA4 + sA15 + sA17)") +
  scale_y_discrete(expand = c(0, 0),
                   limits = rev) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_fill_manual(values = c("#D6D2CF", "#79D073", "#E373FF")) + 
  scale_color_manual(values = c("#514E4C", "#065500", "#660080")) + 
  guides(fill = guide_legend(override.aes = list(color = NA))) +
  # theme_ridges() +
  theme_linedraw() +
  theme_als_project(title_size = 7) + 
  ridge_theme

stats_agg <- pb %>%
  transmute(sample, group,
            w = .data[["cont"]],
            y = qlogis(pmin(pmax(w, 1e-4), 1 - 1e-4)))

fit <- lm(y ~ group, data = stats_agg) 
spec <- pairwise ~ group

joint_tests(fit)

rg <- update(ref_grid(fit), tran = "logit")
emmeans(rg, spec, type = "response")

# Assemble full plot ------------------------------------------------------

p <- p_mcx + p_sc + 
  plot_layout(ncol = 1)

save_figure(p,
            filename = paste0(plots_dir, "nmf_ridges.pdf"),
            height = 2.4, width = 2)
