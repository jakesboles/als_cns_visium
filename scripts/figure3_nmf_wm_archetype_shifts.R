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

ridge_plot <- function(data,
                       title,
                       axis_label) {
  p <- ggplot(data = data,
              aes(x = cont,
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
    ggtitle(title) +
    labs(x = axis_label) +
    scale_y_discrete(expand = c(0, 0),
                     limits = rev) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    scale_fill_manual(values = c("#D6D2CF", "#79D073", "#E373FF")) + 
    scale_color_manual(values = c("#514E4C", "#065500", "#660080")) + 
    guides(fill = guide_legend(override.aes = list(color = NA))) +
    # theme_ridges() +
    theme_linedraw() +
    theme_als_project(title_size = 7) + 
    theme(axis.title.y = element_blank(),
                         # axis.text.y = element_blank(),
                         legend.title = element_blank(),
                         axis.ticks.x = element_line(color = "black"),
                         axis.text.x = element_text(color = "black"),
                         axis.title.x = element_text(color = "black"),
                         legend.text = element_text(color = "black"),
                         legend.position = "none",
                         plot.title = element_text(margin = margin(b = 1, "cm")),
                         axis.ticks.y = element_blank())
  
  return(p)
}

fits <- list()
emms <- list()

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


# WM niche composed of factors 1, 5, and 12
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

p_mcx_wm <- df %>% 
  ridge_plot(title = "LGALS1+ MG vs oligodendrocytes\nin SC WM",
             axis_label = "mA1 / (mA1 + mA5 + mA12)") + 
  theme(plot.title = element_blank())

stats_agg <- pb %>%
  transmute(sample, group,
            w = .data[["cont"]],
            y = qlogis(pmin(pmax(w, 1e-4), 1 - 1e-4)))

fits[[1]] <- lm(y ~ group, data = stats_agg) 
spec <- pairwise ~ group

# joint_tests(fits[[1]])

emms[[1]] <- update(ref_grid(fits[[1]]), tran = "logit")
# emmeans(rg, spec, type = "response")

# Immune niche composed of factors 8, 1, 9, and 13
df <- full %>% 
  # filter(region == "WM") %>%
  mutate(across(starts_with("fact"),
                .fns = \(x) if_else(x == 0, 1e-4, x))) %>%
  mutate(cont = fact_1 / (fact_1 + fact_8))


pb <- df %>% 
  group_by(group,sample,region) %>% 
  summarize(cont = mean(cont))
# mutate(cont = fact_1 / (fact_1 + fact_8 + fact_9)) %>%
# pull(cont) %>% 
# range()

p_mcx_immune <- df %>% 
  ridge_plot(title = "LGALS1+ MG predominance\nin MCX MG niches",
             axis_label = "mA1 / (mA1 + mA8)") + 
  facet_wrap(. ~ region,
             ncol = 1,
             strip.position = "right")

stats_agg <- pb %>%
  transmute(sample, group, region,
            w = .data[["cont"]],
            y = qlogis(pmin(pmax(w, 1e-4), 1 - 1e-4)))

fits[[2]] <- lm(y ~ group * region, data = stats_agg) 
spec <- pairwise ~ group | region

# joint_tests(fit)

emms[[2]] <- update(ref_grid(fits[[2]]), tran = "logit")
# emmeans(rg, spec, type = "response")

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

# WM niche composed of factors 4, 15, 17
df <- full %>% 
  filter(region == "WM") %>%
  mutate(across(starts_with("fact"),
                .fns = \(x) if_else(x == 0, 1e-4, x))) %>%
  mutate(cont = fact_15 / (fact_4 + fact_15 + fact_17))


pb <- df %>% 
  group_by(group,sample,region) %>% 
  summarize(cont = mean(cont))

p_sc_wm <- df %>% 
  ridge_plot(title = "LGALS1+ MG vs oligodendrocytes in SC WM",
             axis_label = "sA15 / (sA4 + sA15 + sA17)") + 
  theme(plot.title = element_blank())

stats_agg <- pb %>%
  transmute(sample, group,
            w = .data[["cont"]],
            y = qlogis(pmin(pmax(w, 1e-4), 1 - 1e-4)))

fits[[3]] <- lm(y ~ group, data = stats_agg) 
spec <- pairwise ~ group

# joint_tests(fit)

emms[[3]] <- update(ref_grid(fits[[3]]), tran = "logit")
# emmeans(rg, spec, type = "response")

# Immune niche composed of factors 3, 5, 15
df <- full %>% 
  # filter(region == "WM") %>%
  mutate(across(starts_with("fact"),
                .fns = \(x) if_else(x == 0, 1e-4, x))) %>%
  mutate(cont = fact_15 / (fact_15 + fact_3 + fact_5))


pb <- df %>% 
  group_by(group,sample,region) %>% 
  summarize(cont = mean(cont))

p_sc_immune <- df %>% 
  ridge_plot(title = "LGALS1+ MG predominance\nin SC MG niches",
             axis_label = "sA15 / (sA15 + sA3 + sA5)") + 
  facet_wrap(. ~ region,
             ncol = 1,
             strip.position = "right")

stats_agg <- pb %>%
  transmute(sample, group, region,
            w = .data[["cont"]],
            y = qlogis(pmin(pmax(w, 1e-4), 1 - 1e-4)))

fits[[4]] <- lm(y ~ group * region, data = stats_agg) 
spec <- pairwise ~ group | region

# joint_tests(fit)

emms[[4]] <- update(ref_grid(fits[[4]]), tran = "logit")
# emmeans(rg, spec, type = "response")

# Assemble full plot ------------------------------------------------------

p <- p_mcx_wm + p_sc_wm + 
  plot_layout(ncol = 1) & 
  plot_annotation(title = "LGALS1+ MG vs oligodendrocytes",
                  theme = theme(plot.title = element_text(size = 7, hjust = 0.5)))

save_figure(p,
            filename = paste0(plots_dir, "nmf_ridges_wm.pdf"),
            height = 2, width = 1.75)

p <- p_mcx_immune + p_sc_immune + 
  plot_layout(ncol = 2) & 
  theme(plot.title = element_blank()) & 
  plot_annotation(title = "LGALS1+ MG predominance in MG niches",
                  theme = theme(plot.title = element_text(size = 7, hjust = 0.5)))

save_figure(p, 
             filename = paste0(plots_dir, "nmf_ridges_immune.pdf"),
             height = 2, width = 3.5)

# Stats -------------------------------------------------------------------

names(emms) <- names(fits) <- c("mcx_wm", "mcx_immune", "sc_wm", "sc_immune")

results <- list()

for (i in seq_along(emms)){
  
  if (str_detect(names(emms)[i], "immune")) {
    spec <- pairwise ~ group | region
  }
  
  if (str_detect(names(emms)[i], "wm")) { 
    spec <- pairwise ~ group
    }
  results[[i]] <- emmeans(emms[[i]], spec, type = "response",
                          adjust = "none")
  
  results[[i]] <- as.data.frame(results[[i]]$contrasts,
                                destroy.annotations = T)
  
  results[[i]]$name <- names(emms)[i]
}

wm_stats <- rbind(results[[1]], results[[3]]) %>% 
  mutate(padj = p.adjust(p.value))

immune_stats <- rbind(results[[2]], results[[4]]) %>% 
  mutate(padj = p.adjust(p.value))
