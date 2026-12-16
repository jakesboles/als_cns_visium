suppressMessages({
  library(tidyverse)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(scales)
})

emm_options(lmerTest.limit = Inf)

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

plots_dir <- "figures/supp5/"
dir.create(plots_dir, recursive = T, showWarnings = F)

data_dir <- "results/wgcna_cross_modality/"

alpha <- 0.05

preservation_rule <- "max"
preservation_adjust <- "BH"
preservation_file <- "results/wgcna_cross_modality/pvals_Microglia_into_spatial.csv"

# Left = scRNAseq microglial modules scored on Visium spots; right = native Visium consensus modules
networks <- list(
  microglia_sc_consensus = list(
    modules_file = "/projects/b1169/boles/als_cns_scrnaseq/results/wgcna_consensus/Microglia/modules.csv",
    scores_file = "results/wgcna_cross_modality/module_scores_ucell.csv",
    existing_fits_file = NA,
    label = "Microglia (scRNAseq)\nscored on Visium"
  ),
  visium_consensus = list(
    modules_file = "results/wgcna_consensus/modules.csv",
    scores_file = "results/wgcna_consensus/module_scores_ucell.csv",
    existing_fits_file = "data/wgcna_consensus/lmer_fits.rds",
    label = "Visium\n(native consensus)"
  )
)

net_order <- names(networks)

lmm_file <- paste0(data_dir, "module_preservation_lmm.csv")
joint_file <- paste0(data_dir, "module_preservation_joint_tests.csv")

fit_module <- function(df){
  lmerTest::lmer(active_module ~ group * compartment + (1 | sample/code) + (1 | sample:compartment), data = df)
}

summarize_fit <- function(fit, net, module){
  suppressMessages({
    emm <- emmeans(fit, ~ group)
    jt <- joint_tests(fit)
  })

  joint_row <- jt %>%
    as.data.frame() %>%
    transmute(network = net, module = module, term = `model term`,
             F.ratio, p.value)

  lmm_row <- contrast(emm, method = "trt.vs.ctrl", ref = 1, adjust = "none") %>%
    as.data.frame() %>%
    transmute(network = net, module = module,
             contrast = str_remove(contrast, " - Control"),
             estimate, SE, t = estimate / SE, p.value)

  list(joint = joint_row, lmm = lmm_row)
}

# Fit (or reuse) each network's per-module disease LMM, caching results to disk
if (file.exists(lmm_file) & file.exists(joint_file)){
  lmm_df <- read.csv(lmm_file)
  joint_df <- read.csv(joint_file)
} else {

  lmm_list <- list()
  joint_list <- list()

  for (net in net_order){
    message(net)

    net_info <- networks[[net]]

    if (!is.na(net_info$existing_fits_file) & file.exists(net_info$existing_fits_file)){

      fits <- readRDS(net_info$existing_fits_file)

      for (module in names(fits)){
        if (is.null(fits[[module]])) next

        res <- tryCatch(summarize_fit(fits[[module]], net, module),
                        error = function(e){
                          message(paste0("Skipping ", net, " ", module,
                                         " -- summarize_fit failed: ",
                                         conditionMessage(e)))
                          NULL
                        })
        if (!is.null(res)){
          joint_list[[paste(net, module)]] <- res$joint
          lmm_list[[paste(net, module)]] <- res$lmm
        }
      }

    } else {

      scores <- read.csv(net_info$scores_file) %>%
        filter(region %in% c("GM", "WM")) %>%
        mutate(group = factor(group, levels = c("Control", "sALS", "C9orf72")),
               compartment = paste0(tissue, "_", region),
               compartment = factor(compartment, levels = sort(unique(compartment))))

      cols <- colnames(scores)[str_detect(colnames(scores), "_UCell_kNN$")]
      modules <- str_remove(cols, "_UCell_kNN$")

      for (i in seq_along(cols)){
        module <- modules[i]
        message(paste0(net, " ", module))

        df <- scores %>%
          dplyr::rename(active_module = all_of(cols[i]))

        res <- tryCatch({
          fit <- fit_module(df)
          summarize_fit(fit, net, module)
        }, error = function(e){
          message(paste0("Skipping ", net, " ", module,
                         " -- lmer/emmeans failed: ", conditionMessage(e)))
          NULL
        })

        if (!is.null(res)){
          joint_list[[paste(net, module)]] <- res$joint
          lmm_list[[paste(net, module)]] <- res$lmm
        }
      }
    }
  }

  lmm_df <- list_rbind(lmm_list) %>%
    group_by(network) %>%
    mutate(padj = p.adjust(p.value, method = "BH")) %>%
    ungroup()

  joint_df <- list_rbind(joint_list)

  write.csv(lmm_df, file = lmm_file, row.names = F)
  write.csv(joint_df, file = joint_file, row.names = F)
}

# Flag modules with a significant omnibus group effect, for bolding labels
als_status <- joint_df %>%
  filter(term == "group") %>%
  group_by(network) %>%
  mutate(padj = p.adjust(p.value, method = "BH")) %>%
  group_by(network, module) %>%
  summarize(als = any(padj < alpha), .groups = "drop")

read_modules <- function(net){
  read.csv(networks[[net]]$modules_file) %>%
    dplyr::select(gene_name, module)
}

left <- net_order[1]
right <- net_order[2]

mods_l <- read_modules(left)
mods_r <- read_modules(right)

universe <- intersect(mods_l$gene_name, mods_r$gene_name)
mods_l <- filter(mods_l, gene_name %in% universe)
mods_r <- filter(mods_r, gene_name %in% universe)

ml <- setdiff(unique(mods_l$module), "grey")
mr <- setdiff(unique(mods_r$module), "grey")

# One-sided Fisher test for gene overlap between each pair of modules
overlap_test <- function(module_l, module_r){
  a <- mods_l$gene_name[mods_l$module == module_l]
  b <- mods_r$gene_name[mods_r$module == module_r]
  tab <- matrix(c(length(intersect(a, b)),
                  length(setdiff(a, b)),
                  length(setdiff(b, a)),
                  length(universe) - length(union(a, b))),
                nrow = 2)
  ft <- fisher.test(tab, alternative = "greater")
  tibble(n_shared = tab[1, 1],
         odds_ratio = unname(ft$estimate),
         p.value = ft$p.value)
}

overlap_df <- expand_grid(module_l = ml, module_r = mr) %>%
  mutate(res = map2(module_l, module_r, overlap_test)) %>%
  unnest(res) %>%
  mutate(padj = p.adjust(p.value, method = "BH"))

write.csv(overlap_df,
         file = paste0(data_dir, "module_preservation_overlap.csv"),
         row.names = F)

# Read NetRep preservation calls for the left network's modules
pres_df <- read.csv(preservation_file) %>%
  dplyr::rename(module = X) %>%
  filter(!module %in% c("grey", "gold")) %>%
  pivot_longer(!module, names_to = "statistic", values_to = "p") %>%
  group_by(module) %>%
  summarise(p_summary = if (preservation_rule == "max") max(p, na.rm = T) else mean(p, na.rm = T),
           .groups = "drop") %>%
  mutate(padj = p.adjust(p_summary, method = preservation_adjust),
         preserved = padj < alpha)

write.csv(pres_df,
         file = paste0(plots_dir, "module_preservation_netrep_calls.csv"),
         row.names = F)

edges <- overlap_df %>%
  filter(padj < alpha) %>%
  left_join(pres_df %>% dplyr::select(module, preserved),
           by = c("module_l" = "module")) %>%
  mutate(log2_or = pmin(log2(odds_ratio), 8),
         preservation = case_when(preserved ~ "Preserved",
                                  !preserved ~ "Not preserved",
                                  .default = "Not tested"),
         preservation = factor(preservation,
                               levels = c("Preserved", "Not preserved", "Not tested")))

sigmoid_path <- function(x0, y0, x1, y1, n = 50){
  s <- seq(0, 1, length.out = n)
  w <- 1 / (1 + exp(-12 * (s - 0.5)))
  w <- (w - min(w)) / (max(w) - min(w))
  tibble(x = x0 + s * (x1 - x0),
         y = y0 + w * (y1 - y0))
}

mean_t <- lmm_df %>%
  group_by(network, module) %>%
  summarise(mean_t = mean(t), .groups = "drop")

n_max <- max(length(ml), length(mr))

# Order left nodes by mean disease-effect t, right nodes by overlap with the left
nodes_l <- mean_t %>%
  filter(network == left, module %in% ml) %>%
  arrange(desc(mean_t)) %>%
  mutate(y = seq(n_max, 1, length.out = n()))

nodes_r <- mean_t %>%
  filter(network == right, module %in% mr) %>%
  left_join(edges %>%
              left_join(nodes_l %>% dplyr::select(module, y),
                        by = c("module_l" = "module")) %>%
              group_by(module_r) %>%
              summarise(bary = weighted.mean(y, log2_or)),
            by = c("module" = "module_r")) %>%
  arrange(is.na(bary), desc(bary), desc(mean_t)) %>%
  mutate(y = seq(n_max, 1, length.out = n()))

node_tiles <- bind_rows(
  nodes_l %>% dplyr::select(network, module, y) %>% mutate(xc = 0),
  nodes_r %>% dplyr::select(network, module, y) %>% mutate(xc = 2)
) %>%
  left_join(lmm_df %>% dplyr::select(network, module, contrast, t, padj),
            by = c("network", "module")) %>%
  mutate(x = xc + if_else(contrast == "sALS", -0.1, 0.1),
         sig = if_else(padj < alpha, "*", ""))

node_labels <- bind_rows(
  nodes_l %>% mutate(x = -0.25, hjust = 1),
  nodes_r %>% mutate(x = 2.25, hjust = 0)
) %>%
  left_join(als_status, by = c("network", "module")) %>%
  mutate(label = module,
         fontface = if_else(coalesce(als, F), "bold", "plain"))

edge_paths <- edges %>%
  left_join(nodes_l %>% dplyr::select(module, y_l = y),
            by = c("module_l" = "module")) %>%
  left_join(nodes_r %>% dplyr::select(module, y_r = y),
            by = c("module_r" = "module")) %>%
  mutate(edge = row_number()) %>%
  rowwise() %>%
  mutate(path = list(sigmoid_path(0.22, y_l, 1.78, y_r))) %>%
  ungroup() %>%
  unnest(path)

t_lim <- ceiling(max(abs(lmm_df$t)))

headers <- tibble(
  x = c(0, 2, -0.1, 0.1, 1.9, 2.1),
  y = c(rep(n_max + 1.3, 2), rep(n_max + 0.65, 4)),
  label = c(str_replace(networks[[left]]$label, "\n", " "),
            str_replace(networks[[right]]$label, "\n", " "),
            "sALS", "C9", "sALS", "C9")
)

p <- ggplot() +
  geom_path(data = edge_paths,
           aes(x = x, y = y, group = edge, linewidth = log2_or,
               linetype = preservation),
           color = "grey40",
           alpha = 0.8,
           lineend = "round") +
  geom_tile(data = node_tiles,
           aes(x = x, y = y, fill = t),
           width = 0.2,
           height = 0.7,
           color = "black",
           linewidth = 0.25) +
  geom_text(data = node_tiles,
           aes(x = x, y = y, label = sig),
           size = 6 / .pt,
           vjust = 0.75) +
  geom_text(data = node_labels,
           aes(x = x, y = y, label = label, hjust = hjust,
               fontface = fontface),
           size = 5 / .pt) +
  geom_text(data = headers,
           aes(x = x, y = y, label = label),
           size = 5 / .pt) +
  scale_fill_gradient2(low = "#2C7BB6",
                       mid = "white",
                       high = "#D7191C",
                       midpoint = 0,
                       limits = c(-t_lim, t_lim),
                       oob = squish) +
  scale_linewidth(range = c(0.2, 1.5)) +
  scale_linetype_manual(values = c("Preserved" = "solid",
                                   "Not preserved" = "22",
                                   "Not tested" = "11"),
                        drop = F) +
  scale_x_continuous(expand = expansion(add = c(1.1, 1.1))) +
  scale_y_continuous(expand = expansion(add = c(0.6, 0.2))) +
  labs(fill = "Group t\n(vs. Control)",
       linewidth = "Gene overlap\nlog2(OR)",
       linetype = "NetRep") +
  theme_void() +
  theme_als_project() +
  theme(legend.box.spacing = unit(0.05, "cm"))

save_figure(p,
           filename = paste0(plots_dir, "wgcna_bipartite_microglia_sc_visium.pdf"),
           height = 0.18 * n_max + 0.8, width = 4)
