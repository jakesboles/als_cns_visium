# Turns c2l_downstream_analysis.R's and c2l_by_pathology.R's joint-tests tables into a significance heatmap (cell type x model term).

suppressMessages({
  library(tidyverse)
  library(ggplot2)
})

setwd("/projects/b1169/boles/als_cns_visium")

results_dir <- "results/07_c2l/analysis/"

alpha <- 0.05

# BH-adjusted significance asterisks
sig_label <- function(p_adj){
  case_when(p_adj < 0.001 ~ "***",
           p_adj < 0.01 ~ "**",
           p_adj < 0.05 ~ "*",
           .default = "")
}

annotate_joint_tests <- function(df, group_vars){
  df %>%
    mutate(eta_sq_partial = (df1 * F.ratio) / (df1 * F.ratio + df2),
           neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10)) %>%
    group_by(across(all_of(group_vars))) %>%
    mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
    ungroup() %>%
    mutate(sig = sig_label(p_adj))
}

# Group-disease-status analysis (c2l_downstream_analysis.R) -----------------

group_jt <- read.csv(paste0(results_dir, "lmer_joint_tests_combined.csv")) %>%
  annotate_joint_tests(group_vars = "term")

# write.csv(group_jt,
#          file = paste0(results_dir, "lmer_joint_tests_annotated.csv"),
#          row.names = F)

# Order cells by their most significant term
cell_order <- group_jt %>%
  group_by(cell) %>%
  summarise(min_p = min(p_adj), .groups = "drop") %>%
  arrange(min_p) %>%
  pull(cell)

term_order <- unique(group_jt$term)

p_group <- group_jt %>%
  filter(term != "total_estimated_cells_q05") %>%
  mutate(cell = factor(cell, levels = cell_order),
        term = factor(term, levels = term_order)) %>%
  ggplot(aes(x = term, y = cell)) +
  geom_tile(aes(fill = eta_sq_partial), color = "black", linewidth = 0.2) +
  geom_text(aes(label = sig), size = 6 / .pt, vjust = 0.75) +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Partial η²",
      title = "C2L cell-type abundance ~ disease group") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
       panel.grid = element_blank(),
       plot.caption = element_text(size = 7))

ggsave(p_group,
      filename = paste0(results_dir, "lmer_significance_heatmap.png"),
      units = "in", dpi = 300,
      height = 0.25 * length(cell_order) + 1.5,
      width = 0.6 * length(term_order) + 2.5)

# Pathology-feature analysis (c2l_by_pathology.R), faceted by feature (ptdp/pga)

pathology_jt <- read.csv(paste0(results_dir, "lmer_joint_tests_combined_by_pathology.csv")) %>%
  dplyr::select(-matches("^neg_log10_p$")) %>%
  annotate_joint_tests(group_vars = c("feature", "term"))

# write.csv(pathology_jt,
#          file = paste0(results_dir, "lmer_joint_tests_annotated_by_pathology.csv"),
#          row.names = F)

cell_order_pathology <- pathology_jt %>%
  group_by(cell) %>%
  summarise(min_p = min(p_adj), .groups = "drop") %>%
  arrange(min_p) %>%
  pull(cell)

p_pathology <- pathology_jt %>%
  filter(term != "total_estimated_cells_q05") %>%
  mutate(cell = factor(cell, levels = cell_order_pathology)) %>%
  ggplot(aes(x = term, y = cell)) +
  geom_tile(aes(fill = eta_sq_partial), color = "black", linewidth = 0.2) +
  geom_text(aes(label = sig), size = 6 / .pt, vjust = 0.75) +
  facet_wrap(~ feature, scales = "free_x") +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Partial η²",
      title = "C2L cell-type abundance ~ pathology feature status") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
       panel.grid = element_blank(),
       plot.caption = element_text(size = 7))

ggsave(p_pathology,
      filename = paste0(results_dir, "lmer_significance_heatmap_by_pathology.png"),
      units = "in", dpi = 300,
      height = 0.25 * length(cell_order_pathology) + 1.5,
      width = 8)

message("Done")