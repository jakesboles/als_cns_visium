# Downstream of c2l_downstream_analysis.R and c2l_by_pathology.R: turns
# their already-saved per-cell-type LMM joint-tests tables into a
# significance heatmap (cell type x model term, fill = partial eta-
# squared, asterisks = BH-adjusted significance) meant to help prioritize
# which cell-type/term associations are worth a deeper look -- effect
# size and significance at a glance across every cell type fit in either
# analysis, instead of reading through dozens of per-cell console
# printouts or the raw joint-tests CSVs by hand.
#
# RECOVERY NOTE: this is a from-scratch recreation, not a restoration of
# a literal lost file. The user had a script that did this already, built
# around a log-space BH-adjustment snippet given directly (not added to
# c2l_downstream_analysis.R itself -- see that script's own CLAUDE.md
# writeup: "a log-space BH snippet was given to the user directly rather
# than added to this script, since they asked to paste it in themselves")
# that they pasted into their own follow-up script. That script was never
# committed to this repo -- confirmed via `git log --all -S
# "eta_sq_partial"`, every hit across the whole history is inside
# c2l_downstream_analysis.R itself -- and has since been lost outside of
# git. Rebuilt here from CLAUDE.md's own documented plan for it
# ("Effect-size/significance derivation (eta_sq_partial, p_adj, sig) was
# deliberately left to a separate follow-up script by the user, not
# computed here").
#
# Reads ONLY the already-saved joint-tests CSVs, not the much heavier
# lmer_fits.rds/lmer_emm.rds objects -- everything needed (F.ratio, df1,
# df2) to compute both eta_sq_partial and a numerically stable p-value is
# already in those CSVs, so there's no need to reload lme4/lmerTest/
# emmeans model objects at all. No SLURM job wrapper, matching
# dataset_overview_figs.R's/figure3_*.R's own precedent for plotting-only
# scripts that read already-saved output.
#
# eta_sq_partial = (df1*F.ratio)/(df1*F.ratio+df2) is only meaningful
# because both source scripts fit with lmerTest::lmer() +
# emm_options(lmerTest.limit = Inf) -- giving joint_tests() a real,
# finite Satterthwaite df2 instead of the asymptotic df2 = Inf that
# mathematically zeroes this formula out regardless of the true effect
# (see c2l_downstream_analysis.R's own extensive header writeup of that
# saga -- "the df2 = Inf saga"). As of this writing, c2l_downstream_
# analysis.R's own commit history shows that combination briefly
# reverted then restored (a "Reverted..." commit) -- if either is ever
# disabled again on a future run, df2 goes back to Inf and every
# eta_sq_partial computed here will silently (and correctly, given the
# math) come back as 0 regardless of the true effect size. Nothing in
# THIS script can detect that case on its own; worth eyeballing the raw
# df2 column in the annotated CSV output below if every eta_sq_partial
# looks suspiciously flat.
#
# BH correction grouping -- a genuine judgment call, not confirmed with
# the user, flagged here rather than silently assumed: p_adj is computed
# WITHIN each model term for the group analysis, and within each
# (feature, term) pair for the pathology analysis -- i.e. each model
# term is treated as its own family of tests across cell types, not one
# flat correction pooling every term and every cell together. Matches
# this repo's established "stratify BH by the natural grouping variable"
# precedent elsewhere (e.g. wgcna_consensus_analysis.R's ORA, the WGCNA
# module-preservation scripts' own per-network BH) rather than a global
# correction. If the original, now-lost script did something different,
# this is a one-line change (drop the group_by() inside
# annotate_joint_tests()).
#
# neg_log10_p is recomputed fresh here (via pf(..., log.p = TRUE), the
# same underflow-proofing already established in c2l_by_pathology.R)
# rather than trusted from the input CSV -- c2l_downstream_analysis.R's
# own joint-tests table doesn't currently carry one at all (only
# c2l_by_pathology.R's does), so recomputing uniformly here means this
# script doesn't depend on that asymmetry persisting or not.
#
# NOTE: this session has no cluster access or R interpreter -- every
# line below is a careful read/reasoning-based rewrite against the two
# input scripts' own actual current column structure (read directly from
# this repo's latest main), not something executed.

suppressMessages({
  library(tidyverse)
  library(ggplot2)
})

setwd("/projects/b1169/boles/als_cns_visium")

results_dir <- "results/07_c2l/analysis/"

alpha <- 0.05

# Matches figure2_wgcna_supp.R's own established asterisk convention
# elsewhere in this project's sibling-repo-derived WGCNA scripts.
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

write.csv(group_jt,
         file = paste0(results_dir, "lmer_joint_tests_annotated.csv"),
         row.names = F)

# Cells ordered by their most significant term (smallest p_adj on top) --
# same ordering convention als_cns_scrnaseq's figure2_wgcna_supp.R uses
# for ranking modules by strength of signal.
cell_order <- group_jt %>%
  group_by(cell) %>%
  summarise(min_p = min(p_adj), .groups = "drop") %>%
  arrange(min_p) %>%
  pull(cell)

term_order <- unique(group_jt$term)

p_group <- group_jt %>%
  mutate(cell = factor(cell, levels = cell_order),
        term = factor(term, levels = term_order)) %>%
  ggplot(aes(x = term, y = cell)) +
  geom_tile(aes(fill = eta_sq_partial), color = "black", linewidth = 0.2) +
  geom_text(aes(label = sig), size = 6 / .pt, vjust = 0.75) +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Partial η²",
      title = "C2L cell-type abundance ~ disease group",
      caption = "*** p_adj<0.001  ** p_adj<0.01  * p_adj<0.05 (BH within term)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
       panel.grid = element_blank(),
       plot.caption = element_text(size = 7))

ggsave(p_group,
      filename = paste0(results_dir, "lmer_significance_heatmap.png"),
      units = "in", dpi = 300,
      height = 0.25 * length(cell_order) + 1.5,
      width = 0.6 * length(term_order) + 2.5)

# Pathology-feature analysis (c2l_by_pathology.R) ----------------------------
# Faceted by feature (ptdp/pga) rather than one shared panel -- term sets
# differ meaningfully by feature (the pTDP model's shared-cell formula
# has a tissue term and more interactions than pGA's single-term model),
# and cell_scope (shared/mcx_unique/sc_unique/mcx_only, kept in the
# annotated CSV for further slicing) already means not every cell has
# every term even within one feature -- ggplot leaves those combinations
# as blank tiles rather than erroring, which is expected here, not a bug.

pathology_jt <- read.csv(paste0(results_dir, "lmer_joint_tests_combined_by_pathology.csv")) %>%
  dplyr::select(-matches("^neg_log10_p$")) %>% # recomputed fresh above/below -- see header note
  annotate_joint_tests(group_vars = c("feature", "term"))

write.csv(pathology_jt,
         file = paste0(results_dir, "lmer_joint_tests_annotated_by_pathology.csv"),
         row.names = F)

cell_order_pathology <- pathology_jt %>%
  group_by(cell) %>%
  summarise(min_p = min(p_adj), .groups = "drop") %>%
  arrange(min_p) %>%
  pull(cell)

p_pathology <- pathology_jt %>%
  mutate(cell = factor(cell, levels = cell_order_pathology)) %>%
  ggplot(aes(x = term, y = cell)) +
  geom_tile(aes(fill = eta_sq_partial), color = "black", linewidth = 0.2) +
  geom_text(aes(label = sig), size = 6 / .pt, vjust = 0.75) +
  facet_wrap(~ feature, scales = "free_x") +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Partial η²",
      title = "C2L cell-type abundance ~ pathology feature status",
      caption = "*** p_adj<0.001  ** p_adj<0.01  * p_adj<0.05 (BH within feature x term)") +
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
