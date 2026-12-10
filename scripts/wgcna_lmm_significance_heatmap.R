# Downstream of wgcna_consensus_analysis.R: turns its already-saved
# lmer_joint_tests_combined.csv (module x term omnibus tests from the
# active_col ~ group * compartment + (1 | sample/code) +
# (1 | sample:compartment) fit, one row per module per term) into a
# significance heatmap (module x model term, fill = partial eta-squared,
# asterisks = BH-adjusted significance) -- the same kind of at-a-glance
# prioritization view c2l_lmm_significance_heatmap.R already gives for
# C2L cell-type abundance, requested directly by the user as the WGCNA
# equivalent so module-level group/compartment/group:compartment effects
# don't have to be read off dozens of per-module console printouts or the
# raw joint-tests CSV by hand.
#
# NO `_2pct` SUFFIX: the user has confirmed directly that the `_2pct` run
# of wgcna_consensus.R/wgcna_consensus_analysis.R (pe > 0.02 gene-detection-
# rate threshold) was a one-off test, not the production run this project
# is actually using -- so this script (like wgcna_consensus_analysis.R's
# own most recent direct-to-main edit, "Cleaned mentions of 2pct") reads
# and writes the canonical, non-suffixed file names. wgcna_consensus.R
# ITSELF still hardcodes `_2pct` on every path it writes as of this
# writing (not touched by that same edit) -- flagged, not fixed here,
# since this script only reads wgcna_consensus_analysis.R's output and
# that script wasn't asked to be changed. If wgcna_consensus.R is ever
# rerun as currently committed, it will again produce only
# `module_scores_ucell_2pct.csv`/`modules_2pct.csv`, not the non-suffixed
# files wgcna_consensus_analysis.R (and therefore this script,
# transitively) now expects.
#
# Modeled directly on c2l_lmm_significance_heatmap.R's own current state
# (read from this repo's latest main, including the user's own two direct
# edits to that script since it was first written: dropping both
# write.csv() calls in favor of plot-only output, and removing the
# plot captions) -- annotate_joint_tests()/sig_label() are copied
# verbatim, and the same deliberate choices are carried over rather than
# independently re-decided:
# - No annotated CSV written -- computed in memory and plotted directly;
#   the write.csv() call is left commented out below (not deleted) in
#   case that decision is ever reversed, matching the template's own
#   current style.
# - No plot caption explaining the asterisk convention (removed from the
#   template in its own most recent edit) -- sig_label()'s own thresholds
#   are the only place that convention is documented now.
#
# One structural difference from the template, not an oversight: there is
# no WGCNA equivalent of c2l_by_pathology.R (no pathology-feature mixed
# model exists for WGCNA modules), so this script has only the one
# group/compartment panel -- no faceted-by-feature second section.
# Likewise no analog of the template's
# `filter(term != "total_estimated_cells_q05")` -- that term is a C2L-
# specific covariate (log1p(total_estimated_cells_q05) in
# c2l_downstream_analysis.R's formula) with no counterpart in
# wgcna_consensus_analysis.R's formula (active_col ~ group * compartment
# + ...), which has only group, compartment, and group:compartment as
# fixed-effect terms -- exactly the three the user asked to see.
#
# eta_sq_partial = (df1*F.ratio)/(df1*F.ratio+df2) is only meaningful
# because wgcna_consensus_analysis.R fits with lmerTest::lmer() +
# emm_options(lmerTest.limit = Inf), giving joint_tests() a real, finite
# Satterthwaite df2 instead of the asymptotic df2 = Inf that mathematically
# zeroes this formula out regardless of the true effect size (see that
# script's own CLAUDE.md writeup, itself mirrored from
# c2l_downstream_analysis.R's "df2 = Inf saga") -- if that script is ever
# reverted to plain lme4::lmer()/no emm_options() override, every
# eta_sq_partial here will silently (and correctly, given the math) come
# back as 0 regardless of true effect size. Worth eyeballing the raw df2
# column (recomputed below, not saved to disk per the no-CSV choice above)
# if every value here looks suspiciously flat.
#
# BH correction grouping: p_adj is computed WITHIN each model term (i.e.
# each of group/compartment/group:compartment is its own family of tests
# across modules), matching the template's own group_vars = "term" choice
# for its disease-group analysis -- not independently re-decided here.
#
# Reads ONLY the already-saved combined joint-tests CSV, not the much
# heavier lmer_fits.rds/lmer_emm.rds objects -- F.ratio/df1/df2 alone are
# enough to derive everything needed, no lme4/lmerTest/emmeans reload
# required. No SLURM job wrapper, matching
# c2l_lmm_significance_heatmap.R's/dataset_overview_figs.R's/figure3_*.R's
# own precedent for plotting-only scripts that read already-saved output.
#
# NOTE: this session has no cluster access or R interpreter -- every line
# below is a careful read/reasoning-based rewrite against
# wgcna_consensus_analysis.R's own actual current column structure (read
# directly from this repo's latest main), not something executed.

suppressMessages({
  library(tidyverse)
  library(ggplot2)
})

setwd("/projects/b1169/boles/als_cns_visium")

results_dir <- "results/wgcna_consensus/"

# Matches c2l_lmm_significance_heatmap.R's/figure2_wgcna_supp.R's own
# established asterisk convention elsewhere in this project.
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

# WGCNA module expression ~ group * compartment ------------------------------

module_jt <- read.csv(paste0(results_dir, "lmer_joint_tests_combined.csv")) %>%
  annotate_joint_tests(group_vars = "term")

# write.csv(module_jt,
#          file = paste0(results_dir, "lmer_joint_tests_annotated.csv"),
#          row.names = F)

# Modules ordered by their most significant term (smallest p_adj on top) --
# same ordering convention als_cns_scrnaseq's figure2_wgcna_supp.R uses
# for ranking modules by strength of signal, and the same convention
# c2l_lmm_significance_heatmap.R uses for cell types.
module_order <- module_jt %>%
  group_by(module) %>%
  summarise(min_p = min(p_adj), .groups = "drop") %>%
  arrange(min_p) %>%
  pull(module)

term_order <- unique(module_jt$term)

p_module <- module_jt %>%
  mutate(module = factor(module, levels = module_order),
        term = factor(term, levels = term_order)) %>%
  ggplot(aes(x = term, y = module)) +
  geom_tile(aes(fill = eta_sq_partial), color = "black", linewidth = 0.2) +
  geom_text(aes(label = sig), size = 6 / .pt, vjust = 0.75) +
  scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, NA)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Partial η²",
      title = "WGCNA module expression ~ group * compartment") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
       panel.grid = element_blank(),
       plot.caption = element_text(size = 7))

ggsave(p_module,
      filename = paste0(results_dir, "lmer_significance_heatmap.png"),
      units = "in", dpi = 300,
      height = 0.25 * length(module_order) + 1.5,
      width = 0.6 * length(term_order) + 2.5)

message("Done")
