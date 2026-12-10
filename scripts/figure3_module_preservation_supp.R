# FIRST-PASS supplemental figure summarizing scRNAseq-microglia <->
# Visium module preservation, explicitly a rough starting point per
# user request ("start here and we'll edit bit by bit"), not a
# finished deliverable -- modeled on als_cns_scrnaseq's most recent
# bipartite-module figure, r_scripts/figure2_microglia-
# muscle_module_preservation_supp.R, which pairs two independently-
# fit co-expression networks by gene overlap (one-sided Fisher test,
# BH-adjusted) and renders the overlap as a bipartite graph: modules
# from one network on the left, the other on the right, edges sized by
# overlap odds ratio, nodes filled by each module's own disease-effect
# t-statistic from a cached per-module lmer() fit.
#
# What's genuinely analogous here vs. what had to be adapted, since
# this project has no equivalent of that script's 5-network comparison
# matrix (there's only one native Visium network to compare against):
#
# - "Left" network: the scRNAseq sibling repo's own microglial consensus
#   WGCNA modules (gene membership from als_cns_scrnaseq/results/
#   wgcna_consensus/Microglia/modules.csv, same absolute cross-repo
#   path wgcna_scnrnaseq_module_scores.R already reads). "Right"
#   network: this project's own Visium consensus WGCNA modules
#   (results/wgcna_consensus/modules.csv). Only one pair, since
#   there's only one native Visium network to compare against -- unlike
#   the sibling script's 5-network grid, there's no split-tile
#   preservation heatmap here, just the one bipartite map.
# - Gene-overlap edges translate directly: one-sided Fisher test (H1:
#   more overlap than chance) per (left module, right module) pair,
#   universe = genes present in both module tables (grey included, same
#   as the template), BH-adjusted across all pairs in the map.
# - Preservation-based edge linetype DOES apply here, corrected after
#   initially assuming (wrongly) that no NetRep run existed for this
#   pair: scripts/wgcna_module_preservation_with_scrna.R (SLURM array
#   via jobs/wgcna_module_preservation_with_sc.sh +
#   wgcna_module_preservation_with_sc_params.txt) already ran
#   NetRep::ModulePreservationNetRep() between this project's own
#   Visium consensus network and the sc repo's Microglia consensus
#   network, in BOTH directions, saving results/wgcna_cross_modality/
#   pvals_<ref>_into_<query>.csv (+ an observed_*.csv counterpart) per
#   direction. The direction this figure needs -- are the LEFT
#   network's (sc Microglia's) modules preserved when tested against
#   the RIGHT network's (Visium's) data -- is params.txt's row 2
#   (name1 = "Microglia", name2 = "spatial"), i.e.
#   results/wgcna_cross_modality/pvals_Microglia_into_spatial.csv. The
#   reverse direction (pvals_spatial_into_Microglia.csv, Visium modules
#   tested in the sc microglia data) also exists but isn't used here --
#   this bipartite map is oriented left-to-right, not symmetric.
#   preservation_rule/preservation_adjust below reuse the template's own
#   two settings/definitions verbatim ("max" = NetRep's own
#   recommendation, a module counts as preserved only if every one of
#   its 7 preservation statistics passes; BH-adjusted within this one
#   pairing) rather than introducing a third option.
# - Node fill (disease-effect t-statistic, sALS/C9orf72 vs. Control)
#   is NOT computed the same way for both sides, because the two
#   module score tables these modules come from differ in one important
#   way: unlike the template (where every network's own LMM used that
#   network's own native cell population), the LEFT network's scores
#   here (results/wgcna_cross_modality/module_scores_ucell.csv, from
#   wgcna_scnrnaseq_module_scores.R) are the sc microglial modules'
#   genes scored ON VISIUM SPOTS, not on the sc repo's own single cells
#   -- i.e. both "networks" being compared are ultimately evaluated on
#   the SAME underlying Visium spot population, just with two different
#   gene-set definitions (one externally defined from scRNAseq, one
#   natively discovered in this project's own data). That's actually
#   the point of a module-PRESERVATION figure (does an externally
#   defined program still show a spatial/disease signal when scored on
#   this project's own spots?), so the LEFT network's LMM uses the
#   cross-modality score table + this project's own compartment
#   structure, not anything from the sc repo's native brain/spinal-cord
#   LMM. For the RIGHT network (this project's own native Visium
#   modules), the per-module lmer() fits ALREADY EXIST --
#   wgcna_consensus_analysis.R already fit and saved
#   data/wgcna_consensus/lmer_fits.rds with this exact formula, so
#   those are read back and reused rather than refit from scratch (same
#   "fit once" spirit as the template's own caching, just reusing an
#   existing cache instead of building a new one). Only the LEFT
#   network's fits are new work for this script.
# - Both LMMs (existing and newly-fit) use the identical formula
#   wgcna_consensus_analysis.R already established for this project's
#   consensus WGCNA: active_module ~ group * compartment +
#   (1 | sample/code) + (1 | sample:compartment), restricted to
#   region %in% c("GM", "WM") (the domain the Visium consensus network
#   itself was built on). This is a reused, not a new, modeling
#   decision. UPDATED alongside wgcna_consensus_analysis.R, per explicit
#   user request for one consistent modeling approach throughout the
#   project: both the formula's (1 | sample:compartment) term and the
#   lmerTest::lmer()/emm_options(lmerTest.limit = Inf) switch below are
#   mirrored from that script (which itself now mirrors
#   c2l_downstream_analysis.R -- see each script's own header for the
#   full chain). The RIGHT network's fits are read back from
#   wgcna_consensus_analysis.R's own already-updated lmer_fits.rds, so
#   they automatically carry this change; only the LEFT network's
#   fit_module() needed editing directly, below.
# - STALE-CACHE RISK, flagged rather than silently handled: this script
#   caches its own fit results to data_dir/module_preservation_lmm.csv
#   and .../module_preservation_joint_tests.csv (see the file.exists()
#   check below) and reuses them on a rerun rather than refitting. Any
#   copy of those two files already on disk from BEFORE this formula/
#   lmerTest change was made reflects the OLD (plain lme4::lmer(), no
#   Satterthwaite) fit and will be silently reused as-is -- this script
#   has no version-tagging on that cache to detect the mismatch. Delete
#   both files before the next real run if they predate this change.
# - "ALS-associated" = joint_tests() omnibus "group" term, BH-adjusted
#   within each network, same definition as the template; used only to
#   bold module labels here, not to filter them out.
# - No renamed/aliased module labels (the template's figure2_wgcna_viz.R-
#   matched "ALS module 1/2" naming) -- this is a first pass, so module
#   labels are just their plain hdWGCNA color names.
#
# NO LONGER "interactive, cheap" -- this used to be true (plain
# lme4::lmer(), no Satterthwaite), but now that fit_module() also raises
# emm_options(lmerTest.limit = Inf) (see above), the LEFT network's
# fresh per-module fits go through the same expensive real Satterthwaite
# computation c2l_downstream_analysis.R needed a batch job for, on a
# comparable spot count. See jobs/figure3_module_preservation_supp.sh
# (new wrapper added alongside this change, same starting-point sizing
# as jobs/c2l_downstream_analysis.sh/jobs/wgcna_consensus_analysis.sh,
# not independently measured). Everything else here (gene overlap,
# NetRep preservation read, the bipartite plot itself) is still cheap.

suppressMessages({
  library(tidyverse)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(scales)
})

# emm_options(lmerTest.limit = Inf): same fix as c2l_downstream_
# analysis.R/wgcna_consensus_analysis.R -- without this, emmeans falls
# back to asymptotic (df2 = Inf) inference above 3000 observations per
# model regardless of fitting with lmerTest::lmer(), which (per the
# eta-squared-collapse reasoning documented in both of those scripts'
# own headers) would make this script's own joint_tests() p-values --
# the als_status BH-adjusted bolding call below -- unreliable the same
# way, even though the raw per-contrast t-statistics driving node fill
# aren't themselves computed from df2.
emm_options(lmerTest.limit = Inf)

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

plots_dir <- "figures/supp5/"
dir.create(plots_dir, recursive = T, showWarnings = F)

data_dir <- "results/wgcna_cross_modality/"

alpha <- 0.05

# NetRep preservation settings -- see header note above; reused verbatim
# from the template rather than redesigned.
preservation_rule <- "max"
preservation_adjust <- "BH"
preservation_file <- "results/wgcna_cross_modality/pvals_Microglia_into_spatial.csv"

# Networks ------------------------------------------------------------------
# left = scRNAseq sibling repo's microglial consensus modules, scored on
# this project's own Visium spots (wgcna_scnrnaseq_module_scores.R's
# output); right = this project's own native Visium consensus WGCNA
# modules (wgcna_consensus.R's output). See header note above for why
# node-fill LMMs are fit differently for the two sides despite using the
# same formula.

networks <- list(
  microglia_sc_consensus = list(
    modules_file = "/projects/b1169/boles/als_cns_scrnaseq/results/wgcna_consensus/Microglia/modules.csv",
    scores_file = "results/wgcna_cross_modality/module_scores_ucell.csv",
    existing_fits_file = NA, # real bug fix -- this was a bare empty argument
    # (`existing_fits_file = ,`), which is a genuine syntax error in a
    # list() call (R evaluates list() arguments, and an empty one raises
    # "argument is empty"/"missing, with no default" -- unlike alist()'s
    # deliberate missing-argument support). Found while editing this
    # list for the lmerTest change below; not something this session
    # introduced (the file had already changed on disk since this
    # session last read it), restored to NA to match
    # !is.na(net_info$existing_fits_file) immediately below, which
    # already expects exactly this sentinel for "no existing fit, fit
    # fresh."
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

# Per-module disease LMMs ----------------------------------------------------
# active_module ~ group * compartment + (1 | sample/code), restricted to
# region %in% c("GM", "WM") -- wgcna_consensus_analysis.R's own formula,
# reused rather than redesigned (see header note above). visium_consensus
# reuses that script's already-fit, already-saved models instead of
# refitting; microglia_sc_consensus has no equivalent saved fit anywhere,
# so it's fit fresh here, cached to plots_dir so repeat runs of this
# script don't refit it.

lmm_file <- paste0(data_dir, "module_preservation_lmm.csv")
joint_file <- paste0(data_dir, "module_preservation_joint_tests.csv")

fit_module <- function(df){
  # lmerTest::lmer(), not plain lme4::lmer(), + the added
  # (1 | sample:compartment) term -- matches wgcna_consensus_analysis.R's
  # own updated formula exactly (see header note above for the full
  # reasoning chain back to c2l_downstream_analysis.R).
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

      # Reuse wgcna_consensus_analysis.R's already-fit models rather than
      # refitting an identical formula on the same data.
      fits <- readRDS(net_info$existing_fits_file)

      for (module in names(fits)){
        if (is.null(fits[[module]])) next # that script's own tryCatch() skip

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

# ALS-associated = joint_tests() omnibus "group" term, BH within network --
# used only to bold module labels below, not to filter modules out.

als_status <- joint_df %>%
  filter(term == "group") %>%
  group_by(network) %>%
  mutate(padj = p.adjust(p.value, method = "BH")) %>%
  group_by(network, module) %>%
  summarize(als = any(padj < alpha), .groups = "drop")

# Gene overlap between module sets -------------------------------------------
# One-sided Fisher test (more overlap than chance), universe = genes
# present in both networks' own module tables (grey included in the
# universe, dropped only when listing which modules get a node below) --
# same mechanics as the template's overlap_test().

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

# NetRep preservation calls -------------------------------------------------
# Real preservation statistics from wgcna_module_preservation_with_scrna.R's
# already-run NetRep comparison (see header note above) -- not a gap, this
# session initially assumed wrongly. Module names in this file are the
# reference's (left network's, "Microglia") own hdWGCNA colors, joining
# directly onto edges$module_l.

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

# Bipartite module map --------------------------------------------------------
# Node order: left by mean ALS t (strongest on top); right by the
# weighted-mean height of the left modules it overlaps, unconnected
# modules last -- same layout logic as the template.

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
