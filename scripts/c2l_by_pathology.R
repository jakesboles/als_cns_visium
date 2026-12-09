suppressMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(multcomp)
})

# Sister script to c2l_downstream_analysis.R: same per-spot `q05_<celltype>`
# mixed-model machinery, but tests pathology-feature status (pTDP+/-,
# pGA+/-) instead of disease group. Two independent analyses, not a single
# unified one -- see each section below for why.
#
# emm_options(lmerTest.limit = Inf) carried over from that script for the
# same reason -- with thousands of spots per model, emmeans::joint_tests()
# silently falls back to asymptotic (df2 = Inf) inference above its
# hard-coded 3000-observation default, regardless of fitting with
# lmerTest::lmer(). See that script's own header for the full root-cause
# writeup (confirmed directly against emmeans's source) -- not repeated
# here.
emm_options(lmerTest.limit = Inf)

setwd("/projects/b1169/boles/als_cns_visium")

results_root <- "results/07_c2l"
results_out <- paste0(results_root, "/analysis/")
dir.create(results_out,
           showWarnings = F,
           recursive = T)

label_type <- "microglia_subtypes" # change if wanting to use microglia subtypes

# Load C2L metadata + Seurat metadata, same pattern as
# c2l_downstream_analysis.R -------------------------------------------------

mcx_c2l <- read.csv(paste0(results_root, "/mcx_", label_type, "/c2l_spot_metadata.csv"),
                    row.names = 1) %>%
  dplyr::select(-matches("q0001|q95|q50"))

sc_c2l <- read.csv(paste0(results_root, "/sc_", label_type, "/c2l_spot_metadata.csv"),
                   row.names = 1) %>%
  dplyr::select(-matches("q0001|q95|q50"))

mcx_meta <- read.csv("data/06_c2l_object_prep/mcx_spatial_cell_metadata.csv",
                     row.names = 1) %>%
  rownames_to_column("barcode")

sc_meta <- read.csv("data/06_c2l_object_prep/sc_spatial_cell_metadata.csv",
                    row.names = 1) %>%
  rownames_to_column("barcode")

# Joined explicitly by barcode rather than cbind()'d positionally -- same
# reasoning as c2l_downstream_analysis.R's own fix.
mcx_full <- inner_join(mcx_meta, mcx_c2l %>% rownames_to_column("barcode"), by = "barcode")
message(paste0(nrow(mcx_full), " of ", nrow(mcx_meta), " mcx spots matched to C2L predictions"))

sc_full <- inner_join(sc_meta, sc_c2l %>% rownames_to_column("barcode"), by = "barcode")
message(paste0(nrow(sc_full), " of ", nrow(sc_meta), " sc spots matched to C2L predictions"))

# GM only, everywhere -- per explicit request, same WM-exclusion as
# deseq2_by_pathology.R's own pathology comparisons.
mcx_full <- mcx_full %>% filter(region == "GM")
sc_full <- sc_full %>% filter(region == "GM")

# Same shared/unique cell-type split as c2l_downstream_analysis.R, and for
# the same reason: a cell type only present in one tissue's reference has
# no cross-tissue comparison to make, so it can't carry a `tissue` term.
mcx_cells <- colnames(mcx_c2l)[str_starts(colnames(mcx_c2l), "q05")] %>%
  str_remove_all("q05_")

sc_cells <- colnames(sc_c2l)[str_starts(colnames(sc_c2l), "q05")] %>%
  str_remove_all("q05_")

shared_cells <- intersect(mcx_cells, sc_cells)
mcx_unique_cells <- setdiff(mcx_cells, sc_cells)
sc_unique_cells <- setdiff(sc_cells, mcx_cells)

fit <- list()
emm <- list()
stats <- list()
joint_tests_list <- list()

# ===========================================================================
# pTDP: both tissues, ALS subtypes kept separate, Controls excluded --------
# ===========================================================================
# Controls have zero pTDP+ spots at all (pTDP-43 pathology is ALS-specific),
# so they can't enter a model where `ptdp` is a fixed effect -- group here
# is {sALS, C9orf72} only, confirmed with the user rather than assumed.
# Kept as two distinct levels (not merged into one "ALS" group) so
# tissue*group*ptdp can actually ask whether the pTDP effect differs by
# ALS subtype, not just by tissue.

mcx_ptdp <- mcx_full %>%
  filter(group %in% c("sALS", "C9orf72")) %>%
  mutate(group = factor(group, levels = c("sALS", "C9orf72")),
         ptdp = factor(ptdp, levels = c(FALSE, TRUE)))

sc_ptdp <- sc_full %>%
  filter(group %in% c("sALS", "C9orf72")) %>%
  mutate(group = factor(group, levels = c("sALS", "C9orf72")),
         ptdp = factor(ptdp, levels = c(FALSE, TRUE)))

# Shared cells: full tissue*group*ptdp model ---------------------------------
# (1 | sample/code), not (1 | sample) -- a donor can contribute sections
# from both tissues here, same reasoning as c2l_downstream_analysis.R's own
# shared-cell loop.

for (cell in shared_cells) {

  key <- paste0("ptdp_shared_", cell)
  message(paste0("ptdp (shared, both tissues): ", cell))

  cols <- c("code", "sample", "tissue", "group", "ptdp", "total_estimated_cells_q05", paste0("q05_", cell))

  tab <- rbind(mcx_ptdp %>% dplyr::select(all_of(cols)),
               sc_ptdp %>% dplyr::select(all_of(cols)))

  formula <- as.formula(paste0("log1p(q05_", cell, ") ~ tissue * group * ptdp + log1p(total_estimated_cells_q05) + (1 | sample/code) + (1 | sample:code:ptdp)"))

  # This is a saturated 2(tissue) x 2(group) x 2(ptdp) model -- a sparse
  # cell of that design (e.g. few sc/C9orf72/pTDP+ spots) can fail to
  # converge for a given cell type without that being a problem with any
  # other cell type's fit, so each one is caught and skipped rather than
  # killing the whole run.
  tryCatch({

    fit[[key]] <- lmerTest::lmer(formula, data = tab)

    suppressMessages({
      jt <- joint_tests(fit[[key]])
      print(jt)

      emm[[key]] <- emmeans(fit[[key]], pairwise ~ ptdp | tissue * group)
    })

    jt_df <- as.data.frame(jt)

    joint_tests_list[[key]] <- jt_df %>%
      mutate(cell = cell, feature = "ptdp", cell_scope = "shared")

    stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = cell, feature = "ptdp", cell_scope = "shared")

  }, error = function(e) {
    message(paste0("  Skipping ", cell, " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

# MCX-unique / SC-unique cells: no tissue term possible ----------------------
# (1 | sample) -- single tissue, and per the user, a donor contributes
# only one section per tissue, so there's no section-within-donor
# replication to nest here (same reasoning as c2l_downstream_analysis.R's
# own tissue-unique-cell loops).

for (tissue_name in c("mcx", "sc")) {

  tissue_cells <- if (tissue_name == "mcx") mcx_unique_cells else sc_unique_cells
  tissue_tab_full <- if (tissue_name == "mcx") mcx_ptdp else sc_ptdp

  for (cell in tissue_cells) {

    key <- paste0("ptdp_", tissue_name, "_unique_", cell)
    message(paste0("ptdp (", tissue_name, "-unique): ", cell))

    cols <- c("sample", "group", "ptdp", "total_estimated_cells_q05", paste0("q05_", cell))

    tab <- tissue_tab_full %>% dplyr::select(all_of(cols))

    formula <- as.formula(paste0("log1p(q05_", cell, ") ~ group * ptdp + log1p(total_estimated_cells_q05) + (1 | sample) + (1 | sample:ptdp)"))

    tryCatch({

      fit[[key]] <- lmerTest::lmer(formula, data = tab)

      suppressMessages({
        jt <- joint_tests(fit[[key]])
        print(jt)

        emm[[key]] <- emmeans(fit[[key]], pairwise ~ ptdp | group)
      })

      jt_df <- as.data.frame(jt)

      joint_tests_list[[key]] <- jt_df %>%
        mutate(cell = cell, feature = "ptdp", cell_scope = paste0(tissue_name, "_unique"))

      stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
        mutate(.group = str_remove_all(.group, " ")) %>%
        mutate(cell = cell, feature = "ptdp", cell_scope = paste0(tissue_name, "_unique"))

    }, error = function(e) {
      message(paste0("  Skipping ", cell, " -- lmer/emmeans failed: ",
                     conditionMessage(e)))
    })
  }
}

# ===========================================================================
# pGA: MCX only, C9orf72 only -- a separate, simpler topic -----------------
# ===========================================================================
# No sc_pga Halo annotation category yet, and pGA (poly-GA) is specific to
# the C9orf72 repeat expansion, so sALS/Control donors aren't expected to
# have pGA pathology to compare at all -- restricting to mcx + C9orf72
# leaves no tissue or group variation to model, so this is just a plain
# feature comparison, not a 3-way design.

mcx_pga <- mcx_full %>%
  filter(group == "C9orf72") %>%
  mutate(pga = factor(pga, levels = c(FALSE, TRUE)))

for (cell in mcx_cells) {

  key <- paste0("pga_mcx_", cell)
  message(paste0("pga (mcx, C9orf72 only): ", cell))

  cols <- c("sample", "pga", "total_estimated_cells_q05", paste0("q05_", cell))

  tab <- mcx_pga %>% dplyr::select(all_of(cols))

  formula <- as.formula(paste0("log1p(q05_", cell, ") ~ pga + log1p(total_estimated_cells_q05) + (1 | sample) + (1 | sample:pga)"))

  tryCatch({

    fit[[key]] <- lmerTest::lmer(formula, data = tab)

    suppressMessages({
      jt <- joint_tests(fit[[key]])
      print(jt)

      emm[[key]] <- emmeans(fit[[key]], pairwise ~ pga)
    })

    jt_df <- as.data.frame(jt)

    joint_tests_list[[key]] <- jt_df %>%
      mutate(cell = cell, feature = "pga", cell_scope = "mcx_only")

    stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = cell, feature = "pga", cell_scope = "mcx_only")

  }, error = function(e) {
    message(paste0("  Skipping ", cell, " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

# Save ------------------------------------------------------------------

saveRDS(fit,
        file = paste0(results_out, "lmer_fits_by_pathology.rds"))
saveRDS(emm,
        file = paste0(results_out, "lmer_emm_by_pathology.rds"))

stats_df <- list_rbind(compact(stats))

write.csv(stats_df,
          file = paste0(results_out, "lmer_group_comparisons_by_pathology.csv"),
          row.names = F)

# neg_log10_p: same reasoning as c2l_downstream_analysis.R's own addition
# -- with this many spots, joint_tests()'s p.value can underflow to
# exactly 0 in double precision for a large enough F-statistic, a real
# floating-point floor in pf()'s own computation, not a write.csv
# formatting issue. Computed directly from the already-saved
# F.ratio/df1/df2 via pf(..., log.p = TRUE), which stays finite past that
# underflow point.
joint_tests_df <- list_rbind(compact(joint_tests_list)) %>%
  dplyr::rename("term" = "model term") %>%
  mutate(neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10))

write.csv(joint_tests_df,
          file = paste0(results_out, "lmer_joint_tests_combined_by_pathology.csv"),
          row.names = F)
