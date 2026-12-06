suppressMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(multcomp)
})

# Sister script to c2l_downstream_analysis.R: instead of testing C2L
# cell-type abundance (q05_<celltype>) by disease group, tests it by
# within-donor pathology-feature status (pTDP+ vs pTDP-, pGA+ vs pGA-).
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

label_type <- "discrete" # change if wanting to use microglia subtypes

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
# deseq2_by_pathology.R's own pathology comparisons (not the group x
# compartment comparisons in c2l_downstream_analysis.R, which still use
# both regions).
mcx_full <- mcx_full %>% filter(region == "GM")
sc_full <- sc_full %>% filter(region == "GM")

mcx_cells <- colnames(mcx_c2l)[str_starts(colnames(mcx_c2l), "q05")] %>%
  str_remove_all("q05_")

sc_cells <- colnames(sc_c2l)[str_starts(colnames(sc_c2l), "q05")] %>%
  str_remove_all("q05_")

full_by_tissue <- list(mcx = mcx_full, sc = sc_full)
cells_by_tissue <- list(mcx = mcx_cells, sc = sc_cells)

# Define comparisons ---------------------------------------------------------
# Mirrors deseq2_by_pathology.R's own guide table exactly, same reasoning:
# Controls never have pTDP+/pGA+ spots at all (ALS-specific pathology), so
# every comparison here is stratified within one disease group (or the
# merged "both ALS subtypes together" group) rather than fit as a single
# feature*group model across all three groups at once -- confirmed with the
# user rather than assumed, since a pooled model would put Controls'
# complete lack of feature-positive spots directly into the feature*group
# interaction term.
#
# No mcx/sALS/pga row and no sc/pga row at all, same reason
# deseq2_by_pathology.R has none: pGA is C9orf72-repeat-expansion-specific
# pathology, so sALS donors aren't expected to have it, and there's no
# sc_pga Halo annotation category yet.
guide <- tibble(
  tissues = c("mcx", "sc", "mcx", "sc", "mcx", "mcx", "sc"),
  groups = list(c("sALS"), c("sALS"), c("C9orf72"), c("C9orf72"), c("C9orf72"),
               c("sALS", "C9orf72"), c("sALS", "C9orf72")),
  group_label = c("sALS", "sALS", "C9orf72", "C9orf72", "C9orf72",
                  "ALS_merged", "ALS_merged"),
  features = c("ptdp", "ptdp", "ptdp", "ptdp", "pga", "ptdp", "ptdp")
) %>%
  mutate(file = paste0(features, "_", tissues, "_", group_label))

# Mixed model per (guide row x cell type) ------------------------------------
# log1p(total_estimated_cells_q05) covariate carried over from
# c2l_downstream_analysis.R for the same reason: controls for a spot's
# overall cellularity so the feature effect isn't confounded with it --
# arguably even more directly relevant here, since a pathological
# aggregate's local presence plausibly correlates with local tissue
# density/degeneration on its own.
#
# (1 | sample), not (1 | sample/code) -- every guide row is single-tissue,
# and per the user, a donor contributes only one section per tissue (the
# cross-tissue nesting in c2l_downstream_analysis.R's shared-cell loop is
# only needed because a donor can contribute sections from BOTH tissues
# there; that doesn't apply to any comparison here).
#
# Unlike deseq2_by_pathology.R's pseudobulk design (~ sample + feature,
# which needs every retained donor to contribute both feature levels or
# the model matrix becomes rank-deficient), sample here is a RANDOM
# intercept, not a fixed blocking factor -- a donor contributing spots of
# only one feature status is not a problem for the mixed model the way it
# is for DESeq2's fixed-effect design, so there's no equivalent donor-
# dropping step here.
#
# Growable named lists (not pre-sized vectors like
# c2l_downstream_analysis.R's fit/emm/stats) -- the inner loop's length
# varies by guide row (mcx vs sc have different cell-type counts), so
# there's no single n_tests to pre-size against.
fit <- list()
emm <- list()
stats <- list()
joint_tests_list <- list()

for (i in seq_len(nrow(guide))) {

  tissue <- guide$tissues[i]
  feature_col <- guide$features[i]
  cells <- cells_by_tissue[[tissue]]

  message(paste0(feature_col, " in ", tissue, " (", guide$group_label[i], ")"))

  sub <- full_by_tissue[[tissue]] %>%
    filter(group %in% guide$groups[[i]]) %>%
    dplyr::rename("feature" = feature_col) %>%
    mutate(feature = factor(feature, levels = c(FALSE, TRUE)))

  message(paste0("  ", sum(sub$feature == "TRUE"), " feature-positive / ",
                 sum(sub$feature == "FALSE"), " feature-negative spots"))

  for (cell in cells) {

    key <- paste0(guide$file[i], "_", cell)
    message(paste0("  ", cell))

    cols <- c("sample", "feature", "total_estimated_cells_q05", paste0("q05_", cell))

    tab <- sub %>%
      dplyr::select(all_of(cols))

    formula <- as.formula(paste0("log1p(q05_", cell, ") ~ feature + log1p(total_estimated_cells_q05) + (1 | sample)"))

    # One cell type failing to converge (or erroring outright, e.g. a
    # cell type with near-zero abundance in this stratum) shouldn't kill
    # every other cell type's fit.
    tryCatch({

      fit[[key]] <- lmerTest::lmer(formula,
                                   data = tab)

      suppressMessages({
        jt <- joint_tests(fit[[key]])
        print(jt)

        emm[[key]] <- emmeans(fit[[key]], pairwise ~ feature)
      })

      jt_df <- as.data.frame(jt)

      joint_tests_list[[key]] <- jt_df %>%
        mutate(cell = cell,
               tissue = tissue,
               feature_tested = feature_col,
               group_label = guide$group_label[i])

      stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
        mutate(.group = str_remove_all(.group, " ")) %>%
        mutate(cell = cell,
               tissue = tissue,
               feature_tested = feature_col,
               group_label = guide$group_label[i])

    }, error = function(e) {
      message(paste0("    Skipping ", cell, " -- lmer/emmeans failed: ",
                     conditionMessage(e)))
    })
  }
}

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
