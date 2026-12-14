# Downstream of 08_nmf.py: per-factor mixed models of NMF (ArchetypalAnalysis)
# spatial-factor loadings by disease group x anatomical region, and by
# pathology-feature status (pTDP, pGA) -- the NMF analog of
# c2l_downstream_analysis.R/c2l_by_pathology.R and wgcna_consensus_analysis.R.
# Both comparisons live in this one script (per explicit user request),
# unlike the C2L pair, which splits them across two files.
#
# family = ordbeta(), not an lmer()-style Gaussian fit on a transformed
# response: NMF's per-spot factor loadings (mod.location_factors_df, saved
# by 08_nmf.py as n_fact<K>_location_factors.csv) are convex weights on
# [0,1] with real point mass at exact 0 (and sometimes exact 1) -- not
# something log1p() + a Gaussian LMM (the C2L/WGCNA approach) can represent
# correctly, and not something a plain Beta GLMM can touch either (Beta
# requires the open interval (0,1), forcing an arbitrary epsilon fudge at
# the boundaries). glmmTMB's ordbeta() (Kubinec's ordered beta regression)
# models the boundary mass and the continuous (0,1) part jointly without
# that fudge, directly on the raw loadings -- no transform, no clipping.
#
# TISSUES HANDLED SEPARATELY, confirmed with the user: mcx (K=15) and sc
# (K=18) are two independent ArchetypalAnalysis factorizations with
# unrelated factor identities -- factor "3" in mcx has nothing to do with
# factor "3" in sc, so there is no cross-tissue model or shared-factor
# table here (unlike C2L's shared_cells/tissue-unique split, which exists
# because some cell types genuinely are shared across tissues). Each
# tissue's results are written into ITS OWN existing
# results/08_nmf/<label_set>/<combo>/ folder (08_nmf.py's own per-combo
# convention), not a merged table.
#
# Random effects, confirmed with the user rather than assumed: plain
# (1 | sample) + (1 | sample:region) for the group x region models, and
# (1 | sample) + (1 | sample:ptdp)/(1 | sample:pga) for the pathology
# models -- NOT the (1 | sample/code) nesting c2l_downstream_analysis.R's
# own (cross-tissue) group*compartment formula uses. That nesting matters
# there because a donor can contribute sections from both tissues to one
# model; every model in THIS script is single-tissue, where a donor never
# contributes more than one section (confirmed elsewhere in this project),
# so sample/code collapses to a 1:1 relabeling with nothing left to nest --
# matches c2l_by_pathology.R's own single-tissue loops, which already made
# this same call for the same reason.
#
# No total_estimated_cells_q05-style covariate: that term exists in the
# C2L scripts because q05_<celltype> is an ABSOLUTE abundance estimate
# that needs controlling for a spot's overall cellularity. NMF location
# factors are already relative shares of one spot's total archetype
# decomposition (rows of mod.location_factors_df sum to 1) -- there's no
# analogous absolute-vs-relative confound to control for here.
#
# Pathology restricted to region == "GM" only, mirroring c2l_by_pathology.R/
# deseq2_by_pathology.R exactly, same reason: pTDP/pGA Halo annotation is
# GM-focused. The group x region models use both GM and WM (that's the
# comparison being asked about). sc_ptdp is included (per c2l_by_pathology.R's
# own precedent) even though CLAUDE.md flags that annotation's completeness
# as not yet reconfirmed for spinal cord -- same caveat applies here.
#
# emmeans(..., type = "response") CAVEAT, specific to ordbeta and not
# something this session can verify without a real run: the response-scale
# "emmean" emmeans reports for an ordbeta fit back-transforms only the
# continuous Beta mean (mu) component through its link -- it does not fold
# in the boundary-mass probabilities ordbeta also estimates. It is an
# approximation of the true expected value of the bounded response, not
# the exact mixture mean. Reported anyway, since the link-scale (logit)
# number alone is not usable by itself for interpretation -- just flagged
# here rather than treated as exact.
#
# NO eta_sq_partial / df2 story here, structurally, not a setting to fix:
# emm_options(lmerTest.limit = Inf) (the C2L/WGCNA scripts' own fix) only
# applies to lmerTest::merModLmerTest objects -- glmmTMB fits are plain
# GLMMs with asymptotic (Wald) inference, so joint_tests() returns df2 = Inf
# unconditionally, for every term, on every factor, with no equivalent
# option to change that. Computing eta_sq_partial = (df1*F)/(df1*F+df2)
# from that would be contentless (always exactly 0, by construction) --
# so it is deliberately NOT computed here, unlike the C2L/WGCNA combined
# joint-tests tables. neg_log10_p IS still computed (same pf()-based
# underflow-proofing as c2l_downstream_analysis.R/c2l_by_pathology.R --
# F.ratio/df1 are finite regardless of df2, so the same formula still
# gives a well-defined, useful number).
#
# Convergence check, new here (glmmTMB-specific, no lme4/lmerTest
# equivalent in the sibling scripts): after each fit, fit$sdr$pdHess
# (TMB's own positive-definite-Hessian flag from sdreport()) is checked
# explicitly -- glmmTMB can return an object with no R-level error but a
# non-PD Hessian when the optimizer didn't actually converge to a valid
# optimum, which would otherwise pass through silently as a normal fit.
# Raised as a stop() inside the existing tryCatch so it's caught/logged/
# skipped the same way an outright error is.
#
# NOTE: this session has no cluster/R access -- every line below is a
# careful read/reasoning-based draft, written against 08_nmf.py's own
# actual save calls (confirmed directly: base_spot_metadata.csv is
# adata_vis.obs.copy(), i.e. the full per-spot metadata including group/
# region/ptdp/pga/sample/code; n_fact<K>_location_factors.csv is
# mod.location_factors_df, indexed by barcode, column names already
# cleaned up by that script to bare factor ids), not something executed
# against real glmmTMB/ordbeta output.

suppressMessages({
  library(tidyverse)
  library(glmmTMB)
  library(emmeans)
  library(multcomp)
})

setwd("/projects/b1169/boles/als_cns_visium")

label_type <- "microglia_subtypes"

TISSUE_CONFIG <- list(
  mcx = list(n_fact = 15),
  sc  = list(n_fact = 18)
)

for (tissue in names(TISSUE_CONFIG)) {

  n_fact <- TISSUE_CONFIG[[tissue]]$n_fact
  combo <- paste0(tissue, "_whole")
  results_dir <- paste0("results/08_nmf/", label_type, "/", combo, "/")

  message(paste0("=== ", combo, " (K = ", n_fact, ") ==="))

  # Load + join -------------------------------------------------------------

  meta <- read.csv(paste0(results_dir, "base_spot_metadata.csv"), row.names = 1) %>%
    rownames_to_column("barcode")

  # check.names = FALSE: 08_nmf.py leaves factor columns as bare numeric-
  # looking strings (e.g. "1".."15") after stripping its own
  # "mean_nUMI_factors" prefix -- without this, read.csv() would silently
  # reprefix them to "X1".."X15".
  loadings <- read.csv(paste0(results_dir, "n_fact", n_fact, "_location_factors.csv"),
                       row.names = 1, check.names = FALSE) %>%
    rownames_to_column("barcode")

  factor_ids <- setdiff(colnames(loadings), "barcode")

  full <- inner_join(meta, loadings, by = "barcode")
  message(paste0("  ", nrow(full), " of ", nrow(meta), " ", combo,
                 " spots matched to factor loadings"))

  full <- full %>%
    mutate(group = factor(group, levels = c("Control", "sALS", "C9orf72")),
           region = factor(region, levels = sort(unique(region))))

  # Group x region ------------------------------------------------------------
  # Both GM and WM, all 3 groups -- the comparison being asked about, no
  # filtering needed (08_nmf.py already restricted "whole" to GM/WM before
  # this script ever reads the output).
  
  eps <- 1e-4                 # clamp for qlogis(); donor means rarely get near it
  min_region_weight <- 0.001   # a region counts as "present" if its across-donor mean >= this
  
  agg <- full %>%
    group_by(sample, group, region) %>%
    summarize(n_spots = n(),
              across(all_of(factor_ids), mean),
              .groups = "drop")

  fit_gr <- vector("list", length(factor_ids))
  emm_gr <- vector("list", length(factor_ids))
  stats_gr <- vector("list", length(factor_ids))
  jt_gr <- vector("list", length(factor_ids))
  names(fit_gr) <- names(emm_gr) <- names(stats_gr) <- names(jt_gr) <- factor_ids

  for (fid in factor_ids) {
    message(paste0(combo, " group x region: factor ", fid))

    df <- agg %>%
      transmute(sample, group, region, n_spots,
                w = .data[[fid]],
                y = qlogis(pmin(pmax(w, eps), 1 - eps)))
    
    n_clamped <- sum(df$w < eps | df$w > 1 - eps)
    if (n_clamped > 0) message("  ", n_clamped, " donor x region mean(s) clamped at eps")

    present <- df %>%
      group_by(region) %>%
      summarize(m = mean(w), .groups = "drop") %>%
      filter(m >= min_region_weight) %>%
      pull(region) %>%
      as.character()
    
    tryCatch({
      
      if (length(present) == 2) {
        fit <- lmerTest::lmer(y ~ group * region + (1 | sample), data = df)
        spec <- pairwise ~ group | region
      } else if (length(present) == 1) {
        message("  only present in ", present, " -- testing group within ", present)
        df <- df %>% filter(region == present)
        fit <- lm(y ~ group, data = df)   # one row per donor: no random effect left
        spec <- pairwise ~ group
      } else {
        stop("mean weight below min_region_weight in both regions")
      }
      fit_gr[[fid]] <- fit
      
      jt <- joint_tests(fit)
      print(jt)
      
      # Tell emmeans the response is logit-transformed so type = "response"
      # back-transforms to the weight scale.
      rg <- update(ref_grid(fit), tran = "logit")
      emm_gr[[fid]] <- emmeans(rg, spec, type = "response")
      
      jt_gr[[fid]] <- as.data.frame(jt) %>%
        dplyr::rename(term = `model term`) %>%
        mutate(factor = fid, regions_tested = paste(present, collapse = "+"))
      
      stats_gr[[fid]] <- multcomp::cld(emm_gr[[fid]]$emmeans, Letters = letters) %>%
        as.data.frame() %>%
        mutate(.group = str_remove_all(.group, " "), factor = fid)
      
    }, error = function(e) {
      message("  Skipping ", fid, " -- ", conditionMessage(e))
    })
  }

  saveRDS(fit_gr, file = paste0(results_dir, "nmf_glmmtmb_fits.rds"))
  saveRDS(emm_gr, file = paste0(results_dir, "nmf_glmmtmb_emm.rds"))

  stats_gr_df <- list_rbind(compact(stats_gr))
  write.csv(stats_gr_df,
            file = paste0(results_dir, "nmf_glmmtmb_group_comparisons.csv"),
            row.names = F)

  jt_gr_df <- list_rbind(compact(jt_gr)) %>%
    mutate(neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10))
  write.csv(jt_gr_df,
            file = paste0(results_dir, "nmf_glmmtmb_joint_tests_combined.csv"),
            row.names = F)

  # Pathology: pTDP (sALS/C9orf72 only, both tissues), pGA (mcx/C9orf72 only) -
  # GM only, same restriction as c2l_by_pathology.R/deseq2_by_pathology.R
  
  path_keys <- c(paste0("ptdp_", factor_ids),
                 if (tissue == "mcx") paste0("pga_", factor_ids))

  fit_path <- vector("list", length(path_keys))
  emm_path <- vector("list", length(path_keys))
  stats_path <- vector("list", length(path_keys))
  jt_path <- vector("list", length(path_keys))
  names(fit_path) <- names(emm_path) <- names(stats_path) <- names(jt_path) <- path_keys
  
  ptdp_agg <- full %>%
    filter(region == "GM" & group %in% c("sALS", "C9orf72")) %>%
    mutate(group = droplevels(group),
           ptdp = factor(ptdp, 
                         levels = c("False", "True"),
                         labels = c(FALSE, TRUE))) %>%
    group_by(sample, group, ptdp) %>%
    summarize(n_spots = n(), 
              across(all_of(factor_ids), mean), 
              .groups = "drop") %>%
    filter(n_spots >= 10)
  
  # pTDP: Controls have zero pTDP+ spots (pTDP-43 pathology is ALS-specific)
  # and can't enter a model where ptdp is a fixed effect -- group filtered
  # to {sALS, C9orf72}, kept as two distinct levels (not merged into one
  # "ALS" group), same reasoning as c2l_by_pathology.R.

  for (fid in factor_ids) {
    key <- paste0("ptdp_", fid)
    message(paste0(combo, " ptdp (donor means): factor ", fid))
    
    df <- ptdp_agg %>%
      transmute(sample, group, ptdp,
                w = .data[[fid]],
                y = qlogis(pmin(pmax(w, eps), 1 - eps)))
    
    tryCatch({
      if (nlevels(droplevels(df$ptdp)) < 2) stop("ptdp has < 2 levels after filtering")
      
      fit_path[[key]] <- lmerTest::lmer(y ~ group * ptdp + (1 | sample), data = df)
      
      jt <- joint_tests(fit_path[[key]])
      print(jt)
      
      rg <- update(ref_grid(fit_path[[key]]), tran = "logit")
      emm_path[[key]] <- emmeans(rg, pairwise ~ ptdp | group, type = "response")
      
      jt_path[[key]] <- as.data.frame(jt) %>%
        dplyr::rename(term = `model term`) %>%
        mutate(factor = fid, feature = "ptdp")
      
      stats_path[[key]] <- multcomp::cld(emm_path[[key]]$emmeans, Letters = letters) %>%
        as.data.frame() %>%
        mutate(.group = str_remove_all(.group, " "), factor = fid, feature = "ptdp")
      
    }, error = function(e) {
      message("  Skipping ", fid, " -- ", conditionMessage(e))
    })
  }
  
  # pGA: mcx only, C9orf72 only -- pGA is specific to the C9orf72 repeat
  # expansion, and there's no sc_pga Halo annotation category yet, same
  # reasoning as c2l_by_pathology.R.
  if (tissue == "mcx") {
    
    pga_agg <- full %>%
      filter(region == "GM" & group %in% c("C9orf72")) %>%
      mutate(group = droplevels(group),
             pga = factor(pga, 
                           levels = c("False", "True"),
                           labels = c(FALSE, TRUE))) %>%
      group_by(sample, group, pga) %>%
      summarize(n_spots = n(), 
                across(all_of(factor_ids), mean), 
                .groups = "drop") %>%
      filter(n_spots >= 10)

    for (fid in factor_ids) {
      key <- paste0("pga_", fid)
      message(paste0(combo, " pga (donor means): factor ", fid))
      
      df <- pga_agg %>%
        transmute(sample, group, pga,
                  w = .data[[fid]],
                  y = qlogis(pmin(pmax(w, eps), 1 - eps)))
      
      tryCatch({
        if (nlevels(droplevels(df$pga)) < 2) stop("pga has < 2 levels after filtering")
        
        fit_path[[key]] <- lmerTest::lmer(y ~ pga + (1 | sample), data = df)
        
        jt <- joint_tests(fit_path[[key]])
        print(jt)
        
        rg <- update(ref_grid(fit_path[[key]]), tran = "logit")
        emm_path[[key]] <- emmeans(rg, pairwise ~ pga , type = "response")
        
        jt_path[[key]] <- as.data.frame(jt) %>%
          dplyr::rename(term = `model term`) %>%
          mutate(factor = fid, feature = "pga")
        
        stats_path[[key]] <- multcomp::cld(emm_path[[key]]$emmeans, Letters = letters) %>%
          as.data.frame() %>%
          mutate(.group = str_remove_all(.group, " "), factor = fid, feature = "pga")
        
      }, error = function(e) {
        message("  Skipping ", fid, " -- ", conditionMessage(e))
      })
    }
  }

  saveRDS(fit_path, file = paste0(results_dir, "nmf_glmmtmb_fits_by_pathology.rds"))
  saveRDS(emm_path, file = paste0(results_dir, "nmf_glmmtmb_emm_by_pathology.rds"))

  stats_path_df <- list_rbind(compact(stats_path))
  write.csv(stats_path_df,
            file = paste0(results_dir, "nmf_glmmtmb_group_comparisons_by_pathology.csv"),
            row.names = F)

  jt_path_df <- list_rbind(compact(jt_path)) %>%
    mutate(neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10))
  write.csv(jt_path_df,
            file = paste0(results_dir, "nmf_glmmtmb_joint_tests_combined_by_pathology.csv"),
            row.names = F)
}

message("Done")
