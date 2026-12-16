# Gene x NMF-factor correlation, downstream of 08_nmf.py/08_nmf_export_
# location_factors.py: for each tissue's ArchetypalAnalysis factorization,
# correlate every (detected) gene's expression against every factor's
# per-spot convex weight (n_fact<K>_location_factors.csv, the CORRECTED
# export from 08_nmf_export_location_factors.py -- not 08_nmf.py's own
# mislabeled nUMI_factors CSV of the same name, see that script's own
# CLAUDE.md section). Also builds a targeted contrast: given user-supplied
# factor id(s) representing a "Microglia4-associated" niche vs. factor
# id(s) representing a "general myeloid" niche (see FACTOR_CONTRASTS
# below), find genes whose correlation with one differs most from the
# other -- candidate genes distinguishing what's specific to the
# Microglia4 niche from what's shared across myeloid niches generally.
#
# TWO EXPLICIT USER CALLS, confirmed via AskUserQuestion rather than
# assumed:
# 1. Correlation is PER-SPOT, pooled across all of a tissue's sections, not
#    aggregated to one value per donor first. This matches how WGCNA kME/
#    module-trait correlations are computed elsewhere in this project, but
#    inherits the same pseudoreplication caveat that drove
#    nmf_downstream_analysis.R's recent donor-level-aggregation rewrite --
#    a real spot is not an independent observation from its neighbors or
#    its donor's other spots. Knowingly accepted here per the user's own
#    choice, not something this session can resolve by picking harder.
# 2. No automatic cell-type-composition-based classification of which
#    factors are "Microglia4-like" vs "myeloid-general" -- the user has
#    already identified the specific factor id(s) for each concept (see
#    FACTOR_CONTRASTS below) and this script takes those ids as a plain
#    parameter, rather than guessing at the real cell_type4 label set
#    (this session has no cluster access to see it) or building
#    classification logic around labels that might not match reality.
#
# FACTOR_CONTRASTS below ships with CHANGE_ME placeholders -- fill in the
# real factor id(s) (as they appear in n_fact<K>_location_factors.csv's
# own column names, bare strings like "1".."15") before running. If a
# tissue's entry is left as CHANGE_ME, this script still computes and
# writes that tissue's full gene x factor correlation table, just skips
# the Microglia4-vs-myeloid contrast for it (with a clear message why).
#
# COMPOSITE SCORES, not single-factor correlations, drive the contrast:
# if more than one factor id is given for either group, this script sums
# those factors' per-spot convex weights into one composite score before
# correlating genes against it (rowSums(), not an average of already-
# computed per-factor correlations) -- a spot's total "mass" assigned
# across that specific set of factors is a more directly meaningful
# quantity to correlate against than averaging separately-derived r
# values. With exactly one factor id per group this reduces to a plain
# single-factor correlation.
#
# delta_r (r_microglia4 - r_myeloid_general) is a RANKING HEURISTIC, not a
# formally tested contrast -- the two composite scores are built from the
# same underlying convex-weight vector (it sums to 1 per spot across ALL
# factors, not just the ones in either group), so they are not
# independent, and a naive two-independent-correlations significance test
# (Fisher z) would be the wrong test here. A correct test would need to
# account for that dependence (e.g. Steiger's / Hotelling-Williams test
# for two correlated correlations sharing the same N) -- not implemented.
# Each component correlation (r_microglia4, r_myeloid_general) DOES have
# its own valid, independently-computed p-value; only their DIFFERENCE is
# left as descriptive/ranking only.
#
# No external sparse-correlation package (e.g. qlcMatrix::corSparse(),
# which would be a new, unverified-in-this-session dependency) -- Pearson
# correlation between a sparse gene x spot matrix and a small dense
# factor/composite matrix is computed directly via the standard sum-of-
# products identity (cov(x,y) = mean(x*y) - mean(x)*mean(y)), which never
# needs to center the sparse matrix (centering would destroy its
# sparsity) and needs nothing beyond base Matrix-package operations this
# session can verify by hand. See sparse_cor() below. Correlation
# p-values use the standard Pearson/Student-t formula directly (the same
# one WGCNA::corPvalueStudent() implements) rather than calling that
# function, to avoid depending on hdWGCNA's own transitive WGCNA
# dependency being loadable as a bare library(WGCNA) call.
#
# Gene filter: a gene must be detected (count > 0) in at least
# min_pct_detected (5%) of that tissue's spots to be tested at all --
# matches mistyr.R's own precedent exactly, computed on the already-
# column-subsetted (tissue-only) BPCells matrix lazily (BPCells matrices
# support rowSums()/comparison operators without materializing to dense,
# per wgcna_consensus.R's own established "coerce to dgCMatrix only right
# before the step that needs it" pattern) before the coercion to a real
# dgCMatrix for the correlation step itself.
#
# Spot/metadata alignment: after subsetting the BPCells matrix's columns
# to one tissue's barcodes, this script does NOT assume the subset
# preserves the barcode vector's input order -- it reads back the
# subsetted matrix's own colnames() and reorders the joined metadata/
# loadings table to match via match(), rather than trusting an unstated
# ordering guarantee (the same kind of invariant c2l_downstream_analysis.R
# was once silently relying on via cbind() before being fixed to an
# explicit join).
#
# NOTE: this session has no cluster/R access -- every line below is a
# careful read/reasoning-based draft (file paths and column shapes
# confirmed against 08_nmf.py's/08_nmf_export_location_factors.py's/
# nmf_downstream_analysis.R's own already-documented save calls), not
# something executed. The sparse_cor()/cor_pvalue() math is standard and
# verified by hand, but has not been run against real data in this
# session.

suppressMessages({
  library(tidyverse)
  library(Matrix)
  library(BPCells)
})

setwd("/projects/b1169/boles/als_cns_visium")

label_type <- "microglia_subtypes"

TISSUE_CONFIG <- list(
  mcx = list(n_fact = 15),
  sc  = list(n_fact = 18)
)

# EDIT BEFORE RUNNING: factor id(s) (strings, matching
# n_fact<K>_location_factors.csv's own column names) representing the
# Microglia4-associated niche vs. the general-myeloid niche, per tissue.
# Leave a tissue as c("CHANGE_ME") to skip its contrast (the gene x factor
# correlation table is still produced either way).
FACTOR_CONTRASTS <- list(
  mcx = list(
    microglia4_factors      = c("fact_1"),
    myeloid_general_factors = c("fact_8"),
    wm_general_factors = c("fact_5", "fact_12")
  ),
  sc = list(
    microglia4_factors      = c("fact_15"),
    myeloid_general_factors = c("fact_5"),
    wm_general_factors = c("fact_4", "fact_17")
  )
)

min_pct_detected <- 0.05

# X: genes (rows) x spots (columns), sparse -- BPCells' native orientation,
# never transposed. Y: spots (rows) x score-columns (factors or
# composites), dense. Returns a genes x score-columns Pearson correlation
# matrix. See header for the identity this relies on.
sparse_cor <- function(X, Y) {
  n <- ncol(X)
  mean_x <- Matrix::rowMeans(X)
  mean_y <- colMeans(Y)
  sxy <- as.matrix(X %*% Y)
  cov_xy <- sxy / n - outer(mean_x, mean_y)
  var_x <- Matrix::rowMeans(X^2) - mean_x^2
  var_y <- colMeans(Y^2) - mean_y^2
  cor_mat <- cov_xy / outer(sqrt(var_x), sqrt(var_y))
  dimnames(cor_mat) <- list(rownames(X), colnames(Y))
  cor_mat
}

# Standard Pearson/Student-t significance test, applied elementwise to a
# matrix of r values all computed on the same n.
cor_pvalue <- function(r, n) {
  t_stat <- r * sqrt((n - 2) / (1 - r^2))
  2 * pt(-abs(t_stat), df = n - 2)
}

for (tissue in names(TISSUE_CONFIG)) {

  n_fact <- TISSUE_CONFIG[[tissue]]$n_fact
  combo <- paste0(tissue, "_whole")
  results_dir <- paste0("results/08_nmf/", label_type, "/", combo, "/")

  message(paste0("=== ", combo, " (K = ", n_fact, ") ==="))

  # Load + join -------------------------------------------------------------

  meta <- read.csv(paste0(results_dir, "base_spot_metadata.csv"), row.names = 1) %>%
    rownames_to_column("barcode")

  loadings <- read.csv(paste0(results_dir, "n_fact", n_fact, "_location_factors.csv"),
                       row.names = 1, check.names = FALSE) %>%
    rownames_to_column("barcode")

  factor_ids <- setdiff(colnames(loadings), "barcode")

  full <- inner_join(meta, loadings, by = "barcode")
  message(paste0("  ", nrow(full), " of ", nrow(meta), " ", combo,
                 " spots matched to factor loadings"))

  # Expression matrix, this tissue's spots only ------------------------------

  norm_data <- open_matrix_dir("data/05_integration/bpcells_data")
  expr_sub <- norm_data[, full$barcode]

  # Don't trust column-subset order -- reorder the metadata/loadings table
  # to match whatever order the subset actually came back in.
  full <- full[match(colnames(expr_sub), full$barcode), ]
  stopifnot(identical(colnames(expr_sub), full$barcode))

  detect_rate <- rowSums(expr_sub > 0) / ncol(expr_sub)
  keep_genes <- names(detect_rate)[detect_rate >= min_pct_detected]
  message(paste0("  ", length(keep_genes), " of ", length(detect_rate),
                 " genes detected in >= ", min_pct_detected * 100, "% of spots"))

  expr_mat <- as(expr_sub[keep_genes, ], "dgCMatrix")
  n_spots <- ncol(expr_mat)

  # Gene x factor correlation -------------------------------------------------

  Y <- as.matrix(full[, factor_ids, drop = FALSE])
  storage.mode(Y) <- "double"
  rownames(Y) <- full$barcode

  r_mat <- sparse_cor(expr_mat, Y)
  p_mat <- cor_pvalue(r_mat, n_spots)

  gene_factor_corr <- as.data.frame(r_mat) %>%
    rownames_to_column("gene") %>%
    pivot_longer(-gene, names_to = "factor", values_to = "r") %>%
    left_join(
      as.data.frame(p_mat) %>%
        rownames_to_column("gene") %>%
        pivot_longer(-gene, names_to = "factor", values_to = "p"),
      by = c("gene", "factor")
    ) %>%
    group_by(factor) %>%
    mutate(p_adj = p.adjust(p, method = "BH")) %>%
    ungroup() %>%
    mutate(n_spots = n_spots) %>%
    arrange(factor, desc(abs(r)))

  write.csv(gene_factor_corr,
            file = paste0(results_dir, "gene_factor_corr.csv"),
            row.names = FALSE)
  message(paste0("  Wrote gene_factor_corr.csv (", nrow(gene_factor_corr), " rows)"))

  # Microglia4-vs-myeloid-general contrast -------------------------------------

  contrast_cfg <- FACTOR_CONTRASTS[[tissue]]
  mg4_ids <- contrast_cfg$microglia4_factors
  gen_ids <- contrast_cfg$myeloid_general_factors

  if ("CHANGE_ME" %in% mg4_ids || "CHANGE_ME" %in% gen_ids) {
    message("  FACTOR_CONTRASTS for ", tissue, " still has a CHANGE_ME ",
            "placeholder -- skipping the Microglia4-vs-myeloid contrast ",
            "(gene_factor_corr.csv above still covers every factor)")
    next
  }

  missing_ids <- setdiff(c(mg4_ids, gen_ids), factor_ids)
  if (length(missing_ids) > 0) {
    stop("FACTOR_CONTRASTS for ", tissue, " references factor id(s) not ",
        "present in this n_fact", n_fact, " run: ",
        paste(missing_ids, collapse = ", "))
  }

  # Sanity check against this combo's own cell-type-composition table, if
  # it can be found at the path 08_nmf.py documents for it -- purely a log
  # message, never blocks the correlation itself either way.
  tryCatch({
    ctf <- read.csv(paste0(results_dir, "n_fact", n_fact, "_cell_type_fractions.csv"),
                    row.names = 1, check.names = FALSE)
    if ("Microglia4" %in% rownames(ctf)) {
      message("  Microglia4 fraction -- chosen microglia4 factor(s): ",
              paste(round(unlist(ctf["Microglia4", mg4_ids]), 3), collapse = ", "),
              "; chosen myeloid-general factor(s): ",
              paste(round(unlist(ctf["Microglia4", gen_ids]), 3), collapse = ", "))
    } else {
      message("  'Microglia4' row not found in n_fact", n_fact,
              "_cell_type_fractions.csv -- skipping sanity check")
    }
  }, error = function(e) {
    message("  Couldn't read n_fact", n_fact, "_cell_type_fractions.csv for ",
            "a sanity check (", conditionMessage(e), ") -- continuing without it")
  })

  composite <- tibble(
    barcode = full$barcode,
    microglia4_score = rowSums(as.matrix(full[, mg4_ids, drop = FALSE])),
    myeloid_general_score = rowSums(as.matrix(full[, gen_ids, drop = FALSE]))
  )

  Y_contrast <- as.matrix(composite[, c("microglia4_score", "myeloid_general_score")])
  rownames(Y_contrast) <- composite$barcode

  r_contrast <- sparse_cor(expr_mat, Y_contrast)
  p_contrast <- cor_pvalue(r_contrast, n_spots)

  contrast_df <- tibble(
    gene = rownames(r_contrast),
    r_microglia4 = r_contrast[, "microglia4_score"],
    p_microglia4 = p_contrast[, "microglia4_score"],
    r_myeloid_general = r_contrast[, "myeloid_general_score"],
    p_myeloid_general = p_contrast[, "myeloid_general_score"]
  ) %>%
    mutate(
      p_adj_microglia4 = p.adjust(p_microglia4, method = "BH"),
      p_adj_myeloid_general = p.adjust(p_myeloid_general, method = "BH"),
      delta_r = r_microglia4 - r_myeloid_general
    ) %>%
    arrange(desc(abs(delta_r))) %>%
    dplyr::select(gene, r_microglia4, p_microglia4, p_adj_microglia4,
                  r_myeloid_general, p_myeloid_general, p_adj_myeloid_general,
                  delta_r)

  write.csv(contrast_df,
            file = paste0(results_dir, "gene_microglia4_vs_myeloid_contrast.csv"),
            row.names = FALSE)
  message(paste0("  Wrote gene_microglia4_vs_myeloid_contrast.csv (",
                 nrow(contrast_df), " genes, ranked by |delta_r|)"))

  composite_out <- full %>%
    dplyr::select(barcode, sample, code, group, region, ptdp, pga) %>%
    left_join(composite, by = "barcode")
  write.csv(composite_out,
            file = paste0(results_dir, "microglia4_myeloid_composite_scores.csv"),
            row.names = FALSE)
  message("  Wrote microglia4_myeloid_composite_scores.csv")
  
  # Microglia4-vs-WM-general contrast -------------------------------------
  
  contrast_cfg <- FACTOR_CONTRASTS[[tissue]]
  mg4_ids <- contrast_cfg$microglia4_factors
  gen_ids <- contrast_cfg$wm_general_factors
  
  if ("CHANGE_ME" %in% mg4_ids || "CHANGE_ME" %in% gen_ids) {
    message("  FACTOR_CONTRASTS for ", tissue, " still has a CHANGE_ME ",
            "placeholder -- skipping the Microglia4-vs-myeloid contrast ",
            "(gene_factor_corr.csv above still covers every factor)")
    next
  }
  
  missing_ids <- setdiff(c(mg4_ids, gen_ids), factor_ids)
  if (length(missing_ids) > 0) {
    stop("FACTOR_CONTRASTS for ", tissue, " references factor id(s) not ",
         "present in this n_fact", n_fact, " run: ",
         paste(missing_ids, collapse = ", "))
  }
  
  # Sanity check against this combo's own cell-type-composition table, if
  # it can be found at the path 08_nmf.py documents for it -- purely a log
  # message, never blocks the correlation itself either way.
  tryCatch({
    ctf <- read.csv(paste0(results_dir, "n_fact", n_fact, "_cell_type_fractions.csv"),
                    row.names = 1, check.names = FALSE)
    if ("Microglia4" %in% rownames(ctf)) {
      message("  Microglia4 fraction -- chosen microglia4 factor(s): ",
              paste(round(unlist(ctf["Microglia4", mg4_ids]), 3), collapse = ", "),
              "; chosen WM-general factor(s): ",
              paste(round(unlist(ctf["Microglia4", gen_ids]), 3), collapse = ", "))
    } else {
      message("  'Microglia4' row not found in n_fact", n_fact,
              "_cell_type_fractions.csv -- skipping sanity check")
    }
  }, error = function(e) {
    message("  Couldn't read n_fact", n_fact, "_cell_type_fractions.csv for ",
            "a sanity check (", conditionMessage(e), ") -- continuing without it")
  })
  
  composite <- tibble(
    barcode = full$barcode,
    microglia4_score = rowSums(as.matrix(full[, mg4_ids, drop = FALSE])),
    wm_general_score = rowSums(as.matrix(full[, gen_ids, drop = FALSE]))
  )
  
  Y_contrast <- as.matrix(composite[, c("microglia4_score", "wm_general_score")])
  rownames(Y_contrast) <- composite$barcode
  
  r_contrast <- sparse_cor(expr_mat, Y_contrast)
  p_contrast <- cor_pvalue(r_contrast, n_spots)
  
  contrast_df <- tibble(
    gene = rownames(r_contrast),
    r_microglia4 = r_contrast[, "microglia4_score"],
    p_microglia4 = p_contrast[, "microglia4_score"],
    r_wm_general = r_contrast[, "wm_general_score"],
    p_wm_general = p_contrast[, "wm_general_score"]
  ) %>%
    mutate(
      p_adj_microglia4 = p.adjust(p_microglia4, method = "BH"),
      p_adj_wm_general = p.adjust(p_wm_general, method = "BH"),
      delta_r = r_microglia4 - r_wm_general
    ) %>%
    arrange(desc(abs(delta_r))) %>%
    dplyr::select(gene, r_microglia4, p_microglia4, p_adj_microglia4,
                  r_wm_general, p_wm_general, p_adj_wm_general,
                  delta_r)
  
  write.csv(contrast_df,
            file = paste0(results_dir, "gene_microglia4_vs_wm_contrast.csv"),
            row.names = FALSE)
  message(paste0("  Wrote gene_microglia4_vs_wm_contrast.csv (",
                 nrow(contrast_df), " genes, ranked by |delta_r|)"))
  
  composite_out <- full %>%
    dplyr::select(barcode, sample, code, group, region, ptdp, pga) %>%
    left_join(composite, by = "barcode")
  write.csv(composite_out,
            file = paste0(results_dir, "microglia4_wm_composite_scores.csv"),
            row.names = FALSE)
  message("  Wrote microglia4_wm_composite_scores.csv")
}

message("Done")

gene_factor_corr %>% 
  pivot_wider(names_from = "factor",
              values_from = "r") %>% 
  arrange(desc(fact_5)) %>% 
  head(30)
