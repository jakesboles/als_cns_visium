# Correlates gene expression against NMF factor loadings per tissue, and builds Microglia4-vs-general-niche gene contrasts.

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

# Factor id(s) per tissue for the Microglia4, general-myeloid, and general-WM niches.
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

# Pearson correlation between a sparse genes x spots matrix and a dense spots x score-columns matrix.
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

# Pearson/Student-t p-value, applied elementwise to a matrix of r values computed on the same n.
cor_pvalue <- function(r, n) {
  t_stat <- r * sqrt((n - 2) / (1 - r^2))
  2 * pt(-abs(t_stat), df = n - 2)
}

# Builds a microglia4-vs-<gen_label> composite-score contrast and writes its two output files.
run_contrast <- function(tissue, results_dir, n_fact, factor_ids, full,
                          expr_mat, n_spots, mg4_ids, gen_ids, gen_label,
                          gen_name, out_suffix) {

  if ("CHANGE_ME" %in% mg4_ids || "CHANGE_ME" %in% gen_ids) {
    message("  FACTOR_CONTRASTS for ", tissue, " still has a CHANGE_ME ",
            "placeholder for the microglia4-vs-", gen_name, " contrast -- ",
            "skipping just this contrast (gene_factor_corr.csv still ",
            "covers every factor, and any sibling contrast still runs)")
    return(invisible())
  }

  missing_ids <- setdiff(c(mg4_ids, gen_ids), factor_ids)
  if (length(missing_ids) > 0) {
    message("  Skipping the microglia4-vs-", gen_name, " contrast for ",
            tissue, " -- factor id(s) not present in this n_fact", n_fact,
            " run: ", paste(missing_ids, collapse = ", "))
    return(invisible())
  }

  # Sanity check against this combo's own cell-type-composition table, if available.
  tryCatch({
    ctf <- read.csv(paste0(results_dir, "n_fact", n_fact, "_cell_type_fractions.csv"),
                    row.names = 1, check.names = FALSE)
    if ("Microglia4" %in% rownames(ctf)) {
      message("  Microglia4 fraction -- chosen microglia4 factor(s): ",
              paste(round(unlist(ctf["Microglia4", mg4_ids]), 3), collapse = ", "),
              "; chosen ", gen_name, " factor(s): ",
              paste(round(unlist(ctf["Microglia4", gen_ids]), 3), collapse = ", "))
    } else {
      message("  'Microglia4' row not found in n_fact", n_fact,
              "_cell_type_fractions.csv -- skipping sanity check")
    }
  }, error = function(e) {
    message("  Couldn't read n_fact", n_fact, "_cell_type_fractions.csv for ",
            "a sanity check (", conditionMessage(e), ") -- continuing without it")
  })

  general_score_col <- paste0(gen_label, "_score")

  composite <- tibble(barcode = full$barcode,
                      microglia4_score = rowSums(as.matrix(full[, mg4_ids, drop = FALSE])))
  composite[[general_score_col]] <- rowSums(as.matrix(full[, gen_ids, drop = FALSE]))

  Y_contrast <- as.matrix(composite[, c("microglia4_score", general_score_col)])
  rownames(Y_contrast) <- composite$barcode

  r_contrast <- sparse_cor(expr_mat, Y_contrast)
  p_contrast <- cor_pvalue(r_contrast, n_spots)

  r_col <- paste0("r_", gen_label)
  p_col <- paste0("p_", gen_label)
  p_adj_col <- paste0("p_adj_", gen_label)

  contrast_df <- tibble(
    gene = rownames(r_contrast),
    r_microglia4 = r_contrast[, "microglia4_score"],
    p_microglia4 = p_contrast[, "microglia4_score"]
  )
  contrast_df[[r_col]] <- r_contrast[, general_score_col]
  contrast_df[[p_col]] <- p_contrast[, general_score_col]

  contrast_df <- contrast_df %>%
    mutate(
      p_adj_microglia4 = p.adjust(p_microglia4, method = "BH"),
      !!p_adj_col := p.adjust(.data[[p_col]], method = "BH"),
      delta_r = r_microglia4 - .data[[r_col]]
    ) %>%
    arrange(desc(abs(delta_r))) %>%
    dplyr::select(gene, r_microglia4, p_microglia4, p_adj_microglia4,
                  all_of(c(r_col, p_col, p_adj_col)), delta_r)

  contrast_file <- paste0(results_dir, "gene_microglia4_vs_", out_suffix, "_contrast.csv")
  write.csv(contrast_df, file = contrast_file, row.names = FALSE)
  message(paste0("  Wrote ", basename(contrast_file), " (",
                 nrow(contrast_df), " genes, ranked by |delta_r|)"))

  composite_out <- full %>%
    dplyr::select(barcode, sample, code, group, region, ptdp, pga) %>%
    left_join(composite, by = "barcode")
  scores_file <- paste0(results_dir, "microglia4_", out_suffix, "_composite_scores.csv")
  write.csv(composite_out, file = scores_file, row.names = FALSE)
  message(paste0("  Wrote ", basename(scores_file)))
}

for (tissue in names(TISSUE_CONFIG)) {
  tryCatch({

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

  # Reorder metadata/loadings to match the subsetted matrix's column order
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

  # Microglia4 contrasts -------------------------------------------------

  contrast_cfg <- FACTOR_CONTRASTS[[tissue]]

  run_contrast(tissue, results_dir, n_fact, factor_ids, full, expr_mat, n_spots,
               mg4_ids = contrast_cfg$microglia4_factors,
               gen_ids = contrast_cfg$myeloid_general_factors,
               gen_label = "myeloid_general", gen_name = "myeloid-general",
               out_suffix = "myeloid")

  run_contrast(tissue, results_dir, n_fact, factor_ids, full, expr_mat, n_spots,
               mg4_ids = contrast_cfg$microglia4_factors,
               gen_ids = contrast_cfg$wm_general_factors,
               gen_label = "wm_general", gen_name = "WM-general",
               out_suffix = "wm")

  }, error = function(e) {
    message("  Skipping the rest of ", tissue, " -- ", conditionMessage(e))
  })
}

message("Done")
