# MISTy (mistyR), step 1 of 3: build every per-section view ONCE, save
# them, and stop. No model is fit here. 09b_misty_fit.R assembles these
# saved views into each model and fits it; 09c_misty_aggregate.R collects
# the fits. Replaces the old single-file scripts/mistyr.R.
#
# Why views are built on the WHOLE section: a spot at a GM/WM border
# really is neighbored by spots of the other compartment, and its
# juxta/para views should say so. Restricting to one region happens later,
# in 09b, by subsetting the TARGET rows only (mistyR::filter_views() after
# assembly), so region-restricted fits still see the true neighborhood.
#
# Everything a model might need is saved per section as one RDS list of
# spot x feature data.frames, all with identical row order (barcodes as
# rownames):
#   comp        C2L composition (prop_q05_<celltype>, 07c output)
#   comp_juxta  sum of composition over direct (hex) neighbors
#   comp_para   Gaussian-weighted composition over a wider neighborhood
#   path        PROGENy pathway activity per spot (decoupleR run_mlm)
#   path_juxta  / path_para   the same two neighborhood transforms
#   lig_para    ligand expression, Gaussian-weighted over a wider field
#   rec         receptor expression, same spot
# Column names are sanitized (non-alphanumerics -> "_") and every view
# except comp/path/rec carries a short prefix -- see the note on
# sanitize_names() below for why both matter inside mistyR.
#
# Neighborhood views are computed here directly with RANN radius searches
# and a sparse weight matrix rather than mistyR's own add_juxtaview()/
# add_paraview(). Same definitions as mistyR's (juxta: plain sum over
# neighbors within a distance threshold, self excluded; para: sum of
# exp(-d^2 / l^2)-weighted values, self excluded, mistyR's "gaussian"
# family), but add_juxtaview() rebuilds a full distance matrix inside its
# per-spot loop, which doesn't scale to thousands of spots per section,
# and add_paraview() holds the full dense distance matrix. The paraview
# here is truncated at PARA_TRUNC * l (weight exp(-6.25) ~ 0.002 at 2.5l)
# -- the only departure from mistyR's untruncated kernel.
#
# Bandwidths are in units of each section's own spot spacing (median
# nearest-neighbor pixel distance; ~100 um center-to-center on Visium), so
# they mean the same thing in every section regardless of pixel scale:
#   juxta: within JUXTA_MULT spacings (1.5 catches the 6 hex neighbors and
#          stops short of the second ring at sqrt(3) ~ 1.73)
#   para:  l = PARA_MULT spacings (~200 um)
#   ligand para: l = LIGAND_MULT spacings (~400 um)
# All three are judgment calls, not derived from data -- change them here.
# (The old mistyr.R used the vignette's mean + SD of NN distance for l,
# which on a regular hex grid is ~1 spacing, i.e. almost the juxtaview.)
#
# Ligand/receptor gene lists: all OmniPath intercell ligands/receptors
# (import_intercell_network(); datasets ligrecextra, omnipath,
# pathwayextra), filtered ONCE PER TISSUE to genes detected (> 0) in at
# least MIN_DETECT of that tissue's spots -- so every section of a tissue
# gets the same predictor set and fits are comparable across donors (the
# old script filtered per section).
#
# PROGENy: decoupleR::run_mlm() with .mor = "weight". The old script
# passed .mor = NULL, which ignored the signed PROGENy weights.
#
# Not a SLURM array: building views is cheap (a sparse matrix product and
# one multi-response lm per section); only 09b's fitting is expensive.
#
# NOTE: this session has no cluster/R access -- nothing here was executed.
# Function signatures were checked against mistyR's and decoupleR's own
# GitHub source; OmnipathR's output column names are checked at run time.
# get_progeny()/import_intercell_network() download from OmniPath: if
# Quest compute nodes have no internet, run this once on a login node to
# populate OmnipathR's cache first.

suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(Matrix)
  library(RANN)
  library(decoupleR)
  library(OmnipathR)
})

setwd("/projects/b1169/boles/als_cns_visium")

data_dir <- "data/09a_misty_views/"
results_dir <- "results/09a_misty_views/"
dir.create(data_dir, showWarnings = F, recursive = T)
dir.create(results_dir, showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

label_type <- "microglia_subtypes" # C2L label set (07c), same as c2l_downstream_analysis.R
TISSUES <- c("mcx", "sc")

JUXTA_MULT <- 1.5   # juxtaview radius, in spot spacings
PARA_MULT <- 2      # paraview Gaussian l, in spot spacings
LIGAND_MULT <- 4    # ligand paraview Gaussian l, in spot spacings
PARA_TRUNC <- 2.5   # paraviews truncated at this many l
MIN_DETECT <- 0.05  # ligand/receptor kept if detected in >= this fraction of a tissue's spots
PROGENY_TOP <- 500  # PROGENy footprint genes per pathway

# Helpers ---------------------------------------------------------------------

# Two mistyR internals make naming matter:
# 1. Every model is fit as ranger(<target> ~ ., ...) (mistyR
#    model-functions.R), so target names must be syntactic -- gene symbols
#    like HLA-DRA and cell types like "Endothelial cell" are not, and
#    performance.txt is also read back by whitespace (collect_results()).
# 2. For every non-intra view, build_model() does
#    mutate(view_data, !!target := target.vector) (mistyR model.R): a
#    predictor column with the SAME name as the target is silently
#    overwritten by the target itself, i.e. leaked. Prefixing every
#    neighborhood view's columns guarantees no predictor shares a target's
#    name.
sanitize_names <- function(x, prefix = "") {
  x <- str_replace_all(x, "[^A-Za-z0-9]", "_")
  x <- if_else(str_detect(x, "^[A-Za-z]"), x, paste0("X", x))
  make.unique(paste0(prefix, x), sep = "_")
}

# Sparse spot x spot weight matrix from a radius search, self excluded.
# kernel = "constant" gives the juxtaview sum, "gaussian" mistyR's
# exp(-d^2 / l^2) paraview weights.
neighbor_weights <- function(geometry, radius, kernel = c("constant", "gaussian"), l = NULL) {
  kernel <- match.arg(kernel)
  n <- nrow(geometry)
  # Hex grid: ~3.63 spots per spacing^2 of area, so pad generously above
  # the expected count within the radius; capped at n.
  spacing <- attr(geometry, "spacing")
  k <- min(n, ceiling(3.63 * (radius / spacing)^2 * 1.5) + 10)
  nn <- nn2(geometry, geometry, k = k, searchtype = "radius", radius = radius)
  if (any(nn$nn.idx[, k] > 0) && k < n) {
    stop("radius search hit its neighbor cap (k = ", k, ") -- raise the padding in neighbor_weights()")
  }
  i <- rep(seq_len(n), k)
  j <- as.vector(nn$nn.idx)
  d <- as.vector(nn$nn.dists)
  keep <- j > 0 & j != i
  w <- if (kernel == "constant") rep(1, sum(keep)) else exp(-d[keep]^2 / l^2)
  sparseMatrix(i = i[keep], j = j[keep], x = w, dims = c(n, n))
}

apply_weights <- function(W, df, prefix) {
  out <- as.matrix(W %*% as.matrix(df))
  out <- as.data.frame(out)
  colnames(out) <- paste0(prefix, colnames(df))
  rownames(out) <- rownames(df)
  out
}

# Shared inputs ---------------------------------------------------------------

message("Loading metadata and normalized expression")

meta <- readRDS("data/04_spot_annotation/metadata.rds") %>%
  rownames_to_column("barcode")

needed_cols <- c("code", "sample", "group", "tissue", "region",
                 "pxl_row_in_fullres", "pxl_col_in_fullres")
missing_cols <- setdiff(needed_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop("metadata.rds is missing column(s): ", paste(missing_cols, collapse = ", "))
}

# Normalized (log) data layer from 05 -- genes x spots.
norm_data <- open_matrix_dir("data/05_integration/bpcells_data")

message("Loading PROGENy (decoupleR)")
progeny_net <- get_progeny(organism = "human", top = PROGENY_TOP)

message("Loading ligand-receptor resource (OmnipathR)")
lr_net <- import_intercell_network(
  interactions_param = list(datasets = c("ligrecextra", "omnipath", "pathwayextra")),
  transmitter_param = list(parent = "ligand"),
  receiver_param = list(parent = "receptor")
)
if (!all(c("source_genesymbol", "target_genesymbol") %in% colnames(lr_net))) {
  stop("import_intercell_network() output lacks source_genesymbol/target_genesymbol -- ",
       "check OmnipathR's current column names")
}
lr_pairs_all <- lr_net %>%
  distinct(source_genesymbol, target_genesymbol)

sections <- list()

# Per tissue ------------------------------------------------------------------

for (tissue in TISSUES) {

  combo <- paste0(tissue, "_", label_type)
  message(paste0("=== ", combo, " ==="))

  c2l <- read.csv(paste0("results/07_c2l/", combo, "/c2l_spot_metadata.csv"),
                  row.names = 1, check.names = F) %>%
    dplyr::select(matches("^prop_q05_")) %>%
    rownames_to_column("barcode")

  # All of this tissue's spots with C2L composition and expression,
  # every region (Meninges/Nerve bundle included): views are whole-section.
  full <- meta %>%
    filter(tissue == !!tissue) %>%
    inner_join(c2l, by = "barcode") %>%
    filter(barcode %in% colnames(norm_data))
  message(paste0("  ", nrow(full), " spots matched to C2L composition and expression ",
                 "(", sum(meta$tissue == tissue), " in metadata)"))

  comp_cols <- colnames(full)[str_starts(colnames(full), "prop_q05_")]
  celltype_raw <- str_remove(comp_cols, "^prop_q05_")
  celltype_clean <- sanitize_names(celltype_raw)
  write.csv(tibble(cell_type = celltype_raw, misty_name = celltype_clean),
            file = paste0(results_dir, tissue, "_cell_type_names.csv"), row.names = F)

  # Tissue-level ligand/receptor detection filter (same lists for every
  # section of this tissue).
  lr_genes <- intersect(unique(c(lr_pairs_all$source_genesymbol, lr_pairs_all$target_genesymbol)),
                        rownames(norm_data))
  detect_frac <- rowSums(binarize(norm_data[lr_genes, full$barcode], threshold = 0)) /
    nrow(full)
  detected <- names(detect_frac)[detect_frac >= MIN_DETECT]

  ligands <- intersect(unique(lr_pairs_all$source_genesymbol), detected)
  receptors <- intersect(unique(lr_pairs_all$target_genesymbol), detected)
  message(paste0("  ", length(ligands), " ligands and ", length(receptors),
                 " receptors detected in >= ", MIN_DETECT * 100, "% of spots"))
  if (length(ligands) == 0 || length(receptors) == 0) {
    stop("no ligands or receptors pass the detection filter in ", tissue)
  }

  write.csv(tibble(gene = ligands, misty_name = sanitize_names(ligands),
                   detect_frac = detect_frac[ligands]),
            file = paste0(results_dir, tissue, "_ligands.csv"), row.names = F)
  write.csv(tibble(gene = receptors, misty_name = sanitize_names(receptors),
                   detect_frac = detect_frac[receptors]),
            file = paste0(results_dir, tissue, "_receptors.csv"), row.names = F)
  # Known pairs among the kept genes, for annotating 09b's ligand ->
  # receptor importances downstream.
  write.csv(lr_pairs_all %>%
              filter(source_genesymbol %in% ligands, target_genesymbol %in% receptors) %>%
              mutate(ligand_misty = sanitize_names(source_genesymbol),
                     receptor_misty = sanitize_names(target_genesymbol)),
            file = paste0(results_dir, tissue, "_lr_pairs.csv"), row.names = F)

  progeny_genes <- intersect(unique(progeny_net$target), rownames(norm_data))
  expr_genes <- unique(c(progeny_genes, ligands, receptors))

  tissue_dir <- paste0(data_dir, tissue, "/")
  dir.create(tissue_dir, showWarnings = F, recursive = T)

  path_all <- list()

  for (code in unique(full$code)) {

    message(paste0("  ", code))

    tryCatch({

      sec <- full %>% filter(code == !!code)
      barcodes <- sec$barcode

      geometry <- sec %>%
        dplyr::select(pxl_row_in_fullres, pxl_col_in_fullres) %>%
        as.matrix()
      rownames(geometry) <- barcodes

      spacing <- median(nn2(geometry, geometry, k = 2)$nn.dists[, 2])
      attr(geometry, "spacing") <- spacing
      juxta_r <- JUXTA_MULT * spacing
      para_l <- PARA_MULT * spacing
      ligand_l <- LIGAND_MULT * spacing

      W_juxta <- neighbor_weights(geometry, juxta_r, "constant")
      W_para <- neighbor_weights(geometry, PARA_TRUNC * para_l, "gaussian", l = para_l)
      W_lig <- neighbor_weights(geometry, PARA_TRUNC * ligand_l, "gaussian", l = ligand_l)

      # Composition
      comp <- sec %>%
        dplyr::select(all_of(comp_cols)) %>%
        as.data.frame()
      colnames(comp) <- celltype_clean
      rownames(comp) <- barcodes

      # Expression -- only the genes any view needs, densified per section
      expr <- as.matrix(norm_data[expr_genes, barcodes])

      # PROGENy pathway activity (genes x spots in, long table out)
      path <- run_mlm(expr[progeny_genes, , drop = F], progeny_net,
                      .source = "source", .target = "target", .mor = "weight",
                      minsize = 5) %>%
        pivot_wider(id_cols = condition, names_from = source, values_from = score) %>%
        column_to_rownames("condition")
      path <- path[barcodes, , drop = F]
      pathway_raw <- colnames(path)
      colnames(path) <- sanitize_names(colnames(path))

      lig <- as.data.frame(t(expr[ligands, , drop = F]))
      colnames(lig) <- sanitize_names(ligands)
      rec <- as.data.frame(t(expr[receptors, , drop = F]))
      colnames(rec) <- sanitize_names(receptors)

      views <- list(
        comp = comp,
        comp_juxta = apply_weights(W_juxta, comp, "cj_"),
        comp_para = apply_weights(W_para, comp, "cp_"),
        path = path,
        path_juxta = apply_weights(W_juxta, path, "pj_"),
        path_para = apply_weights(W_para, path, "pp_"),
        lig_para = apply_weights(W_lig, lig, "lp_"),
        rec = rec
      )

      n_juxta <- rowSums(W_juxta > 0)

      section_obj <- list(
        tissue = tissue,
        code = code,
        sample = unique(sec$sample),
        group = unique(sec$group),
        barcodes = barcodes,
        region = setNames(sec$region, barcodes),
        geometry = geometry,
        views = views,
        params = list(spacing_px = spacing, juxta_radius_px = juxta_r,
                      para_l_px = para_l, ligand_l_px = ligand_l,
                      para_trunc = PARA_TRUNC, label_type = label_type)
      )
      saveRDS(section_obj, file = paste0(tissue_dir, code, ".rds"))

      path_all[[code]] <- path %>%
        rownames_to_column("barcode") %>%
        mutate(code = code)

      sections[[paste0(tissue, "_", code)]] <- tibble(
        tissue = tissue, code = code,
        sample = unique(sec$sample), group = unique(sec$group),
        n_spots = nrow(sec),
        n_GM = sum(sec$region == "GM"), n_WM = sum(sec$region == "WM"),
        spacing_px = spacing,
        median_juxta_neighbors = median(n_juxta),
        n_pathways = ncol(path),
        file = paste0(tissue_dir, code, ".rds")
      )

    }, error = function(e) {
      message(paste0("    Skipping ", code, " -- view building failed: ", conditionMessage(e)))
    })
  }

  # Spot-level PROGENy scores for the whole tissue, for direct follow-up
  # analyses (e.g. pathway activity vs. focal-cell abundance in R).
  if (length(path_all) > 0) {
    write.csv(bind_rows(path_all),
              file = paste0(results_dir, tissue, "_progeny_scores.csv"), row.names = F)
  }
}

# Section manifest -- 09b's SLURM array index is a row of this table.
sections <- bind_rows(sections) %>%
  arrange(tissue, code) %>%
  mutate(task_id = row_number(), .before = 1)
write.csv(sections, file = paste0(data_dir, "sections.csv"), row.names = F)
write.csv(sections, file = paste0(results_dir, "sections.csv"), row.names = F)

message(paste0("Wrote views for ", nrow(sections), " sections -- set 09b's --array to 1-",
               nrow(sections)))
message("Done")
