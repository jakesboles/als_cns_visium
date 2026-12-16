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
# Neighborhood views use mistyR's own add_juxtaview() and add_paraview(),
# exactly as its vignettes do (FunctionalAndStructuralPipeline,
# MistyRStructuralAnalysisPipelineC2L): each base table (composition,
# pathways, ligands) becomes its own create_initial_view(), the juxta/
# paraview is added to it, and the resulting view's data is pulled back out
# to be recombined in 09b with create_view()/add_views() -- the same
# "build views on one table, combine onto another target" pattern the
# FunctionalAndStructuralPipeline vignette uses for its PROGENy views.
#   juxtaview: sum over Delaunay-triangulation neighbors closer than
#              neighbor.thr (mistyR's definition)
#   paraview:  exp(-d^2 / l^2)-weighted sum over every other spot in the
#              section (family = "gaussian", untruncated, mistyR default
#              approx = 1, zoi = 0)
# Both run their per-spot loops through furrr, so the future plan below
# uses this job's SLURM_CPUS_PER_TASK, as mistyR's own docs recommend.
#
# Distances are in full-resolution pixels (pxl_row/col_in_fullres, as the
# vignettes use GetTissueCoordinates(scale = NULL)). Radii, per section:
#   para l = ceiling(mean(dist_nn + sd(dist_nn))), the C2L vignette's own
#            formula (dist_nn = each spot's nearest-neighbor distance,
#            computed with distances::distances as the vignette does) --
#            about one spot spacing (~100 um) on a Visium hex grid
#   juxta neighbor.thr = JUXTA_MULT * median(dist_nn): the vignettes hard-
#            code this for their own data (130 px) rather than derive it;
#            1.5 spacings keeps the 6 Delaunay hex neighbors and drops the
#            long Delaunay edges along tissue borders
#   ligand para l = LIGAND_MULT * para l: a wider signalling field for
#            secreted ligands (judgment call, kept from the old mistyr.R)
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
# Not a SLURM array: one job loops over sections, each section's view
# building parallelized over spots by furrr; 09b's fitting is the
# expensive step.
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
  library(mistyR)
  library(distances)
  library(future)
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

JUXTA_MULT <- 1.5   # juxtaview neighbor.thr, in median nearest-neighbor distances
LIGAND_MULT <- 2    # ligand paraview l, as a multiple of the vignette's para l

# Jitter for the coordinates given to add_juxtaview() only, as a fraction
# of the section's median nearest-neighbor distance (1e-4 of ~200 px is
# ~0.02 px). Visium spots sit on an exact lattice, and deldir (the
# Delaunay triangulation inside add_juxtaview()) can fail on such
# near-degenerate input with "Cannot find an enclosing triangle ...
# Bailing out of trifnd" -- seen for mcx AN67-1. deldir's own help
# suggests a larger `eps` for this, but add_juxtaview() doesn't pass
# arguments through to deldir(), so the standard alternative is used: a
# tiny, seeded jitter that breaks exact ties without changing any
# neighbor set (hex neighbors sit at ~1 spacing, the second ring at
# ~1.73, the threshold at 1.5). Paraviews and the radii use the exact
# coordinates.
JUXTA_JITTER_FRAC <- 1e-4

# Rebuild only these sections (e.g. c("AN67-1")); every other section's
# already-saved .rds is reused to rebuild sections.csv and the PROGENy
# table. NULL rebuilds everything. Use it after fixing a section that
# failed, so the rest don't have to be recomputed.
ONLY_CODES <- NULL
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

# mistyR's own neighborhood views for one base table. add_juxtaview()/
# add_paraview() name their views "juxtaview.<thr>"/"paraview.<l>"; they
# are looked up by prefix rather than by rebuilding that name with
# paste0() on a computed number. `prefix` goes on every column (mistyR's
# own prefix argument) so no predictor can share a target's name.
misty_neighbor_views <- function(df, geometry, juxta_geometry = geometry, juxta_thr = NULL,
                                 para_l = NULL, juxta_prefix = "", para_prefix = "") {
  v <- create_initial_view(df)
  out <- list()
  if (!is.null(juxta_thr)) {
    v <- v %>% add_juxtaview(juxta_geometry, neighbor.thr = juxta_thr, prefix = juxta_prefix, verbose = F)
    key <- names(v)[str_starts(names(v), "juxtaview\\.")]
    out$juxta <- as.data.frame(v[[key]]$data)
    rownames(out$juxta) <- rownames(df)
  }
  if (!is.null(para_l)) {
    v <- v %>% add_paraview(geometry, l = para_l, family = "gaussian", prefix = para_prefix, verbose = F)
    key <- names(v)[str_starts(names(v), "paraview\\.")]
    out$para <- as.data.frame(v[[key]]$data)
    rownames(out$para) <- rownames(df)
  }
  out
}

# One row of sections.csv from a saved section object (09a's own output)
section_row <- function(obj, file) {
  tibble(
    tissue = obj$tissue, code = obj$code,
    sample = obj$sample, group = obj$group,
    n_spots = length(obj$barcodes),
    n_GM = sum(obj$region == "GM"), n_WM = sum(obj$region == "WM"),
    median_nn_px = obj$params$median_nn_px, juxta_thr_px = obj$params$juxta_thr_px,
    para_l_px = obj$params$para_l_px, ligand_l_px = obj$params$ligand_l_px,
    n_pathways = ncol(obj$views$path),
    file = file
  )
}

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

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
    section_file <- paste0(tissue_dir, code, ".rds")

    if (!is.null(ONLY_CODES) && !(code %in% ONLY_CODES)) {
      if (file.exists(section_file)) {
        obj <- readRDS(section_file)
        sections[[paste0(tissue, "_", code)]] <- section_row(obj, section_file)
        path_all[[code]] <- obj$views$path %>%
          rownames_to_column("barcode") %>%
          mutate(code = code)
        message("    reused saved views (not in ONLY_CODES)")
      } else {
        message("    not in ONLY_CODES and no saved views -- left out of sections.csv")
      }
      next
    }

    tryCatch({

      sec <- full %>% filter(code == !!code)
      barcodes <- sec$barcode

      geometry <- sec %>%
        # x/y names: deldir (used by add_juxtaview) looks for x and y columns
        dplyr::select(x = pxl_col_in_fullres, y = pxl_row_in_fullres) %>%
        as.data.frame()
      rownames(geometry) <- barcodes

      # Radii, as in MistyRStructuralAnalysisPipelineC2L.Rmd
      geom_dist <- as.matrix(distances(geometry))
      dist_nn <- apply(geom_dist, 1, function(x) (sort(x)[2]))
      rm(geom_dist)
      para_l <- ceiling(mean(dist_nn + sd(dist_nn)))
      juxta_r <- ceiling(JUXTA_MULT * median(dist_nn))
      ligand_l <- LIGAND_MULT * para_l

      # Jittered copy for add_juxtaview()'s triangulation only (see
      # JUXTA_JITTER_FRAC); seeded by section so reruns are identical.
      set.seed(sum(utf8ToInt(code)))
      jit <- JUXTA_JITTER_FRAC * median(dist_nn)
      juxta_geometry <- geometry
      juxta_geometry$x <- juxta_geometry$x + runif(nrow(geometry), -jit, jit)
      juxta_geometry$y <- juxta_geometry$y + runif(nrow(geometry), -jit, jit)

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

      comp_nb <- misty_neighbor_views(comp, geometry, juxta_geometry, juxta_thr = juxta_r,
                                      para_l = para_l, juxta_prefix = "cj_", para_prefix = "cp_")
      path_nb <- misty_neighbor_views(path, geometry, juxta_geometry, juxta_thr = juxta_r,
                                      para_l = para_l, juxta_prefix = "pj_", para_prefix = "pp_")
      lig_nb <- misty_neighbor_views(lig, geometry, para_l = ligand_l, para_prefix = "lp_")

      views <- list(
        comp = comp,
        comp_juxta = comp_nb$juxta,
        comp_para = comp_nb$para,
        path = path,
        path_juxta = path_nb$juxta,
        path_para = path_nb$para,
        lig_para = lig_nb$para,
        rec = rec
      )

      section_obj <- list(
        tissue = tissue,
        code = code,
        sample = unique(sec$sample),
        group = unique(sec$group),
        barcodes = barcodes,
        region = setNames(sec$region, barcodes),
        geometry = geometry,
        views = views,
        params = list(median_nn_px = median(dist_nn), juxta_thr_px = juxta_r,
                      para_l_px = para_l, ligand_l_px = ligand_l,
                      juxta_jitter_px = jit, label_type = label_type)
      )
      saveRDS(section_obj, file = section_file)

      path_all[[code]] <- path %>%
        rownames_to_column("barcode") %>%
        mutate(code = code)

      sections[[paste0(tissue, "_", code)]] <- section_row(section_obj, section_file)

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
