# MISTy (mistyR) structural/functional analysis of C2L-defined spatial
# niches. Target = C2L cell-type composition per spot (the "niche" being
# characterized); predictors = pathway activity (PROGENy via decoupleR)
# and ligand/receptor gene expression (OmnipathR), each at a different
# spatial scale (intra/juxta/para), mirroring mistyR's own
# FunctionalAndStructuralPipeline and MistyRStructuralAnalysisPipelineC2L
# vignettes (saezlab.github.io/mistyR) -- adapted, not copied verbatim,
# to this project's own data (assay "Spatial", not "SCT"; composition
# already computed by 07c_c2l_spot_metadata.R, not recomputed here).
#
# Per-SECTION modeling, sequential, single script (per explicit request
# to keep this as one file named mistyr.R): mistyR's juxta/paraviews need
# real spatial distances from ONE coherent tissue section, so sections
# can't be pooled into one view-building call the way C2L/WGCNA spot-level
# mixed models pool across sections. The per-section loop runs here, in
# one job, ending with collect_results() across all of a tissue's section
# folders -- the same two-step "per-unit model, then aggregate" shape
# 08_nmf.py/08_nmf_model_selection.py use, just not split into two files.
# If this turns out too slow sequentially (unmeasured -- this session has
# no cluster access), the natural next step is exactly what 08_nmf.py
# itself went through: split into a per-section SLURM array plus a small
# follow-up aggregation script, matching that precedent directly.
#
# Pixel coordinates (pxl_row_in_fullres/pxl_col_in_fullres, present since
# 01_obj_creation.R's AddMetaData(tissue_positions.csv)), not array_row/
# array_col -- the MistyRStructuralAnalysisPipelineC2L vignette explicitly
# recommends pixel coordinates because Visium's hex grid doesn't give
# uniform array-index distances; this project's own 08_nmf_model_
# selection.py independently hit the identical issue (its HEX_OFFSETS
# neighbor logic exists for the same reason).
#
# Three new Bioconductor/CRAN dependencies, none used anywhere else in
# this repo yet: mistyR, decoupleR (PROGENy pathway activity), OmnipathR
# (ligand-receptor resource). Not confirmed installed against this
# cluster's R 4.4.0 library -- this session has no cluster access to
# check.
#
# NOTE: this session has no cluster/R access -- every call below is
# written from mistyR's own vignette source (fetched and read directly,
# not guessed) adapted to this project's established data shapes, not
# something executed.

suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(mistyR)
  library(decoupleR)
  library(OmnipathR)
})

setwd("/projects/b1169/boles/als_cns_visium")

label_type <- "microglia_subtypes" # matches c2l_downstream_analysis.R's/c2l_by_pathology.R's own current default

data_dir <- "data/mistyr/"
results_dir <- "results/mistyr/"
dir.create(data_dir, showWarnings = F, recursive = T)
dir.create(results_dir, showWarnings = F, recursive = T)

TISSUES <- c("mcx", "sc")

# Load shared, section-independent resources once --------------------------

message("Loading metadata and normalized expression")

meta <- readRDS("data/04_spot_annotation/metadata.rds") %>%
  rownames_to_column("barcode")

# Normalized (log) data layer, post-JoinLayers() -- genes x spots, same
# convention decoupleR's run_mlm() expects (features as rows).
norm_data <- open_matrix_dir("data/05_integration/bpcells_data")

needed_coords <- c("pxl_row_in_fullres", "pxl_col_in_fullres")
missing_coords <- setdiff(needed_coords, colnames(meta))
if (length(missing_coords) > 0) {
  stop(paste0("metadata.rds is missing pixel coordinate column(s): ",
             paste(missing_coords, collapse = ", "),
             " -- expected from 01_obj_creation.R's tissue_positions.csv merge."))
}

message("Loading PROGENy pathway model (decoupleR)")
progeny_net <- get_progeny(organism = "human", top = 500)

message("Loading ligand-receptor resource (OmnipathR)")
lr_net <- import_intercell_network(
  interactions_param = list(datasets = c("ligrecextra", "omnipath", "pathwayextra")),
  transmitter_param = list(parent = "ligand"),
  receiver_param = list(parent = "receptor")
)
if (!all(c("source_genesymbol", "target_genesymbol") %in% colnames(lr_net))) {
  stop("import_intercell_network()'s output doesn't have the expected ",
      "source_genesymbol/target_genesymbol columns -- check OmnipathR's ",
      "current column naming before proceeding.")
}
ligand_genes <- unique(lr_net$source_genesymbol)
receptor_genes <- unique(lr_net$target_genesymbol)

# Per-tissue loop ------------------------------------------------------------

for (tissue in TISSUES) {

  combo <- paste0(tissue, "_", label_type)
  message(paste0("=== ", combo, " ==="))

  c2l <- read.csv(paste0("results/07_c2l/", combo, "/c2l_spot_metadata.csv"),
                  row.names = 1) %>%
    dplyr::select(matches("^prop_q05_")) %>%
    rownames_to_column("barcode")

  full <- meta %>%
    filter(tissue == !!tissue, region %in% c("GM", "WM")) %>%
    inner_join(c2l, by = "barcode")
  message(paste0("  ", nrow(full), " ", tissue, " GM/WM spots matched to C2L composition"))

  comp_cols <- colnames(full)[str_starts(colnames(full), "prop_q05_")]

  section_folders <- c()

  for (code in unique(full$code)) {

    message(paste0("  ", code))

    sec <- full %>% filter(code == !!code)
    barcodes <- sec$barcode

    # One section's model shouldn't kill the whole run.
    tryCatch({

      composition <- sec %>%
        dplyr::select(barcode, all_of(comp_cols)) %>%
        column_to_rownames("barcode")
      colnames(composition) <- str_remove(colnames(composition), "^prop_q05_")

      geometry <- sec %>%
        dplyr::select(barcode, pxl_row_in_fullres, pxl_col_in_fullres) %>%
        column_to_rownames("barcode") %>%
        rename(row = pxl_row_in_fullres, col = pxl_col_in_fullres)
      geometry <- geometry[rownames(composition), ]

      expr <- as.matrix(norm_data[, barcodes])
      expr <- expr[rowSums(expr > 0) >= 0.05 * ncol(expr), ]

      # Adaptive bandwidths from this section's own spot spacing, not a
      # fixed pixel value borrowed from a different dataset's spot size --
      # mirrors MistyRStructuralAnalysisPipelineC2L.Rmd's own approach
      # directly. juxta = roughly one hex-grid step (direct neighbors);
      # para = juxta's own mean-plus-SD, the vignette's formula for "a
      # small number of neighboring spots." Ligand signaling is given a
      # wider field (2x the base para radius) than the generic para
      # bandwidth -- a judgment call, easily adjusted if it doesn't hold
      # up against real data.
      geom_dist <- as.matrix(dist(geometry))
      diag(geom_dist) <- NA
      nn_dist <- apply(geom_dist, 1, min, na.rm = TRUE)
      juxta_thr <- ceiling(median(nn_dist) * 1.1)
      para_l <- ceiling(mean(nn_dist) + sd(nn_dist))
      ligand_l <- 2 * para_l

      # Pathway activity (PROGENy) -- juxta + para predictor views.
      path_act <- run_mlm(expr, progeny_net, .mor = NULL) %>%
        pivot_wider(id_cols = condition, names_from = source, values_from = score) %>%
        column_to_rownames("condition")
      path_act <- path_act[rownames(composition), ]

      path_views <- create_initial_view(path_act) %>%
        add_juxtaview(geometry, neighbor.thr = juxta_thr) %>%
        add_paraview(geometry, l = para_l, family = "gaussian")

      # Pull views back out by PREFIX rather than reconstructing mistyR's
      # own "juxtaview.<value>"/"paraview.<value>" name via paste0() on our
      # computed numeric thresholds -- the vignette examples always pass a
      # literal integer, so this session can't confirm mistyR's internal
      # name-building uses the exact same number-to-string formatting our
      # own paste0() would. Matching by prefix avoids that whole risk.
      path_juxta_key <- names(path_views)[str_starts(names(path_views), "juxtaview\\.")]
      path_para_key <- names(path_views)[str_starts(names(path_views), "paraview\\.")]

      # Ligand/receptor -- ligand expression as a broad paraview (signal
      # reaching this spot from its wider neighborhood), receptor
      # expression as a juxtaview (local/immediate receiving capacity).
      # Both layered onto the SAME composition target, unlike the
      # FunctionalAndStructuralPipeline vignette's own LR section (which
      # predicts receptor expression itself, not composition) -- adapted
      # this way specifically to answer "which ligand/receptor signaling
      # explains shifts in cell-type abundance," per the user's own
      # framing, reusing mistyR's add_views()/create_view() combination
      # mechanism exactly as that vignette already demonstrates for
      # mixing view types.
      lig_present <- intersect(ligand_genes, rownames(expr))
      recep_present <- intersect(receptor_genes, rownames(expr))
      if (length(lig_present) == 0 || length(recep_present) == 0) {
        stop(paste0("no ligand (", length(lig_present), ") or receptor (",
                    length(recep_present), ") genes detected in this section ",
                    "after the 5% expression filter"))
      }

      ligand_views <- create_initial_view(as.data.frame(t(expr[lig_present, , drop = F]))) %>%
        add_paraview(geometry, l = ligand_l, family = "gaussian")
      receptor_views <- create_initial_view(as.data.frame(t(expr[recep_present, , drop = F]))) %>%
        add_juxtaview(geometry, neighbor.thr = juxta_thr)

      ligand_para_key <- names(ligand_views)[str_starts(names(ligand_views), "paraview\\.")]
      receptor_juxta_key <- names(receptor_views)[str_starts(names(receptor_views), "juxtaview\\.")]

      combined_views <- create_initial_view(composition) %>%
        add_views(create_view("juxtaview.path", path_views[[path_juxta_key]]$data,
                              "juxta.path")) %>%
        add_views(create_view("paraview.path", path_views[[path_para_key]]$data,
                              "para.path")) %>%
        add_views(create_view("paraview.ligand", ligand_views[[ligand_para_key]]$data,
                              "para.ligand")) %>%
        add_views(create_view("juxtaview.receptor", receptor_views[[receptor_juxta_key]]$data,
                              "juxta.receptor"))

      folder <- paste0(data_dir, combo, "/", code, "/")
      run_misty(combined_views, results.folder = folder)
      section_folders <- c(section_folders, folder)

    }, error = function(e) {
      message(paste0("    Skipping ", code, " -- mistyR run failed: ",
                     conditionMessage(e)))
    })
  }

  if (length(section_folders) == 0) {
    message(paste0("  No sections completed for ", combo, " -- skipping aggregation"))
    next
  }

  message(paste0("  Aggregating ", length(section_folders), " sections"))

  results <- collect_results(section_folders)

  combo_results_dir <- paste0(results_dir, combo, "/")
  dir.create(combo_results_dir, showWarnings = F, recursive = T)

  saveRDS(results, file = paste0(combo_results_dir, "misty_results.rds"))

  # Only these two fields were directly confirmed against mistyR's own
  # vignette source in this session (collect_results()$improvements,
  # $importances.aggregated); collect_results() may return more (e.g. a
  # per-sample contributions table) worth exporting too, but not committing
  # a field name here that wasn't actually seen quoted anywhere -- check
  # names(results) on the first real run.
  write.csv(results$improvements, file = paste0(combo_results_dir, "improvements.csv"), row.names = F)
  write.csv(results$importances.aggregated, file = paste0(combo_results_dir, "importances_aggregated.csv"), row.names = F)

  p <- results %>% plot_improvement_stats("gain.R2")
  ggsave(p, filename = paste0(combo_results_dir, "gain_R2.png"), units = "in", dpi = 300, height = 6, width = 8)

  p <- results %>% plot_view_contributions()
  ggsave(p, filename = paste0(combo_results_dir, "view_contributions.png"), units = "in", dpi = 300, height = 6, width = 8)

  for (v in c("intra", "juxta.path", "para.path", "para.ligand", "juxta.receptor")) {
    tryCatch({
      p <- results %>% plot_interaction_heatmap(view = v, clean = TRUE, cutoff = 0.5)
      ggsave(p, filename = paste0(combo_results_dir, "interaction_heatmap_", v, ".png"),
            units = "in", dpi = 300, height = 8, width = 10)
    }, error = function(e) {
      message(paste0("    Skipping ", v, " heatmap -- ", conditionMessage(e)))
    })
  }
}

message("Done")
