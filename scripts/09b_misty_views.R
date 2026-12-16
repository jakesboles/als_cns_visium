# MISTy (mistyR), step 2 of 4: build ONE section's views (this SLURM
# array task's row of 09a_misty_setup.R's sections.csv), save them, and
# stop. No model is fit here. 09c_misty_fit.R assembles these
# saved views into each model and fits it; 09d_misty_aggregate.R collects
# the fits. Replaces the old single-file scripts/mistyr.R.
#
# Why views are built on the WHOLE section: a spot at a GM/WM border
# really is neighbored by spots of the other compartment, and its
# juxta/para views should say so. Restricting to one region happens later,
# in 09c, by subsetting the TARGET rows only (mistyR::filter_views() after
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
#   patho       pathology status per spot (ptdp, pga as 0/1, from 04's
#               Halo-derived columns) -- same spot
#   patho_juxta / patho_para   the same two neighborhood transforms of it
#               (prefixes xj_ / xp_), i.e. inclusion load among direct
#               neighbors and over the wider para neighborhood
# plus, outside `views` (not a MISTy view): patho_dist, each spot's
# distance to the nearest pathology-positive spot in its section, in
# pixels and in spot spacings, for ring/gradient analyses around
# inclusions; and patho_annotated, whether each feature was annotated in
# this section at all.
#
# The pathology views are built now so they exist for later pathology
# analyses (a planned 09e/09f); 09c's current models don't use them. They
# are imaging-derived (Halo), not from the transcriptome, so unlike same-
# spot pathway/ligand views they aren't circular with composition and
# can be used same-spot. A feature with no annotation in a section (all
# NA in 04, e.g. pga anywhere outside mcx, or sc ptdp while that
# annotation is incomplete) is stored as all 0 with patho_annotated FALSE,
# so downstream steps should check patho_annotated before reading 0 as
# "no inclusions".
# Column names are sanitized (non-alphanumerics -> "_") and every view
# except comp/path/rec carries a short prefix -- see the note on
# sanitize_names() below for why both matter inside mistyR.
#
# Neighborhood views use mistyR's own add_juxtaview() and add_paraview(),
# exactly as its vignettes do (FunctionalAndStructuralPipeline,
# MistyRStructuralAnalysisPipelineC2L): each base table (composition,
# pathways, ligands) becomes its own create_initial_view(), the juxta/
# paraview is added to it, and the resulting view's data is pulled back out
# to be recombined in 09c with create_view()/add_views() -- the same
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
# Tissue-level choices -- the OmniPath ligand/receptor lists (filtered once
# per tissue to genes detected in >= MIN_DETECT of its spots, so every
# section of a tissue gets the same predictors), the PROGENy network, the
# composition columns and their sanitized names -- are all made once by
# 09a_misty_setup.R and read from data/09_misty/09a_setup/setup.rds, so no
# array task recomputes them or touches the network.
#
# PROGENy: decoupleR::run_mlm() with .mor = "weight". The old script
# passed .mor = NULL, which ignored the signed PROGENy weights.
#
# A SLURM array, one task per section (jobs/09b_misty_views.sh). This used
# to be one job looping over every section, which held memory from section
# to section and ran out of memory after ~23 sections on the first real
# run. Each task now holds only its own section, and add_juxtaview()/
# add_paraview() still parallelize over spots inside the task via furrr.
# A task whose output .rds already exists with every view in
# REQUIRED_VIEWS is skipped (OVERWRITE <- FALSE), so resubmitting the whole
# array only rebuilds sections that are missing, failed, or saved before a
# view was added (e.g. the pathology views). Set OVERWRITE <- TRUE after
# changing any parameter below or in 09a, or the old views are kept.
#
# Per task, besides the section's .rds: a one-row bandwidth/size summary
# (data/09_misty/09b_views/section_info/<tissue>_<code>.csv) and that
# section's spot-level PROGENy scores
# (results/09_misty/09b_views/progeny/<tissue>_<code>.csv) -- one file per
# section, since array tasks can't safely append to one shared table;
# bind them with bind_rows(map(list.files(...), read.csv)) when needed.
#
# NOTE: this session has no cluster/R access -- nothing here was executed.
# Function signatures were checked against mistyR's and decoupleR's own
# GitHub source; OmnipathR's output column names are checked at run time.

suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(mistyR)
  library(distances)
  library(future)
  library(decoupleR)
})

setwd("/projects/b1169/boles/als_cns_visium")

setup_dir <- "data/09_misty/09a_setup/"
data_dir <- "data/09_misty/09b_views/"
results_dir <- "results/09_misty/09b_views/"
dir.create(paste0(data_dir, "section_info/"), showWarnings = F, recursive = T)
dir.create(paste0(results_dir, "progeny/"), showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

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

# FALSE: skip a section whose .rds already exists AND already has every
# view in REQUIRED_VIEWS (sections saved before the pathology views were
# added are rebuilt automatically). TRUE: rebuild every section.
OVERWRITE <- FALSE

# Pathology features from 04's metadata. Keep at least two: mistyR's
# add_juxtaview() sums neighbor rows with expr[idx, ] + colSums(), which
# drops to a vector (and errors) on a one-column table.
PATHO_FEATURES <- c("ptdp", "pga")

REQUIRED_VIEWS <- c("comp", "comp_juxta", "comp_para", "path", "path_juxta", "path_para",
                    "lig_para", "rec", "patho", "patho_juxta", "patho_para")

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
# Kept identical to the copy in 09a_misty_setup.R.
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

# Section for this task -------------------------------------------------------

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
sections <- read.csv(paste0(setup_dir, "sections.csv"))
if (task_id > nrow(sections)) {
  message(paste0("Task ", task_id, " > ", nrow(sections), " sections in sections.csv -- nothing to do"))
  quit(save = "no", status = 0)
}
section <- sections[task_id, ]
tissue <- section$tissue
code <- section$code
section_file <- section$file
message(paste0("Task ", task_id, ": ", tissue, " ", code,
               " (", section$group, ", donor ", section$sample, ", ", section$n_spots, " spots)"))

if (file.exists(section_file) && !OVERWRITE) {
  saved_views <- names(readRDS(section_file)$views)
  missing_views <- setdiff(REQUIRED_VIEWS, saved_views)
  if (length(missing_views) == 0) {
    message("Views already saved and OVERWRITE is FALSE -- nothing to do")
    quit(save = "no", status = 0)
  }
  message(paste0("Saved views lack ", paste(missing_views, collapse = ", "), " -- rebuilding"))
}
dir.create(dirname(section_file), showWarnings = F, recursive = T)

setup <- readRDS(paste0(setup_dir, "setup.rds"))
res <- setup$tissues[[tissue]]
progeny_net <- setup$progeny_net

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

# Inputs, this section only ---------------------------------------------------

sec <- readRDS("data/04_spot_annotation/metadata.rds") %>%
  rownames_to_column("barcode") %>%
  filter(tissue == !!tissue, code == !!code)

# Only the barcode column and the composition columns 09a chose; read
# with readr so the other ~hundreds of 07c columns are never loaded.
c2l <- read_csv(res$c2l_file, col_select = c(1, all_of(res$comp_cols)),
                show_col_types = F)
colnames(c2l)[1] <- "barcode"

norm_data <- open_matrix_dir("data/05_integration/bpcells_data")

sec <- sec %>%
  inner_join(c2l, by = "barcode") %>%
  filter(barcode %in% colnames(norm_data))
rm(c2l)
gc()

if (nrow(sec) != section$n_spots) {
  stop("matched ", nrow(sec), " spots but 09a counted ", section$n_spots,
       " -- inputs changed since 09a ran; rerun 09a_misty_setup.R first")
}

barcodes <- sec$barcode

geometry <- sec %>%
  # x/y names: deldir (used by add_juxtaview) looks for x and y columns
  dplyr::select(x = pxl_col_in_fullres, y = pxl_row_in_fullres) %>%
  as.data.frame()
rownames(geometry) <- barcodes

# Radii, as in MistyRStructuralAnalysisPipelineC2L.Rmd
geom_dist <- as.matrix(distances(geometry))
dist_nn <- apply(geom_dist, 1, function(x) (sort(x)[2]))

# Pathology status per spot. 04's columns may be logical, "TRUE"/"FALSE"
# strings or NA depending on how a section was annotated; anything not
# clearly TRUE becomes 0, and a feature that is all NA (or absent) in this
# section is flagged as not annotated.
to01 <- function(x) as.numeric(tolower(trimws(as.character(x))) %in% c("true", "t", "1"))
patho_annotated <- setNames(map_lgl(PATHO_FEATURES, ~ .x %in% colnames(sec) && any(!is.na(sec[[.x]]))),
                            PATHO_FEATURES)
patho <- as.data.frame(map(setNames(PATHO_FEATURES, PATHO_FEATURES),
                           ~ if (.x %in% colnames(sec)) to01(sec[[.x]]) else rep(0, nrow(sec))))
rownames(patho) <- barcodes

# Distance from each spot to the nearest positive spot of each feature
# (0 for positive spots; NA if the section has none), in px and spacings.
patho_dist <- map_dfc(PATHO_FEATURES, function(f) {
  pos <- which(patho[[f]] == 1)
  d <- if (length(pos) > 0) apply(geom_dist[, pos, drop = F], 1, min) else rep(NA_real_, length(barcodes))
  tibble(!!paste0("dist_", f, "_px") := d,
         !!paste0("dist_", f, "_spacings") := d / median(dist_nn))
}) %>%
  as.data.frame()
rownames(patho_dist) <- barcodes

rm(geom_dist)
gc()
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
  dplyr::select(all_of(res$comp_cols)) %>%
  as.data.frame()
colnames(comp) <- res$celltype_clean
rownames(comp) <- barcodes

# Expression -- only the genes any view needs, densified for this section
expr_genes <- unique(c(res$progeny_genes, res$ligands, res$receptors))
expr <- as.matrix(norm_data[expr_genes, barcodes])

# PROGENy pathway activity (genes x spots in, long table out)
path <- run_mlm(expr[res$progeny_genes, , drop = F], progeny_net,
                .source = "source", .target = "target", .mor = "weight",
                minsize = 5) %>%
  pivot_wider(id_cols = condition, names_from = source, values_from = score) %>%
  column_to_rownames("condition")
path <- path[barcodes, , drop = F]
colnames(path) <- sanitize_names(colnames(path))

lig <- as.data.frame(t(expr[res$ligands, , drop = F]))
colnames(lig) <- sanitize_names(res$ligands)
rec <- as.data.frame(t(expr[res$receptors, , drop = F]))
colnames(rec) <- sanitize_names(res$receptors)
rm(expr)
gc()

# Neighborhood views ----------------------------------------------------------

message("  composition views")
comp_nb <- misty_neighbor_views(comp, geometry, juxta_geometry, juxta_thr = juxta_r,
                                para_l = para_l, juxta_prefix = "cj_", para_prefix = "cp_")
message("  pathway views")
path_nb <- misty_neighbor_views(path, geometry, juxta_geometry, juxta_thr = juxta_r,
                                para_l = para_l, juxta_prefix = "pj_", para_prefix = "pp_")
message("  ligand paraview")
lig_nb <- misty_neighbor_views(lig, geometry, para_l = ligand_l, para_prefix = "lp_")
message("  pathology views")
patho_nb <- misty_neighbor_views(patho, geometry, juxta_geometry, juxta_thr = juxta_r,
                                 para_l = para_l, juxta_prefix = "xj_", para_prefix = "xp_")

views <- list(
  comp = comp,
  comp_juxta = comp_nb$juxta,
  comp_para = comp_nb$para,
  path = path,
  path_juxta = path_nb$juxta,
  path_para = path_nb$para,
  lig_para = lig_nb$para,
  rec = rec,
  patho = patho,
  patho_juxta = patho_nb$juxta,
  patho_para = patho_nb$para
)
stopifnot(all(map_lgl(views, ~ identical(rownames(.x), barcodes))),
          identical(rownames(patho_dist), barcodes))

section_obj <- list(
  tissue = tissue,
  code = code,
  sample = section$sample,
  group = section$group,
  barcodes = barcodes,
  region = setNames(sec$region, barcodes),
  geometry = geometry,
  views = views,
  patho_dist = patho_dist,
  patho_annotated = patho_annotated,
  params = list(median_nn_px = median(dist_nn), juxta_thr_px = juxta_r,
                para_l_px = para_l, ligand_l_px = ligand_l,
                juxta_jitter_px = jit, label_type = setup$label_type,
                patho_features = PATHO_FEATURES)
)
saveRDS(section_obj, file = section_file)

write.csv(tibble(tissue = tissue, code = code, sample = section$sample, group = section$group,
                 n_spots = length(barcodes),
                 n_GM = sum(sec$region == "GM"), n_WM = sum(sec$region == "WM"),
                 median_nn_px = median(dist_nn), juxta_thr_px = juxta_r,
                 para_l_px = para_l, ligand_l_px = ligand_l,
                 n_pathways = ncol(path),
                 ptdp_annotated = patho_annotated[["ptdp"]], pga_annotated = patho_annotated[["pga"]],
                 n_ptdp_pos = sum(patho$ptdp), n_pga_pos = sum(patho$pga),
                 n_ptdp_pos_GM = sum(patho$ptdp[sec$region == "GM"]),
                 n_pga_pos_GM = sum(patho$pga[sec$region == "GM"]),
                 file = section_file),
          file = paste0(data_dir, "section_info/", tissue, "_", code, ".csv"), row.names = F)

write.csv(path %>%
            rownames_to_column("barcode") %>%
            mutate(tissue = tissue, code = code),
          file = paste0(results_dir, "progeny/", tissue, "_", code, ".csv"), row.names = F)

message("Done")
