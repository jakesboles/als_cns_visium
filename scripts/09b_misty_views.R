# MISTy step 2 of 4: build and save one section's views (one array task per row of 09a_misty_setup.R's sections.csv). No model is fit here.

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
dir.create(paste0(results_dir, "ligand_composition_r2/"), showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

JUXTA_MULT <- 1.5   # juxtaview neighbor.thr, in median nearest-neighbor distances
LIGAND_MULT <- 2    # ligand paraview l, as a multiple of the vignette's para l

# Jitter fraction for add_juxtaview()'s coordinates only, to avoid degenerate triangulation on the exact Visium lattice.
JUXTA_JITTER_FRAC <- 1e-4

# FALSE: skip a section whose .rds already has every view in REQUIRED_VIEWS. TRUE: rebuild every section.
OVERWRITE <- FALSE

# Pathology features read from 04's metadata.
PATHO_FEATURES <- c("ptdp", "pga")

REQUIRED_VIEWS <- c("comp", "comp_juxta", "comp_para", "path", "path_juxta", "path_para",
                    "lig_para", "lig_para_res", "rec", "patho", "patho_juxta", "patho_para")

# Helpers ---------------------------------------------------------------------

sanitize_names <- function(x, prefix = "") {
  x <- str_replace_all(x, "[^A-Za-z0-9]", "_")
  x <- if_else(str_detect(x, "^[A-Za-z]"), x, paste0("X", x))
  make.unique(paste0(prefix, x), sep = "_")
}

# Builds mistyR juxta/para neighborhood views for one base feature table.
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

# Reads only the barcode column and 09a's chosen composition columns.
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

# Nearest-neighbor distances, used for the view radii below
geom_dist <- as.matrix(distances(geometry))
dist_nn <- apply(geom_dist, 1, function(x) (sort(x)[2]))

# Pathology status per spot, coerced to 0/1; a feature with no annotation in this section is flagged as not annotated.
to01 <- function(x) as.numeric(tolower(trimws(as.character(x))) %in% c("true", "t", "1"))
patho_annotated <- setNames(map_lgl(PATHO_FEATURES, ~ .x %in% colnames(sec) && any(!is.na(sec[[.x]]))),
                            PATHO_FEATURES)
patho <- as.data.frame(map(setNames(PATHO_FEATURES, PATHO_FEATURES),
                           ~ if (.x %in% colnames(sec)) to01(sec[[.x]]) else rep(0, nrow(sec))))
rownames(patho) <- barcodes

# Distance from each spot to the nearest positive spot of each feature (0 for positive spots; NA if the section has none).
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

# Jittered copy of the geometry, for add_juxtaview()'s triangulation only; seeded by section so reruns are identical.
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

# Ligand paraview with neighborhood composition (juxta, para, and para at the ligand bandwidth) regressed out
message("  composition-adjusted ligand paraview")
comp_lig_l <- misty_neighbor_views(comp, geometry, para_l = ligand_l, para_prefix = "cl_")$para
covars <- cbind(comp_nb$juxta, comp_nb$para, comp_lig_l)
covars <- covars[, map_lgl(covars, ~ var(.x) > 0), drop = F]
L <- as.matrix(lig_nb$para)
lig_fit <- lm.fit(cbind(intercept = 1, as.matrix(covars)), L)
lig_res <- as.data.frame(lig_fit$residuals)
colnames(lig_res) <- str_replace(colnames(L), "^lp_", "lx_")
rownames(lig_res) <- barcodes
tibble(tissue = tissue, code = code, ligand = str_remove(colnames(L), "^lp_"),
       r2_on_composition = 1 - colSums(lig_fit$residuals^2) / colSums(sweep(L, 2, colMeans(L))^2),
       n_covariates = ncol(covars), covariate_rank = lig_fit$rank, n_spots = nrow(L)) %>%
  write.csv(paste0(results_dir, "ligand_composition_r2/", tissue, "_", code, ".csv"), row.names = F)
rm(lig_fit, L, comp_lig_l, covars)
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
  lig_para_res = lig_res,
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
