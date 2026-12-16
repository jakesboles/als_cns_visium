# MISTy (mistyR), step 3 of 4: fit every model for ONE section (SLURM
# array task = one row of 09a_misty_setup.R's sections.csv), in each of three target
# domains, from the views 09b_misty_views.R already saved.
#
# Models (MODELS table below -- add a row to add a model):
#   struct       target: composition | views: neighbor composition
#                (juxta + para). How well does the neighborhood predict
#                a spot's cell-type mix, and which neighbors matter.
#   struct_path  struct + neighbor pathway activity (juxta + para)
#   struct_lig   struct + ligand expression over a wide field (para)
#                The two nested models exist only for a delta R^2 against
#                struct, computed in 09d: what pathway activity or ligand
#                signaling around a spot explains of its composition beyond
#                what its neighbors' composition already does.
#   func         target: PROGENy pathway activity | views: same-spot
#                composition + neighbor composition (juxta + para). Which
#                cell types (e.g. Microglia4), here or nearby, go with
#                which pathway being active.
#   lr           target: receptor expression | views: same-spot receptors
#                (intra) + ligand expression over a wide field (para).
#                mistyR's own ligand -> receptor design.
#
# Same-spot pathway/ligand/receptor views are deliberately NOT predictors
# of composition: a spot's own expression is largely its own cell types'
# markers, so it would "explain" composition circularly. Only neighbors'
# signals enter the composition models.
#
# bypass.intra: TRUE for struct*/func, so mistyR's intraview contributes
# only a constant baseline. For composition targets this is required, not
# a preference: prop_q05 sums to 1 per spot, so the other cell types at the
# same spot predict the target nearly exactly and would swamp every other
# view. With the intraview bypassed, intra.R2 ~ 0 and multi.R2 is the
# variance explained by the remaining views. lr keeps the intraview, as
# the mistyR vignette does, so ligand gain is beyond same-spot receptors.
#
# Target domains (REGIONS): "all" = GM + WM spots, "GM", "WM". Views are
# whole-section (09b); only target ROWS are subset (mistyR::filter_views()),
# so a WM spot's neighborhood still includes the GM next to it. Meninges/
# Nerve bundle spots are never targets but do count as neighbors.
#
# Per fit, targets are dropped if zero-variance or nonzero in fewer than
# MIN_TARGET_NONZERO of that domain's spots (run_misty() errors on zero
# variance, and a near-absent cell type in one region gives a meaningless
# R^2). Zero-variance predictor columns are dropped too. Dropped targets
# are recorded in the target-stats table, so absence is visible later.
#
# Outputs, per fit: data/09_misty/09c_fit/<tissue>/<model>/<region>/<code>/
# (run_misty()'s raw performance/coefficients/importances files, wiped
# first so a rerun never mixes old and new targets). Per section:
# data/09_misty/09c_fit/manifest/<tissue>_<code>.csv (one row per
# model x region: status, spot counts, predictors per view, runtime) and
# data/09_misty/09c_fit/target_stats/<tissue>_<code>.csv (per target: mean,
# variance, fraction nonzero, kept or dropped).
#
# Parallelism: run_misty() maps over targets with furrr, so the future
# plan below uses this task's SLURM_CPUS_PER_TASK. Unmeasured -- if it
# behaves like 07a's torch threading did (slower with more workers), set
# workers to 1.
#
# NOTE: this session has no cluster/R access -- nothing here was executed.
# run_misty()/filter_views() arguments were checked against mistyR's own
# GitHub source.

suppressMessages({
  library(tidyverse)
  library(mistyR)
  library(future)
})

setwd("/projects/b1169/boles/als_cns_visium")

setup_dir <- "data/09_misty/09a_setup/"  # sections.csv (task_id -> section) lives here
data_dir <- "data/09_misty/09c_fit/"
dir.create(paste0(data_dir, "manifest/"), showWarnings = F, recursive = T)
dir.create(paste0(data_dir, "target_stats/"), showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

REGIONS <- c("all", "GM", "WM")
MIN_TARGET_SPOTS <- 100     # skip a section x region with fewer target spots
MIN_TARGET_NONZERO <- 0.05  # drop targets nonzero in fewer than this fraction of target spots
SEED <- 42
NUM_TREES <- 100            # ranger default in mistyR
FOCAL_CELL <- "Microglia4"  # only for manifest counts (sanitized name, see 09b cell_type_names.csv)
FOCAL_HIGH <- 0.10          # composition proportion counted as "focal-high"

# view: name of the saved 09b view; abbrev: the label mistyR uses in its
# output (contributions/importances "view" column). The first row of each
# model is the intraview (its columns are the targets).
MODELS <- tribble(
  ~model,        ~bypass_intra, ~views,
  "struct",      TRUE,  list(c(view = "comp", abbrev = "intra"),
                             c(view = "comp_juxta", abbrev = "juxta.comp"),
                             c(view = "comp_para", abbrev = "para.comp")),
  "struct_path", TRUE,  list(c(view = "comp", abbrev = "intra"),
                             c(view = "comp_juxta", abbrev = "juxta.comp"),
                             c(view = "comp_para", abbrev = "para.comp"),
                             c(view = "path_juxta", abbrev = "juxta.path"),
                             c(view = "path_para", abbrev = "para.path")),
  "struct_lig",  TRUE,  list(c(view = "comp", abbrev = "intra"),
                             c(view = "comp_juxta", abbrev = "juxta.comp"),
                             c(view = "comp_para", abbrev = "para.comp"),
                             c(view = "lig_para", abbrev = "para.lig")),
  "func",        TRUE,  list(c(view = "path", abbrev = "intra"),
                             c(view = "comp", abbrev = "spot.comp"),
                             c(view = "comp_juxta", abbrev = "juxta.comp"),
                             c(view = "comp_para", abbrev = "para.comp")),
  "lr",          FALSE, list(c(view = "rec", abbrev = "intra"),
                             c(view = "lig_para", abbrev = "para.lig"))
)

# Section for this task -------------------------------------------------------

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
sections <- read.csv(paste0(setup_dir, "sections.csv"))
if (task_id > nrow(sections)) {
  message(paste0("Task ", task_id, " > ", nrow(sections), " sections in sections.csv -- nothing to do"))
  quit(save = "no", status = 0)
}
section <- sections[task_id, ]
message(paste0("Task ", task_id, ": ", section$tissue, " ", section$code,
               " (", section$group, ", donor ", section$sample, ")"))

if (!file.exists(section$file)) {
  # 09b's task for this section failed or hasn't run; exit non-zero so it
  # shows as FAILED in sacct rather than silently producing nothing.
  message(paste0("No saved views at ", section$file, " -- rerun 09b for task ", task_id))
  quit(save = "no", status = 1)
}
sec <- readRDS(section$file)
stopifnot(all(map_lgl(sec$views, ~ identical(rownames(.x), sec$barcodes))))

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

# Fits ------------------------------------------------------------------------

manifest <- list()
target_stats <- list()

for (m in seq_len(nrow(MODELS))) {

  model <- MODELS$model[m]
  view_spec <- MODELS$views[[m]]
  bypass <- MODELS$bypass_intra[m]

  for (region in REGIONS) {

    message(paste0("  ", model, " / ", region))
    start <- Sys.time()

    rows <- if (region == "all") {
      which(sec$region %in% c("GM", "WM"))
    } else {
      which(sec$region == region)
    }

    folder <- paste0(data_dir, sec$tissue, "/", model, "/", region, "/", sec$code, "/")

    row_out <- tibble(
      tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
      model = model, region = region, bypass_intra = bypass,
      n_target_spots = length(rows),
      n_focal_high = if (FOCAL_CELL %in% colnames(sec$views$comp)) {
        sum(sec$views$comp[rows, FOCAL_CELL] >= FOCAL_HIGH)
      } else NA_integer_,
      mean_focal_prop = if (FOCAL_CELL %in% colnames(sec$views$comp)) {
        mean(sec$views$comp[rows, FOCAL_CELL])
      } else NA_real_,
      n_targets = NA_integer_, n_targets_dropped = NA_integer_,
      predictors = NA_character_,
      folder = folder, status = NA_character_, message = NA_character_,
      runtime_s = NA_real_
    )

    if (length(rows) < MIN_TARGET_SPOTS) {
      row_out$status <- "skipped"
      row_out$message <- paste0("fewer than ", MIN_TARGET_SPOTS, " target spots")
      manifest[[paste(model, region)]] <- row_out
      next
    }

    tryCatch({

      # Targets: decide on the target-domain rows only
      target_df <- sec$views[[unname(view_spec[[1]]["view"])]][rows, , drop = F]
      ts <- tibble(
        target = colnames(target_df),
        mean = colMeans(target_df),
        variance = apply(target_df, 2, var),
        frac_nonzero = colMeans(target_df != 0),
        n_unique = map_int(target_df, ~ length(unique(.x)))
      ) %>%
        mutate(kept = variance > 0 & frac_nonzero >= MIN_TARGET_NONZERO)
      target_stats[[paste(model, region)]] <- ts %>%
        mutate(tissue = sec$tissue, code = sec$code, sample = sec$sample,
               group = sec$group, model = model, region = region, .before = 1)

      keep_targets <- ts$target[ts$kept]
      if (length(keep_targets) == 0) stop("no target passes the variance/nonzero filter")

      # Assemble the whole-section views, then subset rows to the target
      # domain (filter_views() slices every view's data identically).
      intra <- sec$views[[unname(view_spec[[1]]["view"])]][, keep_targets, drop = F]
      misty_views <- create_initial_view(intra, unique.id = paste(sec$tissue, sec$code, model, region, sep = "_"))
      for (v in view_spec[-1]) {
        misty_views <- misty_views %>%
          add_views(create_view(paste0("view.", unname(v["abbrev"])), sec$views[[unname(v["view"])]],
                                unname(v["abbrev"])))
      }
      misty_views <- filter_views(misty_views, rows)

      # Constant predictor columns (e.g. a ligand silent across WM) carry
      # nothing; drop them after the row subset.
      n_pred <- c()
      for (nm in setdiff(names(misty_views), c("intraview", "misty.uniqueid"))) {
        d <- misty_views[[nm]]$data
        d <- d[, map_lgl(d, ~ var(.x) > 0), drop = F]
        if (ncol(d) == 0) stop(paste0("view ", nm, " has no non-constant predictors"))
        misty_views[[nm]]$data <- d
        n_pred[misty_views[[nm]]$abbrev] <- ncol(d)
      }

      unlink(folder, recursive = T)
      run_misty(misty_views, results.folder = folder, seed = SEED,
                bypass.intra = bypass, cached = FALSE, num.trees = NUM_TREES)

      row_out$n_targets <- length(keep_targets)
      row_out$n_targets_dropped <- sum(!ts$kept)
      row_out$predictors <- paste0(names(n_pred), "=", n_pred, collapse = ";")
      row_out$status <- "ok"

    }, error = function(e) {
      row_out$status <<- "failed"
      row_out$message <<- conditionMessage(e)
      message(paste0("    failed: ", conditionMessage(e)))
    })

    row_out$runtime_s <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    manifest[[paste(model, region)]] <- row_out
  }
}

write.csv(bind_rows(manifest),
          file = paste0(data_dir, "manifest/", sec$tissue, "_", sec$code, ".csv"), row.names = F)
write.csv(bind_rows(target_stats),
          file = paste0(data_dir, "target_stats/", sec$tissue, "_", sec$code, ".csv"), row.names = F)

message("Done")
