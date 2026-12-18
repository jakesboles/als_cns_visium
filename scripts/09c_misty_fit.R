# MISTy step 3 of 4: fit every model, in each target domain, for one section (array task = one row of 09a's sections.csv), from the views 09b already saved.

suppressMessages({
  library(tidyverse)
  library(mistyR)
  library(future)
})

# mistyR's meta-model needs ridge's compiled code (GSL); stop before any fit or manifest is written if it can't load
tryCatch(loadNamespace("ridge"), error = function(e) {
  stop("ridge (used by mistyR's meta-model) failed to load; load the GSL module in the job script or reinstall ridge.\n", conditionMessage(e))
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

# view: name of the saved 09b view; abbrev: the label mistyR uses in its output. The first row of each model is the intraview (its columns are the targets).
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
  "struct_ligres", TRUE, list(c(view = "comp", abbrev = "intra"),
                             c(view = "comp_juxta", abbrev = "juxta.comp"),
                             c(view = "comp_para", abbrev = "para.comp"),
                             c(view = "lig_para_res", abbrev = "para.ligres")),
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

      # Assembles the whole-section views, then subsets rows to the target domain.
      intra <- sec$views[[unname(view_spec[[1]]["view"])]][, keep_targets, drop = F]
      misty_views <- create_initial_view(intra, unique.id = paste(sec$tissue, sec$code, model, region, sep = "_"))
      for (v in view_spec[-1]) {
        misty_views <- misty_views %>%
          add_views(create_view(paste0("view.", unname(v["abbrev"])), sec$views[[unname(v["view"])]],
                                unname(v["abbrev"])))
      }
      misty_views <- filter_views(misty_views, rows)

      # Drops constant predictor columns after the row subset.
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
