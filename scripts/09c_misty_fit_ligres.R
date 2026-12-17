# MISTy step 3b: composition model plus a ligand paraview with neighborhood composition regressed out, for one section (array task = one row of 09a's sections.csv), from 09b's saved views.
# Writes into 09c's fit tree and manifest folders as model "struct_ligres", so 09d aggregates it next to the existing fits; nothing else is refit.

suppressMessages({
  library(tidyverse)
  library(mistyR)
  library(future)
})

setwd("/projects/b1169/boles/als_cns_visium")

setup_dir <- "data/09_misty/09a_setup/"
data_dir <- "data/09_misty/09c_fit/"
results_dir <- "results/09_misty/09c_fit_ligres/"
dir.create(paste0(data_dir, "manifest/"), showWarnings = F, recursive = T)
dir.create(paste0(data_dir, "target_stats/"), showWarnings = F, recursive = T)
dir.create(paste0(results_dir, "ligand_composition_r2/"), showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

MODEL <- "struct_ligres"
REGIONS <- c("all", "GM", "WM")
TARGETS <- NULL             # NULL = every composition target (as in 09c); e.g. c("Microglia4") for a faster run
MIN_TARGET_SPOTS <- 100
MIN_TARGET_NONZERO <- 0.05
SEED <- 42
NUM_TREES <- 100
FOCAL_CELL <- "Microglia4"
FOCAL_HIGH <- 0.10
OVERWRITE <- FALSE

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

manifest_file <- paste0(data_dir, "manifest/", section$tissue, "_", section$code, "_", MODEL, ".csv")
if (file.exists(manifest_file) && !OVERWRITE) {
  message(paste0("Already fit (", manifest_file, ") -- skipping; set OVERWRITE <- TRUE to refit"))
  quit(save = "no", status = 0)
}

if (!file.exists(section$file)) {
  message(paste0("No saved views at ", section$file, " -- rerun 09b for task ", task_id))
  quit(save = "no", status = 1)
}
sec <- readRDS(section$file)
stopifnot(all(map_lgl(sec$views, ~ identical(rownames(.x), sec$barcodes))))

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

# Composition-adjusted ligand view --------------------------------------------

# Composition paraview at the ligand bandwidth, so the adjustment matches the ligand view's own radius
comp_lig_l <- create_initial_view(sec$views$comp) %>%
  add_paraview(sec$geometry[, c("x", "y")], l = sec$params$ligand_l_px, family = "gaussian", prefix = "cl_", verbose = F)
key <- names(comp_lig_l)[str_starts(names(comp_lig_l), "paraview\\.")]
comp_lig_l <- as.data.frame(comp_lig_l[[key]]$data)

# Residuals of each ligand paraview column on neighbor composition (juxta, para, para at ligand bandwidth), whole section
covars <- cbind(sec$views$comp_juxta, sec$views$comp_para, comp_lig_l)
covars <- covars[, map_lgl(covars, ~ var(.x) > 0), drop = F]
X <- cbind(intercept = 1, as.matrix(covars))
L <- as.matrix(sec$views$lig_para)
fit <- lm.fit(X, L)
lig_res <- as.data.frame(fit$residuals)
colnames(lig_res) <- str_replace(colnames(L), "^lp_", "lx_")
rownames(lig_res) <- sec$barcodes

tibble(tissue = sec$tissue, code = sec$code, ligand = str_remove(colnames(L), "^lp_"),
       r2_on_composition = 1 - colSums(fit$residuals^2) / colSums(sweep(L, 2, colMeans(L))^2),
       n_covariates = ncol(covars), n_spots = nrow(L), covariate_rank = fit$rank) %>%
  write.csv(paste0(results_dir, "ligand_composition_r2/", sec$tissue, "_", sec$code, ".csv"), row.names = F)
rm(fit, L, X)

# Fits ------------------------------------------------------------------------

manifest <- list()
target_stats <- list()

for (region in REGIONS) {

  message(paste0("  ", MODEL, " / ", region))
  start <- Sys.time()

  rows <- if (region == "all") which(sec$region %in% c("GM", "WM")) else which(sec$region == region)
  folder <- paste0(data_dir, sec$tissue, "/", MODEL, "/", region, "/", sec$code, "/")

  row_out <- tibble(
    tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
    model = MODEL, region = region, bypass_intra = TRUE,
    n_target_spots = length(rows),
    n_focal_high = if (FOCAL_CELL %in% colnames(sec$views$comp)) sum(sec$views$comp[rows, FOCAL_CELL] >= FOCAL_HIGH) else NA_integer_,
    mean_focal_prop = if (FOCAL_CELL %in% colnames(sec$views$comp)) mean(sec$views$comp[rows, FOCAL_CELL]) else NA_real_,
    n_targets = NA_integer_, n_targets_dropped = NA_integer_,
    predictors = NA_character_,
    folder = folder, status = NA_character_, message = NA_character_,
    runtime_s = NA_real_
  )

  if (length(rows) < MIN_TARGET_SPOTS) {
    row_out$status <- "skipped"
    row_out$message <- paste0("fewer than ", MIN_TARGET_SPOTS, " target spots")
    manifest[[region]] <- row_out
    next
  }

  tryCatch({

    target_df <- sec$views$comp[rows, , drop = F]
    if (!is.null(TARGETS)) target_df <- target_df[, intersect(TARGETS, colnames(target_df)), drop = F]
    ts <- tibble(
      target = colnames(target_df),
      mean = colMeans(target_df),
      variance = apply(target_df, 2, var),
      frac_nonzero = colMeans(target_df != 0),
      n_unique = map_int(target_df, ~ length(unique(.x)))
    ) %>%
      mutate(kept = variance > 0 & frac_nonzero >= MIN_TARGET_NONZERO)
    target_stats[[region]] <- ts %>%
      mutate(tissue = sec$tissue, code = sec$code, sample = sec$sample,
             group = sec$group, model = MODEL, region = region, .before = 1)

    keep_targets <- ts$target[ts$kept]
    if (length(keep_targets) == 0) stop("no target passes the variance/nonzero filter")

    misty_views <- create_initial_view(sec$views$comp[, keep_targets, drop = F],
                                       unique.id = paste(sec$tissue, sec$code, MODEL, region, sep = "_")) %>%
      add_views(create_view("view.juxta.comp", sec$views$comp_juxta, "juxta.comp")) %>%
      add_views(create_view("view.para.comp", sec$views$comp_para, "para.comp")) %>%
      add_views(create_view("view.para.ligres", lig_res, "para.ligres")) %>%
      filter_views(rows)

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
              bypass.intra = TRUE, cached = FALSE, num.trees = NUM_TREES)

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
  manifest[[region]] <- row_out
}

write.csv(bind_rows(target_stats),
          file = paste0(data_dir, "target_stats/", sec$tissue, "_", sec$code, "_", MODEL, ".csv"), row.names = F)
write.csv(bind_rows(manifest), file = manifest_file, row.names = F)

message("Done")
