# Windowed version of 10a: fits each pathology target separately, in GM, on positive spots plus negatives within a distance window of the nearest positive (09b's patho_dist), and scores each view by out-of-bag AUC. One array task per section (row of 09a's sections.csv).

suppressMessages({
  library(tidyverse)
  library(mistyR)
  library(future)
  library(ranger)
})

setwd("/projects/b1169/boles/als_cns_visium")

setup_dir <- "data/09_misty/09a_setup/"  # sections.csv (task_id -> section) lives here, shared with 09b/09c
data_dir <- "data/10_misty/10d_fit/"
dir.create(paste0(data_dir, "manifest/"), showWarnings = F, recursive = T)
dir.create(paste0(data_dir, "target_stats/"), showWarnings = F, recursive = T)
dir.create(paste0(data_dir, "auc/"), showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

REGIONS <- c("GM")  # pTDP/pGA Halo annotation is GM-focused; matches deseq2_by_pathology.R/c2l_by_pathology.R
TARGETS <- c("ptdp", "pga")
MIN_TARGET_SPOTS <- 100     # skip a section x region x target with fewer spots in the window
MIN_TARGET_NONZERO <- 0.01  # positive fraction required across all of the region's spots (same gate as 10a, applied before windowing)
# Negative-spot windows, in spot spacings from the nearest positive; each is fit separately
WINDOWS <- tribble(
  ~window,       ~neg_min,
  "ring1.5to4",  1.5,       # excludes the 6 immediate neighbors (~1 spacing; next ring ~1.73)
  "disc0to4",    0          # keeps immediate neighbors (sensitivity check)
)
NEG_MAX_SPACINGS <- 4       # negatives farther than this from every positive are excluded
DIST_TOL <- 0.2             # added to NEG_MAX_SPACINGS so spots at ~4 spacings aren't lost to rounding (next lattice distance is ~4.36)
SEED <- 42
NUM_TREES <- 500

# view: name of the saved 09b view; abbrev: the label mistyR uses in its output. The first row of each model is the intraview (ptdp/pga are its targets).
MODELS <- tribble(
  ~model,                ~bypass_intra, ~views,
  "patho_struct",        TRUE, list(c(view = "patho", abbrev = "intra"),
                                    c(view = "comp", abbrev = "spot.comp"),
                                    c(view = "comp_juxta", abbrev = "juxta.comp"),
                                    c(view = "comp_para", abbrev = "para.comp")),
  "patho_struct_path",   TRUE, list(c(view = "patho", abbrev = "intra"),
                                    c(view = "comp", abbrev = "spot.comp"),
                                    c(view = "comp_juxta", abbrev = "juxta.comp"),
                                    c(view = "comp_para", abbrev = "para.comp"),
                                    c(view = "path_juxta", abbrev = "juxta.path"),
                                    c(view = "path_para", abbrev = "para.path")),
  "patho_struct_lig",    TRUE, list(c(view = "patho", abbrev = "intra"),
                                    c(view = "comp", abbrev = "spot.comp"),
                                    c(view = "comp_juxta", abbrev = "juxta.comp"),
                                    c(view = "comp_para", abbrev = "para.comp"),
                                    c(view = "lig_para", abbrev = "para.lig")),
  "patho_struct_ligres", TRUE, list(c(view = "patho", abbrev = "intra"),
                                    c(view = "comp", abbrev = "spot.comp"),
                                    c(view = "comp_juxta", abbrev = "juxta.comp"),
                                    c(view = "comp_para", abbrev = "para.comp"),
                                    c(view = "lig_para_res", abbrev = "para.ligres"))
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
if (!all(c("patho", "ptdp", "pga") %in% c(names(sec$views), colnames(sec$views$patho))) || is.null(sec$patho_dist)) {
  stop("Saved views lack patho/ptdp/pga or patho_dist -- rerun 09b_misty_views.R for this section")
}
stopifnot(identical(rownames(sec$patho_dist), sec$barcodes))
needed <- unique(unlist(map(MODELS$views, ~ map_chr(.x, "view"))))
if (length(setdiff(needed, names(sec$views))) > 0) {
  stop("Saved views lack ", paste(setdiff(needed, names(sec$views)), collapse = ", "), " -- rerun 09b")
}

# Rank-based AUC (Mann-Whitney); NA without both classes
auc <- function(pred, y) {
  pos <- y > 0; n1 <- sum(pos); n0 <- sum(!pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(pred)[pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Cross-validated linear combination of the views' out-of-bag predictions
cv_combined <- function(P, y, folds = 10, seed = SEED) {
  set.seed(seed)
  f <- sample(rep_len(seq_len(folds), length(y)))
  out <- numeric(length(y))
  for (k in seq_len(folds)) {
    tr <- f != k
    b <- lm.fit(cbind(1, P[tr, , drop = F]), y[tr])$coefficients
    b[is.na(b)] <- 0
    out[!tr] <- cbind(1, P[!tr, , drop = F]) %*% b
  }
  out
}

# Fraction of positive spots with at least one positive spot among their immediate neighbors
frac_pos_with_pos_neighbor <- function(pos_rows) {
  if (length(pos_rows) < 2) return(NA_real_)
  D <- as.matrix(dist(sec$geometry[pos_rows, c("x", "y")]))
  diag(D) <- Inf
  mean(apply(D, 1, min) <= 1.5 * sec$params$median_nn_px)
}

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

# Fits ------------------------------------------------------------------------

manifest <- list()
target_stats <- list()
auc_out <- list()

for (m in seq_len(nrow(MODELS))) {

  model <- MODELS$model[m]
  view_spec <- MODELS$views[[m]]
  bypass <- MODELS$bypass_intra[m]

  for (region in REGIONS) {
    for (target in TARGETS) {
      for (w in seq_len(nrow(WINDOWS))) {

        win <- WINDOWS$window[w]
        neg_min <- WINDOWS$neg_min[w]
        message(paste0("  ", model, " / ", region, " / ", target, " / ", win))
        start <- Sys.time()

        region_rows <- which(sec$region == region)
        y <- sec$views$patho[[target]]
        d <- sec$patho_dist[[paste0("dist_", target, "_spacings")]]
        is_pos <- y == 1
        in_window <- is_pos | (!is.na(d) & d >= neg_min & d <= NEG_MAX_SPACINGS + DIST_TOL)
        rows <- region_rows[in_window[region_rows]]
        neg_region <- region_rows[!is_pos[region_rows]]

        folder <- paste0(data_dir, sec$tissue, "/", model, "/", region, "/", target, "/", win, "/", sec$code, "/")

        row_out <- tibble(
          tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
          model = model, region = region, target = target, window = win, neg_min_spacings = neg_min,
          bypass_intra = bypass,
          n_region_spots = length(region_rows),
          n_pos_region = sum(y[region_rows]), frac_pos_region = mean(y[region_rows]),
          n_target_spots = length(rows),
          n_pos = sum(y[rows]), n_neg = sum(y[rows] == 0),
          n_neg_adjacent_excluded = sum(!is.na(d[neg_region]) & d[neg_region] < neg_min),
          n_neg_far_excluded = sum(is.na(d[neg_region]) | d[neg_region] > NEG_MAX_SPACINGS + DIST_TOL),
          frac_pos_with_pos_neighbor = frac_pos_with_pos_neighbor(rows[y[rows] == 1]),
          predictors = NA_character_,
          folder = folder, status = NA_character_, message = NA_character_,
          runtime_s = NA_real_
        )

        target_stats[[paste(model, region, target, win)]] <- row_out %>%
          dplyr::select(tissue:neg_min_spacings, n_region_spots:frac_pos_with_pos_neighbor) %>%
          mutate(frac_pos_window = if (length(rows) > 0) mean(y[rows]) else NA_real_,
                 kept = frac_pos_region >= MIN_TARGET_NONZERO & n_pos > 0 & n_neg > 0)

        tryCatch({

          if (mean(y[region_rows]) < MIN_TARGET_NONZERO || sum(y[rows]) == 0) {
            stop(structure(
              class = c("sparse_target", "error", "condition"),
              list(message = paste0(target, " positive in fewer than ", MIN_TARGET_NONZERO * 100, "% of ", region, " spots"), call = NULL)
            ))
          }
          if (length(rows) < MIN_TARGET_SPOTS || sum(y[rows] == 0) == 0) {
            stop(structure(
              class = c("sparse_target", "error", "condition"),
              list(message = paste0("fewer than ", MIN_TARGET_SPOTS, " spots or no negatives in the window"), call = NULL)
            ))
          }

          # Assembles the whole-section views, then subsets rows to the window.
          intra <- sec$views[[unname(view_spec[[1]]["view"])]][, target, drop = F]
          misty_views <- create_initial_view(intra, unique.id = paste(sec$tissue, sec$code, model, region, target, win, sep = "_"))
          for (v in view_spec[-1]) {
            misty_views <- misty_views %>%
              add_views(create_view(paste0("view.", unname(v["abbrev"])), sec$views[[unname(v["view"])]],
                                    unname(v["abbrev"])))
          }
          misty_views <- filter_views(misty_views, rows)

          # Drops constant predictor columns after the row subset.
          n_pred <- c()
          for (nm in setdiff(names(misty_views), c("intraview", "misty.uniqueid"))) {
            dv <- misty_views[[nm]]$data
            dv <- dv[, map_lgl(dv, ~ var(.x) > 0), drop = F]
            if (ncol(dv) == 0) stop(paste0("view ", nm, " has no non-constant predictors"))
            misty_views[[nm]]$data <- dv
            n_pred[misty_views[[nm]]$abbrev] <- ncol(dv)
          }

          unlink(folder, recursive = T)
          run_misty(misty_views, results.folder = folder, seed = SEED,
                    bypass.intra = bypass, cached = FALSE, num.trees = NUM_TREES)

          row_out$predictors <- paste0(names(n_pred), "=", n_pred, collapse = ";")
          row_out$status <- "ok"

          # Out-of-bag AUC per view (same ranger settings as mistyR's random_forest_model()) and for the views combined
          yw <- misty_views$intraview$data[[target]]
          oob <- list()
          for (nm in setdiff(names(misty_views), c("intraview", "misty.uniqueid"))) {
            dat <- misty_views[[nm]]$data %>% mutate(!!target := yw)
            fit <- ranger(formula = as.formula(paste0(target, " ~ .")), data = dat, num.trees = NUM_TREES,
                          importance = "impurity", mtry = NULL, verbose = FALSE, num.threads = 1, seed = SEED)
            oob[[misty_views[[nm]]$abbrev]] <- fit$predictions
          }
          P <- do.call(cbind, oob)
          auc_out[[paste(model, region, target, win)]] <- tibble(
            tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
            model = model, region = region, target = target, window = win,
            view = c(names(oob), "combined"), n_target_spots = length(yw), n_pos = sum(yw > 0),
            oob_auc = c(map_dbl(oob, ~ auc(.x, yw)), auc(cv_combined(P, yw), yw))
          )

        }, sparse_target = function(e) {
          row_out$status <<- "skipped"
          row_out$message <<- conditionMessage(e)
          message(paste0("    skipped: ", conditionMessage(e)))
        }, error = function(e) {
          row_out$status <<- "failed"
          row_out$message <<- conditionMessage(e)
          message(paste0("    failed: ", conditionMessage(e)))
        })

        row_out$runtime_s <- as.numeric(difftime(Sys.time(), start, units = "secs"))
        manifest[[paste(model, region, target, win)]] <- row_out
      }
    }
  }
}

write.csv(bind_rows(manifest),
          file = paste0(data_dir, "manifest/", sec$tissue, "_", sec$code, ".csv"), row.names = F)
write.csv(bind_rows(target_stats),
          file = paste0(data_dir, "target_stats/", sec$tissue, "_", sec$code, ".csv"), row.names = F)
write.csv(bind_rows(auc_out),
          file = paste0(data_dir, "auc/", sec$tissue, "_", sec$code, ".csv"), row.names = F)

message("Done")
