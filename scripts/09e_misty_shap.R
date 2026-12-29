# MISTy step 5: SHAP values for one composition target (command-line argument), from the same per-view random forests 09c fits, refit for that target only.
# Array task i handles one section of 09a's sections.csv; run with the arguments "<target> summarize" afterwards to aggregate across donors and plot.

suppressMessages({
  library(tidyverse)
  library(ranger)
  library(treeshap)
})

setwd("/projects/b1169/boles/als_cns_visium")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript scripts/09e_misty_shap.R <target> [summarize]")
TARGET <- args[1]
summarize_mode <- "summarize" %in% args

setup_dir <- "data/09_misty/09a_setup/"
fit_dir <- "data/09_misty/09c_fit/"
data_dir <- paste0("data/09_misty/09e_shap/", TARGET, "/")
results_dir <- paste0("results/09_misty/09e_shap/", TARGET, "/")
dir.create(paste0(data_dir, "sections/"), showWarnings = F, recursive = T)
dir.create(paste0(results_dir, "plots/"), showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

# Must match 09c_misty_fit.R's settings and these models' rows of its MODELS table
REGIONS <- c("all", "GM", "WM")
MIN_TARGET_SPOTS <- 100
MIN_TARGET_NONZERO <- 0.05
SEED <- 42
NUM_TREES <- 100
SHAP_MODELS <- tribble(
  ~model,          ~views,
  "struct",        list(c(view = "comp_juxta", abbrev = "juxta.comp"),
                        c(view = "comp_para", abbrev = "para.comp")),
  "struct_ligres", list(c(view = "comp_juxta", abbrev = "juxta.comp"),
                        c(view = "comp_para", abbrev = "para.comp"),
                        c(view = "lig_para_res", abbrev = "para.ligres"))
)

N_SHAP_SPOTS <- 1000   # spots per section x region on which SHAP is computed
N_DEPENDENCE <- 25     # top predictors per view whose per-spot SHAP values are kept for dependence plots
OVERWRITE <- FALSE

view_labels <- c(juxta.comp = "Cell types, direct neighbors", para.comp = "Cell types, wider neighborhood",
                 para.ligres = "Ligands, composition-adjusted")

sections <- read.csv(paste0(setup_dir, "sections.csv"))

# Out-of-bag fit of a continuous target: R^2 and Spearman rho of prediction vs observed
oob_r2 <- function(pred, y) 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
oob_rho <- function(pred, y) if (sd(pred) == 0) NA_real_ else cor(pred, y, method = "spearman")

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

# Summarize mode: aggregate across donors, plot ------------------------------

if (summarize_mode) {
  files <- list.files(paste0(data_dir, "sections/"), pattern = "\\.rds$", full.names = T)
  message(length(files), " section files for ", TARGET)
  secs <- map(files, readRDS)
  by_section <- map_dfr(secs, "summary")
  dependence <- map_dfr(secs, "dependence")
  checks <- map_dfr(secs, "checks")
  performance <- map_dfr(secs, "performance")

  write.csv(by_section, paste0(results_dir, "shap_by_section.csv"), row.names = F)
  write.csv(checks, paste0(results_dir, "refit_check.csv"), row.names = F)
  message("Refit vs 09c importances: ", sum(checks$identical, na.rm = T), " of ", sum(!is.na(checks$identical)),
          " view fits identical; ", sum(is.na(checks$identical)), " without a 09c file to compare")

  write.csv(performance, paste0(results_dir, "oob_fit_by_section.csv"), row.names = F)
  perf_sum <- performance %>%
    group_by(tissue, model, region, view) %>%
    summarize(n_sections = n(), median_oob_r2 = median(oob_r2, na.rm = T),
              median_oob_rho = median(oob_rho, na.rm = T),
              min_oob_rho = min(oob_rho, na.rm = T), max_oob_rho = max(oob_rho, na.rm = T), .groups = "drop")
  write.csv(perf_sum, paste0(results_dir, "oob_fit_summary.csv"), row.names = F)
  print(perf_sum, n = Inf)

  p <- performance %>%
    mutate(view = factor(view, levels = c(names(view_labels), "combined"))) %>%
    pivot_longer(c(oob_rho, oob_r2), names_to = "metric", values_to = "value") %>%
    mutate(metric = recode(metric, oob_rho = "Spearman rho, predicted vs observed", oob_r2 = "R\u00b2")) %>%
    ggplot(aes(view, value)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(aes(colour = group), position = position_jitter(width = .15, seed = SEED), size = 1) +
    stat_summary(fun = median, geom = "crossbar", width = .5, linewidth = .3) +
    facet_grid(metric ~ tissue + model + region, scales = "free", space = "free_x") +
    labs(x = NULL, y = paste0("Out-of-bag fit (", TARGET, ")"), colour = NULL,
         title = paste0(TARGET, ": out-of-bag prediction by view")) +
    theme_classic(base_size = 8) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  ggsave(paste0(results_dir, "plots/oob_fit_by_view.png"), p, width = 12, height = 5.5, dpi = 300)

  shap_sum <- by_section %>%
    group_by(tissue, model, region, view, Predictor) %>%
    summarize(n_donors = n(),
              median_mean_abs_shap = median(mean_abs_shap), mean_mean_abs_shap = mean(mean_abs_shap),
              median_rho = median(direction_rho, na.rm = T),
              frac_pos = mean(direction_rho > 0, na.rm = T),
              sign_consistency = pmax(frac_pos, 1 - frac_pos),
              p_sign = if (sum(!is.na(direction_rho)) >= 5) wilcox.test(direction_rho, exact = F)$p.value else NA_real_,
              .groups = "drop") %>%
    group_by(tissue, model, region) %>% mutate(p_adj = p.adjust(p_sign, "BH")) %>% ungroup() %>%
    mutate(predictor = str_remove(Predictor, "^(cj|cp|lx)_"), view_label = view_labels[view]) %>%
    arrange(tissue, model, region, desc(median_mean_abs_shap))
  write.csv(shap_sum, paste0(results_dir, "shap_summary.csv"), row.names = F)

  ggplot2_label <- function(data, ...) {
    if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel(data = data, ..., max.overlaps = 30)
    else geom_text(data = data, ..., vjust = -0.6)
  }

  # Importance (mean |SHAP|) vs direction, one figure per model
  for (m in unique(shap_sum$model)) {
    d <- filter(shap_sum, model == m)
    lab <- d %>% group_by(tissue, region, view) %>% slice_max(median_mean_abs_shap, n = 6) %>% ungroup()
    p <- ggplot(d, aes(median_rho, median_mean_abs_shap, colour = view_label)) +
      geom_vline(xintercept = 0, colour = "grey80") +
      geom_point(aes(alpha = sign_consistency), size = 1.4) +
      ggplot2_label(lab, aes(label = predictor), size = 2.4, show.legend = F) +
      facet_grid(tissue ~ region, scales = "free_y") +
      scale_alpha_continuous(range = c(.25, 1), limits = c(.5, 1), name = "Donors with same sign") +
      labs(x = "Direction: median Spearman rho between predictor value and its SHAP value",
           y = paste0("Importance: median mean |SHAP| (", TARGET, " proportion)"), colour = NULL,
           title = paste0(TARGET, " predictors, ", m)) +
      theme_classic(base_size = 9) + theme(legend.position = "bottom")
    ggsave(paste0(results_dir, "plots/importance_vs_direction_", m, ".png"), p, width = 10, height = 7, dpi = 300)
  }

  # Dependence plots: top predictors per tissue x model x region, pooled across donors
  for (k in seq_len(nrow(distinct(shap_sum, tissue, model, region)))) {
    key <- distinct(shap_sum, tissue, model, region)[k, ]
    top <- shap_sum %>% semi_join(key, by = c("tissue", "model", "region")) %>% slice_max(median_mean_abs_shap, n = 9)
    dd <- dependence %>% semi_join(key, by = c("tissue", "model", "region")) %>% filter(Predictor %in% top$Predictor) %>%
      mutate(Predictor = factor(Predictor, levels = top$Predictor))
    if (nrow(dd) == 0) next
    p <- ggplot(dd, aes(value, shap)) +
      geom_hline(yintercept = 0, colour = "grey80") +
      geom_point(aes(colour = group), size = .3, alpha = .3) +
      geom_smooth(method = "loess", se = F, colour = "black", linewidth = .5) +
      facet_wrap(~ Predictor, scales = "free") +
      labs(x = "Predictor value", y = paste0("SHAP value (", TARGET, " proportion)"),
           title = paste(TARGET, key$tissue, key$model, key$region)) +
      theme_classic(base_size = 8) + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
    ggsave(paste0(results_dir, "plots/dependence_", key$tissue, "_", key$model, "_", key$region, ".png"),
           p, width = 9, height = 8, dpi = 300)
  }
  graphics.off()
  message("Done")
  quit(save = "no", status = 0)
}

# Array mode: one section per task -------------------------------------------

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
if (task_id > nrow(sections)) {
  message("Task ", task_id, " > ", nrow(sections), " sections -- nothing to do")
  quit(save = "no", status = 0)
}
section <- sections[task_id, ]
out_file <- paste0(data_dir, "sections/", section$tissue, "_", section$code, ".rds")
message("Task ", task_id, ": ", section$tissue, " ", section$code, " -- target ", TARGET)
if (file.exists(out_file) && !OVERWRITE && "performance" %in% names(readRDS(out_file))) {
  message("Already done (", out_file, ") -- set OVERWRITE <- TRUE to redo")
  quit(save = "no", status = 0)
}

sec <- readRDS(section$file)
needed <- unique(c("comp", unlist(map(SHAP_MODELS$views, ~ map_chr(.x, "view")))))
if (length(setdiff(needed, names(sec$views))) > 0) {
  stop("Saved views lack ", paste(setdiff(needed, names(sec$views)), collapse = ", "), " -- rerun 09b")
}
if (!TARGET %in% colnames(sec$views$comp)) stop(TARGET, " is not a composition column in 09b's views")
y_all <- sec$views$comp[[TARGET]]

summary_out <- list()
dependence_out <- list()
checks_out <- list()
perf_out <- list()

for (m in seq_len(nrow(SHAP_MODELS))) {
  model <- SHAP_MODELS$model[m]
  for (region in REGIONS) {

    rows <- if (region == "all") which(sec$region %in% c("GM", "WM")) else which(sec$region == region)
    y <- y_all[rows]
    if (length(rows) < MIN_TARGET_SPOTS || var(y) == 0 || mean(y != 0) < MIN_TARGET_NONZERO) {
      message("  ", model, " / ", region, ": target fails 09c's spot/variance/nonzero filters -- skipped")
      next
    }
    set.seed(SEED)
    shap_rows <- sort(sample(length(rows), min(N_SHAP_SPOTS, length(rows))))
    oob <- list()

    for (v in SHAP_MODELS$views[[m]]) {
      view <- unname(v["view"]); abbrev <- unname(v["abbrev"])
      message("  ", model, " / ", region, " / ", abbrev)

      # Same data, column order, constant-column drop and ranger call as mistyR's random_forest_model() in 09c
      X <- sec$views[[view]][rows, , drop = F]
      X <- X[, map_lgl(X, ~ var(.x) > 0), drop = F]
      dat <- X %>% mutate(!!TARGET := y)
      fit <- ranger(formula = as.formula(paste0(TARGET, " ~ .")), data = dat, num.trees = NUM_TREES,
                    importance = "impurity", mtry = NULL, verbose = FALSE, num.threads = 1, seed = SEED)

      # Refit check against the importances 09c saved for this view
      imp_file <- paste0(fit_dir, sec$tissue, "/", model, "/", region, "/", sec$code, "/importances_", TARGET, "_", abbrev, ".txt")
      chk <- tibble(tissue = sec$tissue, code = sec$code, model = model, region = region, view = abbrev,
                    identical = NA, max_abs_diff = NA_real_, oob_r2 = fit$r.squared,
                    oob_rho = oob_rho(fit$predictions, y))
      oob[[abbrev]] <- fit$predictions
      if (file.exists(imp_file)) {
        saved <- read_csv(imp_file, show_col_types = F)
        both <- inner_join(saved, enframe(fit$variable.importance, "target", "refit"), by = "target")
        chk$max_abs_diff <- max(abs(both$imp - both$refit))
        chk$identical <- nrow(both) == nrow(saved) && nrow(both) == ncol(X) && isTRUE(all.equal(both$imp, both$refit))
      }
      checks_out[[paste(model, region, abbrev)]] <- chk

      # Exact tree SHAP on a subsample of the target spots
      unified <- ranger.unify(fit, X)
      S <- as.data.frame(treeshap(unified, X[shap_rows, , drop = F], verbose = F)$shaps)
      Xs <- X[shap_rows, , drop = F]
      rho <- map_dbl(colnames(X), function(p) {
        if (sd(Xs[[p]]) == 0 || sd(S[[p]]) == 0) NA_real_ else cor(Xs[[p]], S[[p]], method = "spearman")
      })
      summ <- tibble(tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
                     model = model, region = region, view = abbrev, Predictor = colnames(X),
                     mean_abs_shap = colMeans(abs(S)), mean_shap = colMeans(S), direction_rho = rho,
                     impurity_importance = unname(fit$variable.importance[colnames(X)]),
                     n_target_spots = length(rows), n_shap_spots = length(shap_rows))
      summary_out[[paste(model, region, abbrev)]] <- summ

      keep <- summ %>% slice_max(mean_abs_shap, n = N_DEPENDENCE) %>% pull(Predictor)
      dependence_out[[paste(model, region, abbrev)]] <- map_dfr(keep, function(p) {
        tibble(tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
               model = model, region = region, view = abbrev, Predictor = p, value = Xs[[p]], shap = S[[p]])
      })
    }

    # Out-of-bag fit per view and for the views combined (10-fold CV linear model on their OOB predictions)
    P <- do.call(cbind, oob)
    comb <- cv_combined(P, y)
    perf_out[[paste(model, region)]] <- tibble(
      tissue = sec$tissue, code = sec$code, sample = sec$sample, group = sec$group,
      model = model, region = region, view = c(names(oob), "combined"), n_target_spots = length(rows),
      oob_r2 = c(map_dbl(oob, ~ oob_r2(.x, y)), oob_r2(comb, y)),
      oob_rho = c(map_dbl(oob, ~ oob_rho(.x, y)), oob_rho(comb, y))
    )
  }
}

saveRDS(list(summary = bind_rows(summary_out), dependence = bind_rows(dependence_out), checks = bind_rows(checks_out),
             performance = bind_rows(perf_out)),
        file = out_file)
message("Done")
