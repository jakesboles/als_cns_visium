# Collects 10d's windowed per-section fits into long tables carrying donor/group (the 10b equivalent for 10d). No new model is fit and no group test is run here.
# Array task i handles one tissue x model x region x target x window combo; run with the argument "combine" afterwards to stack every combo's tables.

suppressMessages({
  library(tidyverse)
  library(mistyR)
  library(future)
})

setwd("/projects/b1169/boles/als_cns_visium")

fit_dir <- "data/10_misty/10d_fit/"
data_dir <- "data/10_misty/10e_aggregate/"
results_dir <- "results/10_misty/10e_aggregate/"
plot_dir <- paste0(results_dir, "plots/")
dir.create(paste0(data_dir, "combos/"), showWarnings = F, recursive = T)
dir.create(plot_dir, showWarnings = F, recursive = T)

CONTRAST_CUTOFF <- 1
NESTED_MODELS <- c("patho_struct_path", "patho_struct_lig", "patho_struct_ligres")

combine_mode <- "combine" %in% commandArgs(trailingOnly = TRUE)

# Bookkeeping from 10d ---------------------------------------------------------

manifest <- list.files(paste0(fit_dir, "manifest/"), pattern = "\\.csv$", full.names = T) %>%
  map(read.csv) %>%
  bind_rows()

ok <- manifest %>%
  filter(status == "ok") %>%
  mutate(folder_abs = R.utils::getAbsolutePath(folder) %>% str_remove("/$"))

combos <- ok %>%
  distinct(tissue, model, region, target, window) %>%
  arrange(tissue, model, region, target, window) %>%
  mutate(task_id = row_number(), key = paste(tissue, model, region, target, window, sep = "_"))

# Combine mode: stack every combo's tables ------------------------------------

stack_tables <- function(file_name) {
  files <- paste0(data_dir, "combos/", combos$key, "/", file_name)
  missing <- combos$key[!file.exists(files)]
  if (length(missing) > 0) message(paste0("  ", file_name, " missing for: ", paste(missing, collapse = ", ")))
  files[file.exists(files)] %>%
    map(~ read_csv(.x, show_col_types = F, guess_max = 1e5)) %>%
    bind_rows()
}

if (combine_mode) {
  message(paste0("Combining ", nrow(combos), " combos"))

  target_stats <- list.files(paste0(fit_dir, "target_stats/"), pattern = "\\.csv$", full.names = T) %>%
    map(read.csv) %>%
    bind_rows()
  write.csv(manifest, file = paste0(results_dir, "manifest.csv"), row.names = F)
  write.csv(target_stats, file = paste0(results_dir, "target_stats.csv"), row.names = F)
  write.csv(combos, file = paste0(results_dir, "combos.csv"), row.names = F)

  improvements <- stack_tables("improvements.csv.gz")
  write.csv(improvements, file = paste0(results_dir, "improvements.csv"), row.names = F)
  write.csv(stack_tables("contributions.csv.gz"), file = paste0(results_dir, "contributions.csv"), row.names = F)
  write_csv(stack_tables("importances.csv.gz"), file = paste0(results_dir, "importances.csv.gz"))
  for (tab in c("improvements_stats", "contributions_stats", "importances_aggregated", "importances_aggregated_by_group")) {
    write.csv(stack_tables(paste0(tab, ".csv")), file = paste0(results_dir, tab, ".csv"), row.names = F)
  }

  # Nested delta R^2
  if (nrow(improvements) > 0) {
    r2 <- improvements %>%
      filter(measure == "multi.R2", model %in% c("patho_struct", NESTED_MODELS)) %>%
      dplyr::select(tissue, code, sample, group, region, target, window, model, value) %>%
      pivot_wider(names_from = model, values_from = value)

    delta <- list()
    for (nested in NESTED_MODELS) {
      if (all(c("patho_struct", nested) %in% colnames(r2))) {
        delta[[nested]] <- r2 %>%
          filter(!is.na(patho_struct), !is.na(.data[[nested]])) %>%
          transmute(tissue, code, sample, group, region, target, window,
                    nested_model = nested,
                    multi_R2_struct = patho_struct,
                    multi_R2_nested = .data[[nested]],
                    delta_R2 = multi_R2_nested - multi_R2_struct)
      }
    }
    write.csv(bind_rows(delta), file = paste0(results_dir, "delta_r2_nested.csv"), row.names = F)
  }

  # Out-of-bag AUC from 10d, per section and summarized
  auc_tab <- list.files(paste0(fit_dir, "auc/"), pattern = "\\.csv$", full.names = T) %>%
    map(~ read_csv(.x, show_col_types = F)) %>%
    bind_rows()
  if (nrow(auc_tab) > 0) {
    write.csv(auc_tab, paste0(results_dir, "auc_by_section.csv"), row.names = F)
    auc_sum <- auc_tab %>%
      group_by(tissue, model, region, target, window, view) %>%
      summarize(n_sections = n(), median_auc = median(oob_auc, na.rm = T),
                min_auc = min(oob_auc, na.rm = T), max_auc = max(oob_auc, na.rm = T),
                frac_above_0.5 = mean(oob_auc > 0.5, na.rm = T), .groups = "drop")
    write.csv(auc_sum, paste0(results_dir, "auc_summary.csv"), row.names = F)
    view_levels <- c("spot.comp", "juxta.comp", "para.comp", "juxta.path", "para.path", "para.lig", "para.ligres", "combined")
    p <- auc_tab %>%
      mutate(view = factor(view, levels = view_levels), panel = paste(tissue, target)) %>%
      ggplot(aes(view, oob_auc, colour = window)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey60") +
      geom_point(position = position_jitterdodge(jitter.width = .1, dodge.width = .6, seed = 42), size = .8, alpha = .7) +
      stat_summary(fun = median, geom = "crossbar", width = .5, linewidth = .3, position = position_dodge(width = .6)) +
      facet_grid(panel ~ model, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = "Out-of-bag AUC", colour = "Negative window") +
      theme_classic(base_size = 8) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
    ggsave(paste0(plot_dir, "auc_by_view.png"), p, width = 11, height = 7, dpi = 300)
  }

  message("Done")
  quit(save = "no", status = 0)
}

# Array mode: one combo per task ----------------------------------------------

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
message(paste0(nrow(combos), " combos with ok fits; this is task ", task_id))
if (task_id > nrow(combos)) {
  message("No combo for this task -- nothing to do")
  quit(save = "no", status = 0)
}

tissue <- combos$tissue[task_id]
model <- combos$model[task_id]
region <- combos$region[task_id]
target <- combos$target[task_id]
win <- combos$window[task_id]
key <- combos$key[task_id]
combo_dir <- paste0(data_dir, "combos/", key, "/")
dir.create(combo_dir, showWarnings = F, recursive = T)
message(paste0("=== ", key, " ==="))

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

these <- ok %>% filter(tissue == !!tissue, model == !!model, region == !!region, target == !!target, window == !!win)
message(paste0("  ", nrow(these), " sections"))

# Maps collect_results()'s absolute folder path back to the section's identity.
section_key <- these %>%
  dplyr::select(folder_abs, tissue, code, sample, group)

label_sections <- function(df) {
  df %>%
    mutate(sample = str_remove(sample, "/$")) %>%
    rename(folder_abs = sample) %>%
    left_join(section_key, by = "folder_abs") %>%
    dplyr::select(-folder_abs) %>%
    relocate(tissue, code, sample, group) %>%
    mutate(model = model, region = region, window = win, .after = group)
}

tag <- function(df) df %>% mutate(tissue = tissue, model = model, region = region, window = win, .before = 1)

save_plot_pages <- function(file_stub, expr, width = 8, height = 6) {
  png(paste0(file_stub, "_%02d.png"), units = "in", res = 300, width = width, height = height)
  on.exit(dev.off())
  tryCatch(expr, error = function(e) message(paste0("    plot failed (", basename(file_stub), "): ",
                                                    conditionMessage(e))))
}

# Subset an already-collected results list and re-aggregate it with mistyR's own aggregation
subset_results <- function(res, folders) {
  keep <- function(df) df %>% filter(str_remove(sample, "/$") %in% folders)
  imp <- keep(res$improvements)
  con <- keep(res$contributions)
  imps <- keep(res$importances)
  c(list(improvements = imp, contributions = con, importances = imps),
    mistyR:::aggregate_results(imp, con, imps))
}

# Contrast plots, one view at a time: interactions below the cutoff in `from` and at or above it in `to`.
contrast_plots <- function(from, to, file_stub) {
  agg_from <- from$importances.aggregated
  agg_to <- to$importances.aggregated
  usable <- function(agg) agg %>% group_by(view) %>% summarize(ok = any(is.finite(Importance))) %>% filter(ok) %>% pull(view)
  views <- intersect(usable(agg_from), usable(agg_to))
  for (v in views) {
    preds <- intersect(agg_from %>% filter(view == v) %>% pull(Predictor),
                       agg_to %>% filter(view == v) %>% pull(Predictor))
    targs <- intersect(agg_from %>% filter(view == v) %>% pull(Target),
                       agg_to %>% filter(view == v) %>% pull(Target))
    # Same complete, sorted Predictor x Target grid on both sides
    restrict <- function(r) {
      r$importances.aggregated <- r$importances.aggregated %>%
        filter(view == v, Predictor %in% preds, Target %in% targs) %>%
        complete(view, Predictor = preds, Target = targs) %>%
        arrange(Predictor, Target)
      r$improvements.stats <- r$improvements.stats %>% filter(target %in% targs)
      r
    }
    r_from <- restrict(from)
    r_to <- restrict(to)
    n_pass <- sum(r_from$importances.aggregated$Importance < CONTRAST_CUTOFF &
                    r_to$importances.aggregated$Importance >= CONTRAST_CUTOFF, na.rm = T)
    if (n_pass == 0) {
      message(paste0("    ", basename(file_stub), " [", v, "]: no interactions pass the cutoff"))
      next
    }
    save_plot_pages(paste0(file_stub, "_", v),
                    plot_contrast_results(r_from, r_to, views = v,
                                          cutoff.from = CONTRAST_CUTOFF, cutoff.to = CONTRAST_CUTOFF),
                    width = 10, height = 8)
  }
}

# Collect, write, plot --------------------------------------------------------

res <- collect_results(these$folder)

write_csv(res$improvements %>% label_sections(), paste0(combo_dir, "improvements.csv.gz"))
write_csv(res$contributions %>% label_sections(), paste0(combo_dir, "contributions.csv.gz"))
write_csv(res$importances %>% label_sections(), paste0(combo_dir, "importances.csv.gz"))
write.csv(tag(res$improvements.stats), paste0(combo_dir, "improvements_stats.csv"), row.names = F)
write.csv(tag(res$contributions.stats), paste0(combo_dir, "contributions_stats.csv"), row.names = F)
write.csv(tag(res$importances.aggregated), paste0(combo_dir, "importances_aggregated.csv"), row.names = F)

stub <- paste0(plot_dir, key)
save_plot_pages(paste0(stub, "_multi_R2"), plot_improvement_stats(res, "multi.R2"))
save_plot_pages(paste0(stub, "_gain_R2"), plot_improvement_stats(res, "gain.R2"))
save_plot_pages(paste0(stub, "_view_contributions"), plot_view_contributions(res))

# sALS vs. C9orf72 aggregation and contrasts in both directions (needs >= 1 section in each; Controls are dropped upstream for ptdp -- Controls have no pTDP+ spots -- so a Control-vs-ALS contrast would always be empty on the Control side; compare the two ALS subtypes instead)
sals <- these %>% filter(group == "sALS")
c9 <- these %>% filter(group == "C9orf72")
if (nrow(sals) > 0 && nrow(c9) > 0) {
  res_sals <- subset_results(res, sals$folder_abs)
  res_c9 <- subset_results(res, c9$folder_abs)
  bind_rows(
    tag(res_sals$importances.aggregated) %>% mutate(group_set = "sALS", n_sections = nrow(sals)),
    tag(res_c9$importances.aggregated) %>% mutate(group_set = "C9orf72", n_sections = nrow(c9))
  ) %>%
    write.csv(paste0(combo_dir, "importances_aggregated_by_group.csv"), row.names = F)
  contrast_plots(res_sals, res_c9, paste0(stub, "_contrast_sALS_to_C9orf72"))
  contrast_plots(res_c9, res_sals, paste0(stub, "_contrast_C9orf72_to_sALS"))
} else {
  message("  sALS or C9orf72 sections missing -- no group contrast")
}

message("Done")
