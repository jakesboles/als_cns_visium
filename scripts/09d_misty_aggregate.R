# MISTy step 4 of 4: collects 09c's per-section fits into long tables carrying donor/group, for follow-up statistics and figures. No new model is fit and no group test is run here.
# Array task i handles one tissue x model x region combo; run with the argument "combine" afterwards to stack every combo's tables.

suppressMessages({
  library(tidyverse)
  library(mistyR)
  library(future)
})

setwd("/projects/b1169/boles/als_cns_visium")

fit_dir <- "data/09_misty/09c_fit/"
data_dir <- "data/09_misty/09d_aggregate/"
results_dir <- "results/09_misty/09d_aggregate/"
plot_dir <- paste0(results_dir, "plots/")
dir.create(paste0(data_dir, "combos/"), showWarnings = F, recursive = T)
dir.create(plot_dir, showWarnings = F, recursive = T)

ALS_GROUPS <- c("sALS", "C9orf72")
CONTRAST_CUTOFF <- 1
NESTED_MODELS <- c("struct_path", "struct_lig", "struct_ligres")
OVERWRITE <- FALSE

combine_mode <- "combine" %in% commandArgs(trailingOnly = TRUE)

# Bookkeeping from 09c --------------------------------------------------------

manifest <- list.files(paste0(fit_dir, "manifest/"), pattern = "\\.csv$", full.names = T) %>%
  map(read.csv) %>%
  bind_rows()

ok <- manifest %>%
  filter(status == "ok") %>%
  mutate(folder_abs = R.utils::getAbsolutePath(folder) %>% str_remove("/$"))

combos <- ok %>%
  distinct(tissue, model, region) %>%
  arrange(tissue, model, region) %>%
  mutate(task_id = row_number(), key = paste(tissue, model, region, sep = "_"))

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
      filter(measure == "multi.R2", model %in% c("struct", NESTED_MODELS)) %>%
      dplyr::select(tissue, code, sample, group, region, target, model, value) %>%
      pivot_wider(names_from = model, values_from = value)

    delta <- list()
    for (nested in NESTED_MODELS) {
      if (all(c("struct", nested) %in% colnames(r2))) {
        delta[[nested]] <- r2 %>%
          filter(!is.na(struct), !is.na(.data[[nested]])) %>%
          transmute(tissue, code, sample, group, region, target,
                    nested_model = nested,
                    multi_R2_struct = struct,
                    multi_R2_nested = .data[[nested]],
                    delta_R2 = multi_R2_nested - multi_R2_struct)
      }
    }
    write.csv(bind_rows(delta), file = paste0(results_dir, "delta_r2_nested.csv"), row.names = F)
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
key <- combos$key[task_id]
combo_dir <- paste0(data_dir, "combos/", key, "/")
dir.create(combo_dir, showWarnings = F, recursive = T)
if (file.exists(paste0(combo_dir, "importances_aggregated.csv")) && !OVERWRITE) {
  message(paste0("  ", key, " already aggregated -- skipping; set OVERWRITE <- TRUE to redo"))
  quit(save = "no", status = 0)
}
message(paste0("=== ", key, " ==="))

n_workers <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
plan(multicore, workers = n_workers)

these <- ok %>% filter(tissue == !!tissue, model == !!model, region == !!region)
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
    mutate(model = model, region = region, .after = group)
}

tag <- function(df) df %>% mutate(tissue = tissue, model = model, region = region, .before = 1)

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

# Control vs. ALS aggregation and contrasts in both directions (needs >= 1 section in each)
ctrl <- these %>% filter(group == "Control")
als <- these %>% filter(group %in% ALS_GROUPS)
if (nrow(ctrl) > 0 && nrow(als) > 0) {
  res_ctrl <- subset_results(res, ctrl$folder_abs)
  res_als <- subset_results(res, als$folder_abs)
  bind_rows(
    tag(res_ctrl$importances.aggregated) %>% mutate(group_set = "Control", n_sections = nrow(ctrl)),
    tag(res_als$importances.aggregated) %>% mutate(group_set = "ALS", n_sections = nrow(als))
  ) %>%
    write.csv(paste0(combo_dir, "importances_aggregated_by_group.csv"), row.names = F)
  contrast_plots(res_ctrl, res_als, paste0(stub, "_contrast_Control_to_ALS"))
  contrast_plots(res_als, res_ctrl, paste0(stub, "_contrast_ALS_to_Control"))
} else {
  message("  Control or ALS sections missing -- no group contrast")
}

message("Done")
