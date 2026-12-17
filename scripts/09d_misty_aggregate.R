# MISTy step 4 of 4: collects 09c's per-section fits into long tables carrying donor/group, for follow-up statistics and figures. No new model is fit and no group test is run here.

suppressMessages({
  library(tidyverse)
  library(mistyR)
})

setwd("/projects/b1169/boles/als_cns_visium")

fit_dir <- "data/09_misty/09c_fit/"
results_dir <- "results/09_misty/09d_aggregate/"
plot_dir <- paste0(results_dir, "plots/")
dir.create(plot_dir, showWarnings = F, recursive = T)

ALS_GROUPS <- c("sALS", "C9orf72")

# Bookkeeping from 09c --------------------------------------------------------

manifest <- list.files(paste0(fit_dir, "manifest/"), pattern = "\\.csv$", full.names = T) %>%
  map(read.csv) %>%
  bind_rows()
target_stats <- list.files(paste0(fit_dir, "target_stats/"), pattern = "\\.csv$", full.names = T) %>%
  map(read.csv) %>%
  bind_rows()
write.csv(manifest, file = paste0(results_dir, "manifest.csv"), row.names = F)
write.csv(target_stats, file = paste0(results_dir, "target_stats.csv"), row.names = F)

message(paste0(nrow(manifest), " fits in manifest: ",
               paste(names(table(manifest$status)), table(manifest$status), sep = "=", collapse = ", ")))

ok <- manifest %>%
  filter(status == "ok") %>%
  mutate(folder_abs = R.utils::getAbsolutePath(folder) %>% str_remove("/$"))

# Maps collect_results()'s absolute folder path back to the section's identity.
section_key <- ok %>%
  dplyr::select(folder_abs, tissue, code, sample, group)

label_sections <- function(df) {
  df %>%
    mutate(sample = str_remove(sample, "/$")) %>%
    rename(folder_abs = sample) %>%
    left_join(section_key, by = "folder_abs") %>%
    dplyr::select(-folder_abs) %>%
    relocate(tissue, code, sample, group)
}

save_plot_pages <- function(file_stub, expr, width = 8, height = 6) {
  png(paste0(file_stub, "_%02d.png"), units = "in", res = 300, width = width, height = height)
  on.exit(dev.off())
  tryCatch(expr, error = function(e) message(paste0("    plot failed (", basename(file_stub), "): ",
                                                    conditionMessage(e))))
}

combos <- ok %>% distinct(tissue, model, region)

improvements <- list()
contributions <- list()
importances <- list()
improvements_stats <- list()
contributions_stats <- list()
importances_aggregated <- list()
importances_by_group <- list()

for (i in seq_len(nrow(combos))) {

  tissue <- combos$tissue[i]
  model <- combos$model[i]
  region <- combos$region[i]
  key <- paste(tissue, model, region, sep = "_")
  message(paste0("=== ", key, " ==="))

  these <- ok %>% filter(tissue == !!tissue, model == !!model, region == !!region)
  message(paste0("  ", nrow(these), " sections"))

  tryCatch({

    res <- collect_results(these$folder)
    tag <- function(df) df %>% mutate(tissue = tissue, model = model, region = region, .before = 1)

    improvements[[key]] <- res$improvements %>% label_sections() %>%
      mutate(model = model, region = region, .after = group)
    contributions[[key]] <- res$contributions %>% label_sections() %>%
      mutate(model = model, region = region, .after = group)
    importances[[key]] <- res$importances %>% label_sections() %>%
      mutate(model = model, region = region, .after = group)
    improvements_stats[[key]] <- tag(res$improvements.stats)
    contributions_stats[[key]] <- tag(res$contributions.stats)
    importances_aggregated[[key]] <- tag(res$importances.aggregated)

    stub <- paste0(plot_dir, key)
    save_plot_pages(paste0(stub, "_multi_R2"), plot_improvement_stats(res, "multi.R2"))
    save_plot_pages(paste0(stub, "_gain_R2"), plot_improvement_stats(res, "gain.R2"))
    save_plot_pages(paste0(stub, "_view_contributions"), plot_view_contributions(res))

    # Control vs. ALS aggregation and contrast (needs >= 1 section in each)
    ctrl <- these %>% filter(group == "Control")
    als <- these %>% filter(group %in% ALS_GROUPS)
    if (nrow(ctrl) > 0 && nrow(als) > 0) {
      res_ctrl <- collect_results(ctrl$folder)
      res_als <- collect_results(als$folder)
      importances_by_group[[key]] <- bind_rows(
        tag(res_ctrl$importances.aggregated) %>% mutate(group_set = "Control", n_sections = nrow(ctrl)),
        tag(res_als$importances.aggregated) %>% mutate(group_set = "ALS", n_sections = nrow(als))
      )
      save_plot_pages(paste0(stub, "_contrast_Control_to_ALS"),
                      plot_contrast_results(res_ctrl, res_als),
                      width = 10, height = 8)
    } else {
      message("  Control or ALS sections missing -- no group contrast")
    }

  }, error = function(e) {
    message(paste0("  Skipping ", key, " -- ", conditionMessage(e)))
  })
}

# Write stacked tables --------------------------------------------------------

improvements <- bind_rows(improvements)
write.csv(improvements, file = paste0(results_dir, "improvements.csv"), row.names = F)
write.csv(bind_rows(contributions), file = paste0(results_dir, "contributions.csv"), row.names = F)
write_csv(bind_rows(importances), file = paste0(results_dir, "importances.csv.gz"))
write.csv(bind_rows(improvements_stats), file = paste0(results_dir, "improvements_stats.csv"), row.names = F)
write.csv(bind_rows(contributions_stats), file = paste0(results_dir, "contributions_stats.csv"), row.names = F)
write.csv(bind_rows(importances_aggregated), file = paste0(results_dir, "importances_aggregated.csv"), row.names = F)
write.csv(bind_rows(importances_by_group), file = paste0(results_dir, "importances_aggregated_by_group.csv"), row.names = F)

# Nested delta R^2 ------------------------------------------------------------

if (nrow(improvements) > 0) {
  r2 <- improvements %>%
    filter(measure == "multi.R2", model %in% c("struct", "struct_path", "struct_lig")) %>%
    dplyr::select(tissue, code, sample, group, region, target, model, value) %>%
    pivot_wider(names_from = model, values_from = value)

  delta <- list()
  for (nested in c("struct_path", "struct_lig")) {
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
