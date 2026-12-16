# MISTy (mistyR), step 1 of 4: everything that has to be decided ONCE
# for a whole tissue, before 09b_misty_views.R builds each section's views
# as its own SLURM array task. No views are built here.
#
# Why this is split out: the views step used to loop over every section in one job,
# which held memory across sections and ran out of memory after ~23 of
# them. Per-section work now runs as an array (09b_misty_views.R, one task
# per section). Anything that must be identical across all of a tissue's
# sections -- so fits stay comparable across donors -- is decided here and
# saved, so array tasks never recompute (or disagree on) it:
#   - the PROGENy network (decoupleR::get_progeny, top PROGENY_TOP genes)
#   - the OmniPath ligand/receptor lists, filtered once per tissue to genes
#     detected (> 0) in >= MIN_DETECT of that tissue's spots
#   - the composition columns (07c prop_q05_*) and their sanitized names
#   - the section list: one row per section = one 09b array task, and the
#     same table 09c uses for its own array
# It also does the only network access in 09b (both OmniPath downloads),
# so array tasks never hit OmniPath at all.
#
# Outputs:
#   data/09_misty/09a_setup/setup.rds     shared resources for 09b tasks
#   data/09_misty/09a_setup/sections.csv  task_id -> tissue/code/sample/group/file
#   results/09_misty/09a_setup/           per-tissue gene lists with detection
#     fractions, known LR pairs among kept genes (<tissue>_lr_pairs.csv),
#     cell-type name map, and a copy of sections.csv
#
# NOTE: this session has no cluster/R access -- nothing here was executed;
# syntax-checked with parse() only. Same code as the tissue-level part of
# the previous single-job 09b, moved here unchanged apart from saving.

suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(decoupleR)
  library(OmnipathR)
})

setwd("/projects/b1169/boles/als_cns_visium")

data_dir <- "data/09_misty/09a_setup/"
results_dir <- "results/09_misty/09a_setup/"
views_dir <- "data/09_misty/09b_views/"  # where 09b_misty_views.R saves each section
dir.create(data_dir, showWarnings = F, recursive = T)
dir.create(results_dir, showWarnings = F, recursive = T)

# Parameters ------------------------------------------------------------------

label_type <- "microglia_subtypes" # C2L label set (07c), same as c2l_downstream_analysis.R
TISSUES <- c("mcx", "sc")
MIN_DETECT <- 0.05  # ligand/receptor kept if detected in >= this fraction of a tissue's spots
PROGENY_TOP <- 500  # PROGENy footprint genes per pathway

# Helpers ---------------------------------------------------------------------

# Same function 09b_misty_views.R uses (kept identical in both scripts; the
# names it produces are saved here and reused there). See 09b's header for
# why sanitized names matter inside mistyR.
sanitize_names <- function(x, prefix = "") {
  x <- str_replace_all(x, "[^A-Za-z0-9]", "_")
  x <- if_else(str_detect(x, "^[A-Za-z]"), x, paste0("X", x))
  make.unique(paste0(prefix, x), sep = "_")
}

# Shared inputs ---------------------------------------------------------------

message("Loading metadata and normalized expression")

meta <- readRDS("data/04_spot_annotation/metadata.rds") %>%
  rownames_to_column("barcode")

needed_cols <- c("code", "sample", "group", "tissue", "region",
                 "pxl_row_in_fullres", "pxl_col_in_fullres")
missing_cols <- setdiff(needed_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop("metadata.rds is missing column(s): ", paste(missing_cols, collapse = ", "))
}

norm_data <- open_matrix_dir("data/05_integration/bpcells_data")

message("Loading PROGENy (decoupleR)")
progeny_net <- get_progeny(organism = "human", top = PROGENY_TOP)

message("Loading ligand-receptor resource (OmnipathR)")
lr_net <- import_intercell_network(
  interactions_param = list(datasets = c("ligrecextra", "omnipath", "pathwayextra")),
  transmitter_param = list(parent = "ligand"),
  receiver_param = list(parent = "receptor")
)
if (!all(c("source_genesymbol", "target_genesymbol") %in% colnames(lr_net))) {
  stop("import_intercell_network() output lacks source_genesymbol/target_genesymbol -- ",
       "check OmnipathR's current column names")
}
lr_pairs_all <- lr_net %>%
  distinct(source_genesymbol, target_genesymbol)

tissue_res <- list()
sections <- list()

# Per tissue ------------------------------------------------------------------

for (tissue in TISSUES) {

  combo <- paste0(tissue, "_", label_type)
  message(paste0("=== ", combo, " ==="))

  c2l_file <- paste0("results/07_c2l/", combo, "/c2l_spot_metadata.csv")
  c2l <- read.csv(c2l_file, row.names = 1, check.names = F) %>%
    dplyr::select(matches("^prop_q05_")) %>%
    rownames_to_column("barcode")

  full <- meta %>%
    filter(tissue == !!tissue) %>%
    inner_join(c2l, by = "barcode") %>%
    filter(barcode %in% colnames(norm_data))
  message(paste0("  ", nrow(full), " spots matched to C2L composition and expression ",
                 "(", sum(meta$tissue == tissue), " in metadata)"))

  comp_cols <- colnames(full)[str_starts(colnames(full), "prop_q05_")]
  celltype_raw <- str_remove(comp_cols, "^prop_q05_")
  celltype_clean <- sanitize_names(celltype_raw)
  write.csv(tibble(cell_type = celltype_raw, misty_name = celltype_clean),
            file = paste0(results_dir, tissue, "_cell_type_names.csv"), row.names = F)

  # Tissue-level ligand/receptor detection filter
  lr_genes <- intersect(unique(c(lr_pairs_all$source_genesymbol, lr_pairs_all$target_genesymbol)),
                        rownames(norm_data))
  detect_frac <- rowSums(binarize(norm_data[lr_genes, full$barcode], threshold = 0)) /
    nrow(full)
  detected <- names(detect_frac)[detect_frac >= MIN_DETECT]

  ligands <- intersect(unique(lr_pairs_all$source_genesymbol), detected)
  receptors <- intersect(unique(lr_pairs_all$target_genesymbol), detected)
  message(paste0("  ", length(ligands), " ligands and ", length(receptors),
                 " receptors detected in >= ", MIN_DETECT * 100, "% of spots"))
  if (length(ligands) == 0 || length(receptors) == 0) {
    stop("no ligands or receptors pass the detection filter in ", tissue)
  }

  write.csv(tibble(gene = ligands, misty_name = sanitize_names(ligands),
                   detect_frac = detect_frac[ligands]),
            file = paste0(results_dir, tissue, "_ligands.csv"), row.names = F)
  write.csv(tibble(gene = receptors, misty_name = sanitize_names(receptors),
                   detect_frac = detect_frac[receptors]),
            file = paste0(results_dir, tissue, "_receptors.csv"), row.names = F)
  write.csv(lr_pairs_all %>%
              filter(source_genesymbol %in% ligands, target_genesymbol %in% receptors) %>%
              mutate(ligand_misty = sanitize_names(source_genesymbol),
                     receptor_misty = sanitize_names(target_genesymbol)),
            file = paste0(results_dir, tissue, "_lr_pairs.csv"), row.names = F)

  tissue_res[[tissue]] <- list(
    c2l_file = c2l_file,
    comp_cols = comp_cols,
    celltype_clean = celltype_clean,
    ligands = ligands,
    receptors = receptors,
    progeny_genes = intersect(unique(progeny_net$target), rownames(norm_data))
  )

  sections[[tissue]] <- full %>%
    group_by(tissue, code) %>%
    summarize(sample = unique(sample), group = unique(group),
              n_spots = n(), n_GM = sum(region == "GM"), n_WM = sum(region == "WM"),
              .groups = "drop") %>%
    mutate(file = paste0(views_dir, tissue, "/", code, ".rds"))
}

setup <- list(
  label_type = label_type,
  MIN_DETECT = MIN_DETECT,
  PROGENY_TOP = PROGENY_TOP,
  progeny_net = progeny_net,
  tissues = tissue_res
)
saveRDS(setup, file = paste0(data_dir, "setup.rds"))

# Section list -- one row per 09b (and 09c) array task.
sections <- bind_rows(sections) %>%
  arrange(tissue, code) %>%
  mutate(task_id = row_number(), .before = 1)
write.csv(sections, file = paste0(data_dir, "sections.csv"), row.names = F)
write.csv(sections, file = paste0(results_dir, "sections.csv"), row.names = F)

message(paste0(nrow(sections), " sections -- set --array=1-", nrow(sections),
               " in jobs/09b_misty_views.sh and jobs/09c_misty_fit.sh"))
message("Done")
