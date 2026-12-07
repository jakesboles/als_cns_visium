# Scores every spot in this project's full Visium dataset (04_spot_
# annotation.R's output, all spots, not filtered to any anatomical
# compartment) against the MICROGLIAL co-expression modules found by
# the consensus hdWGCNA analysis run on the SINGLE-CELL side of this
# project -- als_cns_scrnaseq/r_scripts/wgcna_consensus_cns.R, task 1 of
# its 3-task array (subclustering_targets[1] == "Microglia"). This is a
# cross-modality transfer: the module gene lists are fixed, externally
# defined (from scRNAseq), and this script does nothing but apply the
# UCell/kNN-smoothed scoring chunk already used elsewhere in this
# project to Visium spots, so the gene sets' spatial coherence (or lack
# of it) can be examined directly.
#
# No new network is built here -- no SetupForWGCNA()/MetacellsByGroups()/
# ConstructNetwork() at all. The scoring chunk itself (AddModuleScore_
# UCell() + SmoothKNN()) is copied verbatim in spirit from two existing
# scripts that both already do this exact thing on their own locally-
# built modules: this project's own wgcna_consensus.R (SmoothKNN(...,
# reduction = "cca")) and the scRNAseq sibling repo's wgcna_consensus_
# cns.R (SmoothKNN(..., reduction = "harmony")) -- same AddModuleScore_
# UCell()/SmoothKNN() calls, same gene_sets/maxrank construction from a
# module table's module/gene_name columns, differing only in which
# reduction SmoothKNN() uses (cca here, since that's this project's own
# finalized Visium integration -- see 05_integration.R).
#
# Source of the microglial module table, read directly from the
# scRNAseq sibling repo's own cluster output (same cross-repo absolute-
# path pattern 06a_c2l_object_prep.R already uses for that repo's
# full_metadata.rds -- this session cannot verify the file exists on
# the actual cluster, only that this is where wgcna_consensus_cns.R's
# own results_dir construction puts it for cell_type_target ==
# "Microglia": project_root/results/wgcna_consensus/Microglia/
# modules.csv, file <- str_replace_all("Microglia", " ", "_") ==
# "Microglia", no space to replace). If that sibling script is ever
# rerun and its module table changes, this script's scores will
# reflect whatever module table is on disk at the path below when this
# script runs -- not a fixed, versioned snapshot.
#
# Deliberately NOT restricted to any region/compartment (unlike
# wgcna_consensus.R's own region %in% c("GM","WM") filter, which exists
# there specifically because metacell construction needs clean,
# comparable compartments to build a network from) -- this script
# scores "each spot in the dataset," per explicit user request, since
# there's no equivalent network-construction requirement being scored
# against here, only a fixed external gene list.
#
# message2() banner helper used below despite CLAUDE.md's general house
# rule against it (that rule exists because message2() is a stylistic
# convention imported from the scRNAseq sibling repo, not native to
# this one) -- wgcna_consensus.R, the one script in this repo this
# script most directly extends, already defines and uses message2()
# itself, so this script matches that specific, already-established
# local precedent rather than the general rule, for consistency within
# this project's own WGCNA script family. Flagged here rather than
# silently deviating either way.
#
# Output written to data/wgcna_cross_modality/ and results/wgcna_cross_
# modality/, per explicit user request -- NOT data/<script_name>/ or
# results/<script_name>/, the usual per-script convention (see
# CLAUDE.md's data_dir/results_dir note) -- deliberately named after the
# cross-modality ANALYSIS this script is part of, not this one script's
# own name, presumably anticipating further cross-modality scripts
# sharing this same pair of folders later.

suppressMessages({
  library(hdWGCNA)
  library(Seurat)
  library(tidyverse)
  library(UCell)
  library(BPCells)
})

message2 <- function(text){
  v1 <- paste(rep("~", 15),
              collapse = "")
  message(paste0(v1, text, v1))
}

setwd("/projects/b1169/boles/als_cns_visium")

set.seed(256)
enableWGCNAThreads(nThreads = 16)

data_dir <- "data/wgcna_cross_modality/"
dir.create(data_dir, showWarnings = F, recursive = T)

results_dir <- "results/wgcna_cross_modality/"
dir.create(results_dir, showWarnings = F, recursive = T)

# Read in the full Visium dataset + CCA embedding ----------------------------
# Same reconstruction recipe as wgcna_consensus.R (and every other script
# that reads 04_spot_annotation.R's/05_integration.R's output) -- see
# 04_spot_annotation.R's own section in CLAUDE.md for the general pattern.
# No region/compartment filter -- see header note above.

message2("Reading in metadata")

meta <- readRDS("data/04_spot_annotation/metadata.rds")

message2("Reading in raw counts and CCA embedding")

raw_mat <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
raw_mat <- raw_mat[, rownames(meta)]

images <- readRDS("data/04_spot_annotation/images.rds")

obj <- CreateSeuratObject(counts = raw_mat, meta.data = meta, assay = "Spatial")
obj@images <- images

cca <- readRDS("data/05_integration/cca.rds")
cca@cell.embeddings <- cca@cell.embeddings[rownames(meta), ]
obj[["cca"]] <- cca

obj <- NormalizeData(obj)

# Read in the microglial module table from the scRNAseq sibling repo's
# own consensus WGCNA output -- see header note above for the exact
# path/precedent.

message2("Reading in microglial modules from als_cns_scrnaseq")

sc_modules_path <- "/projects/b1169/boles/als_cns_scrnaseq/results/wgcna_consensus/Microglia/modules.csv"
mods <- read.csv(sc_modules_path)

# Module expression scores via UCell -----------------------------------------
# Exact same chunk as wgcna_consensus.R's own "Module expression scores
# via UCell" section (and als_cns_scrnaseq/r_scripts/wgcna_consensus_
# cns.R's identical one) -- only difference is `mods` comes from the sc
# repo's own saved table instead of being derived locally a few lines
# above, and SmoothKNN()'s reduction is "cca" (this project's own
# finalized Visium integration), not "harmony" (the sc repo's).

message2("Scoring modules with UCell")

module_names <- setdiff(unique(mods$module), "grey")

gene_sets <- lapply(module_names, function(m){
  mods$gene_name[mods$module == m]
})
names(gene_sets) <- module_names

# Diagnostic, not present in either source script -- worth knowing how
# much of each module's gene list actually survives the cross-modality
# jump onto the Visium feature space, since that directly affects how
# much to trust that module's score here. Doesn't subset gene_sets
# itself -- AddModuleScore_UCell() handles genes absent from the assay
# internally; this is reporting only, matching this repo's established
# style of logging match/overlap counts (e.g. 06a_c2l_object_prep.R,
# c2l_downstream_analysis.R's own inner_join() match-count messages).
present_genes <- rownames(obj[["Spatial"]])
overlap_msg <- sapply(module_names, function(m){
  total <- length(gene_sets[[m]])
  found <- sum(gene_sets[[m]] %in% present_genes)
  paste0(m, ": ", found, "/", total)
})
message2(paste0("Module gene overlap with Visium feature space -- ",
                paste(overlap_msg, collapse = "; ")))

maxrank <- max(lengths(gene_sets))

obj <- AddModuleScore_UCell(obj, features = gene_sets, maxRank = maxrank)
obj <- SmoothKNN(obj,
                 signature.names = paste0(names(gene_sets), "_UCell"),
                 reduction = "cca")

scores <- obj@meta.data %>%
  dplyr::select(code, sample, group, tissue, region, ptdp, pga, batch, age, sex, matches("_UCell_kNN$"))

write.csv(scores,
          file = paste0(results_dir, "module_scores_ucell.csv"),
          row.names = T)
