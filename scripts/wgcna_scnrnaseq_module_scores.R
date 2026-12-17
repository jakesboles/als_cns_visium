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

message2("Reading in microglial modules from als_cns_scrnaseq")

sc_modules_path <- "/projects/b1169/boles/als_cns_scrnaseq/results/wgcna_consensus/Microglia/modules.csv"
mods <- read.csv(sc_modules_path)

message2("Scoring modules with UCell")

module_names <- setdiff(unique(mods$module), "grey")

gene_sets <- lapply(module_names, function(m){
  mods$gene_name[mods$module == m]
})
names(gene_sets) <- module_names

# Report how many of each module's genes are present in the Visium feature space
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
