suppressMessages({
  library(hdWGCNA)
  library(Seurat)
  library(BPCells)
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(igraph)
  library(NetRep)
})

enableWGCNAThreads(nThreads = 16)
set.seed(256)

setwd("/projects/b1169/boles/als_cns_visium")

results_dir <- "results/wgcna_cross_modality/"
dir.create(results_dir, showWarnings = F, recursive = T)

obj1_file <- commandArgs(trailingOnly = TRUE)[1]
obj2_file <- commandArgs(trailingOnly = TRUE)[2]
name1 <- commandArgs(trailingOnly = T)[3]
name2 <- commandArgs(trailingOnly = T)[4]
type1 <- commandArgs(trailingOnly = T)[5]
type2 <- commandArgs(trailingOnly = T)[6]

# Fail fast if a path doesn't exist
require_file <- function(path){
  if (!file.exists(path)){
    stop(paste0("Missing file: ", path, " -- check this path in ",
                "jobs/wgcna_module_preservation_with_sc_params.txt (or the ",
                "upstream script that should have produced it) before ",
                "resubmitting."))
  }
  path
}

# Load and prepare one side of the comparison

load_wgcna_obj <- function(file, type, name){

  if (type == "spatial"){

    # Reconstruct the Visium object and graft in the saved hdWGCNA experiment
    meta <- readRDS(require_file("data/04_spot_annotation/metadata.rds"))

    raw_mat <- open_matrix_dir(require_file("data/04_spot_annotation/bpcells_data"))
    raw_mat <- raw_mat[, rownames(meta)]

    images <- readRDS(require_file("data/04_spot_annotation/images.rds"))

    obj <- CreateSeuratObject(counts = raw_mat, meta.data = meta, assay = "Spatial")
    obj@images <- images

    cca <- readRDS(require_file("data/05_integration/cca.rds"))
    cca@cell.embeddings <- cca@cell.embeddings[rownames(meta), ]
    obj[["cca"]] <- cca

    obj <- obj %>%
      subset(region %in% c("WM", "GM"))

    obj <- NormalizeData(obj)

    obj[["Spatial"]]$data <- as(obj[["Spatial"]]$data, "dgCMatrix")

    obj@misc[["wgcna_consensus"]] <- readRDS(require_file(file))
    obj <- SetActiveWGCNA(obj, "wgcna_consensus")

    obj$dummy <- 1

    obj <- SetDatExpr(obj,
                      group_name = 1,
                      group.by = "dummy",
                      use_metacells = T,
                      assay = "Spatial",
                      layer = "data")

  } else if (type == "sc"){

    # Reconstruct the scRNAseq per-cell-type object
    meta <- readRDS(require_file("/projects/b1169/boles/als_cns_scrnaseq/data/18_full_integration/brain_sc/metadata.rds"))

    meta_sub <- meta[meta$cell_type3 == name, ]

    if (nrow(meta_sub) == 0){
      stop(paste0("No cells found with cell_type3 == \"", name, "\" in ",
                  "data/18_full_integration/brain_sc/metadata.rds -- check ",
                  "that the name column in jobs/",
                  "wgcna_module_preservation_with_sc_params.txt matches ",
                  "wgcna_consensus_cns.R's subclustering_targets exactly ",
                  "(case-sensitive)."))
    }

    raw_mat <- open_matrix_dir(require_file("/projects/b1169/boles/als_cns_scrnaseq/data/06_obj_reassembly/bpcells"))
    raw_mat <- raw_mat[, rownames(meta_sub)]

    obj <- CreateSeuratObject(counts = raw_mat, meta.data = meta_sub, assay = "RNA")

    obj <- NormalizeData(obj)

    obj[["RNA"]]$data <- as(obj[["RNA"]]$data, "dgCMatrix")

    harmony <- readRDS(require_file("/projects/b1169/boles/als_cns_scrnaseq/data/18_full_integration/brain_sc/harmony.rds"))
    harmony@cell.embeddings <- harmony@cell.embeddings[rownames(meta_sub), ]
    obj[["harmony"]] <- harmony

    obj@misc[["wgcna_consensus"]] <- readRDS(require_file(file))
    obj <- SetActiveWGCNA(obj, "wgcna_consensus")

    obj <- SetDatExpr(obj,
                      group_name = name,
                      group.by = "cell_type3",
                      use_metacells = T,
                      assay = "RNA",
                      layer = "data")

  } else {
    stop(paste0("Unrecognized type \"", type, "\" -- expected \"spatial\" or \"sc\"."))
  }

  return(obj)
}

obj1 <- load_wgcna_obj(obj1_file, type1, name1)
obj2 <- load_wgcna_obj(obj2_file, type2, name2)

# Rename each object's active WGCNA entry to a fixed ref/test name
active1 <- obj1@misc$active_wgcna
names(obj1@misc)[names(obj1@misc) == active1] <- "ref"
obj1@misc$active_wgcna <- "ref"

active2 <- obj2@misc$active_wgcna
names(obj2@misc)[names(obj2@misc) == active2] <- "test"
obj2@misc$active_wgcna <- "test"

# Pre-flight checks before the expensive NetRep call
tom_ref <- GetNetworkData(obj1, "ref")$TOMFiles
tom_test <- GetNetworkData(obj2, "test")$TOMFiles

if (!all(file.exists(tom_ref))){
  stop(paste0("Reference (", name1, ") TOM file(s) not found: ",
              paste(tom_ref[!file.exists(tom_ref)], collapse = ", "),
              " -- the file may have been moved or deleted since this ",
              "network was built."))
}
if (!all(file.exists(tom_test))){
  stop(paste0("Query (", name2, ") TOM file(s) not found: ",
              paste(tom_test[!file.exists(tom_test)], collapse = ", "),
              " -- the file may have been moved or deleted since this ",
              "network was built."))
}

# Check gene overlap between reference modules and query genes
ref_genes <- GetModules(obj1, "ref") %>%
  dplyr::filter(module != "grey") %>%
  dplyr::pull(gene_name)
query_genes <- colnames(GetDatExpr(obj2, "test"))

n_overlap <- length(intersect(ref_genes, query_genes))
min_overlap_genes <- 10 # change as needed

if (n_overlap < min_overlap_genes){
  stop(paste0("Only ", n_overlap, " gene(s) overlap between ", name1,
              "'s modules and ", name2, "'s available genes (minimum ",
              min_overlap_genes, ") -- check gene symbol formatting/",
              "capitalization matches between the two objects before ",
              "rerunning."))
}

# Assess preservation of the reference's modules in the query data
obj2 <- ModulePreservationNetRep(
  obj2,
  seurat_ref = obj1,
  name = "test",
  n_permutations = 10000,
  TOM_use = "test",
  n_threads = 16,
  wgcna_name = "test",
  wgcna_name_ref = "ref"
)

results <- GetModulePreservation(obj2,
                                 "test",
                                 "test")

write.csv(results$p.values,
          file = paste0(results_dir, "pvals_", name1, "_into_", name2, ".csv"))

write.csv(results$observed,
          file = paste0(results_dir, "observed_", name1, "_into_", name2, ".csv"))

p <- PlotModulePreservationLollipop(
  obj2,
  name = "test",
  features = "average",
  wgcna_name = "test"
) +
  ggtitle(paste0(name1, " projected\nto ", name2)) +
  theme(axis.text = element_text(color = "black"))

ggsave(p,
       filename = paste0(results_dir, "preservation_", name1, "_into_", name2, ".png"),
       units = "in", dpi = 600,
       height = nrow(results$p.values) * 0.7,
       width = 5)
