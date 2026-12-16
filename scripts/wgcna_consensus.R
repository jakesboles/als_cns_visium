suppressMessages({
  library(hdWGCNA)
  library(Seurat)
  library(scCustomize)
  library(tidyverse)
  library(patchwork)
  library(UCell)
  library(cowplot)
  library(BPCells)
})

message2 <- function(text){
  v1 <- paste(rep("~", 15),
              collapse = "")
  message(paste0(v1, text, v1))
}

setwd("/projects/b1169/boles/als_cns_visium")

theme_set(theme_cowplot())
set.seed(256)
enableWGCNAThreads(nThreads = 16)

data_dir <- "data/wgcna_consensus/"
dir.create(data_dir, showWarnings = F, recursive = T)

results_dir <- "results/wgcna_consensus/"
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

# Restrict to the 4 anatomical compartments
obj <- obj %>%
  subset(region %in% c("WM", "GM"))

obj$dummy <- 1
obj$compartment <- paste0(obj$tissue, "_", obj$region)

compartments <- unique(obj$compartment)

# Abort if any compartment is too sparse for stable metacell construction
min_cells <- 200 # change as needed

cell_counts <- table(obj@meta.data$compartment)
if (any(cell_counts < min_cells)){
  stop(paste0("At least one compartment has too few spots for stable ",
              "metacell construction (min_cells = ", min_cells, "): ",
              paste(names(cell_counts), cell_counts, sep = " = ", collapse = ", ")))
}

obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj)

obj <- ScaleData(obj)

message2("Selecting genes expressed in at least 5% of spots")

pe <- rowMeans(GetAssayData(obj, layer = "data", assay = "Spatial") > 0)
genes_keep <- names(pe)[pe > 0.02] # change this cutoff as needed

message2("Setting up hdWGCNA")

obj <- SetupForWGCNA(obj,
                     gene_select = "custom",
                     features = genes_keep,
                     wgcna_name = "wgcna_consensus")

message2("Constructing metacells")

obj <- MetacellsByGroups(
  seurat_obj = obj,
  group.by = c("code", "compartment", "dummy"),
  reduction = "cca",
  k = 25, # change as needed
  max_shared = 10, # change as needed
  ident.group = "dummy"
)

obj <- NormalizeMetacells(obj)
obj <- ScaleMetacells(obj, features = VariableFeatures(obj))
obj <- RunPCAMetacells(obj, features = VariableFeatures(obj))

obj <- RunHarmonyMetacells(obj, group.by.vars = "code")

obj <- SetMultiExpr(
  obj,
  group_name = 1,
  group.by = "dummy",
  multi.group.by = "compartment",
  multi_groups = compartments,
  assay = "Spatial",
  layer = "data",
  use_metacells = T
)

message2("Testing soft powers")

obj <- TestSoftPowersConsensus(obj)

plot_list <- PlotSoftPowers(obj)

p_list <- lapply(seq_along(compartments), function(i){
  plot_list[[i]][[1]] +
    ggtitle(paste0("Compartment: ", compartments[i])) +
    theme(plot.title = element_text(hjust = 0.5))
})
p <- wrap_plots(p_list, ncol = 2)
ggsave(p,
       filename = paste0(results_dir, "soft_power_2pct.png"),
       units = "in", dpi = 600,
       height = 8, width = 8)

power_table <- GetPowerTable(obj)
write.csv(power_table,
          file = paste0(results_dir, "soft_powers_2pct.csv"),
          row.names = F)

message2("Constructing consensus network")

tom_dir <- paste0(data_dir, "tom/")
dir.create(tom_dir, showWarnings = F, recursive = T)

setwd(tom_dir)
tryCatch({
  obj <- ConstructNetwork(obj,
                          tom_name = "wgcna_consensus",
                          consensus = T,
                          overwrite_tom = T)
}, finally = {
  setwd("/projects/b1169/boles/als_cns_visium")
})

png(paste0(results_dir, "dendrogram_2pct.png"),
    height = 8, width = 8, units = "in", res = 600)
PlotDendrogram(obj, main = "Consensus dendrogram")
dev.off()

message2("Computing module eigengenes and connectivity")

obj <- SetActiveWGCNA(obj, "wgcna_consensus")
obj <- ModuleEigengenes(obj, group.by.vars = "code")

# Coerce to a real sparse matrix right before the correlation step needs it
obj[["Spatial"]]$data <- as(obj[["Spatial"]]$data, "dgCMatrix")

obj <- ModuleConnectivity(obj, group_name = 1, group.by = "dummy")

p <- PlotKMEs(obj, ncol = 4, text_size = 4)
ggsave(p,
       filename = paste0(results_dir, "module_connectivity_2pct.png"),
       units = "in", dpi = 600,
       height = 12, width = 12)

mods <- obj@misc[["wgcna_consensus"]][["wgcna_modules"]]
write.csv(mods,
          file = paste0(results_dir, "modules_2pct.csv"),
          row.names = F)

message2("Scoring modules with UCell")

module_names <- setdiff(unique(mods$module), "grey")

gene_sets <- lapply(module_names, function(m){
  mods$gene_name[mods$module == m]
})
names(gene_sets) <- module_names

maxrank <- max(lengths(gene_sets))

obj <- AddModuleScore_UCell(obj, features = gene_sets, maxRank = maxrank)
obj <- SmoothKNN(obj,
                 signature.names = paste0(names(gene_sets), "_UCell"),
                 reduction = "cca")

scores <- obj@meta.data %>%
  dplyr::select(code, sample, group, tissue, region, ptdp, pga, batch, age, sex, matches("_UCell_kNN$"))

write.csv(scores,
          file = paste0(results_dir, "module_scores_ucell_2pct.csv"),
          row.names = T)

message2("Saving module eigengenes")

hMEs <- GetMEs(obj, harmonized = T)
write.csv(hMEs,
          file = paste0(results_dir, "module_eigengenes_2pct.csv"))

png(paste0(results_dir, "module_eigengene_correlogram_2pct.png"),
    height = 8, width = 8, units = "in", res = 600)
ModuleCorrelogram(obj, features = "MEs")
dev.off()

message2("Saving hdWGCNA experiment object")

wgcna_experiment <- obj@misc[["wgcna_consensus"]]
saveRDS(wgcna_experiment,
        file = paste0(data_dir, "wgcna_experiment_2pct.rds"))
