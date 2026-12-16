# Builds .mtx/.csv inputs for 06b_c2l_object_prep.py's Cell2Location objects
suppressMessages({
  library(Seurat)
  library(BPCells)
  library(dplyr)
  library(Matrix)
})

setwd("/projects/b1169/boles/als_cns_visium")

data_dir <- "data/06_c2l_object_prep/"
dir.create(data_dir, showWarnings = F, recursive = T)

tissues <- data.frame(
  file = c("mcx", "sc"),
  scrna_tissue = c("Motor cortex", "Cervical spinal cord"),
  visium_tissue = c("mcx", "sc")
)

# scRNAseq references, one per tissue
message("Reading in scRNAseq reference metadata and counts")

scrna_meta <- readRDS("/projects/b1169/boles/als_cns_scrnaseq/data/20_subcluster_phenotyping/microglia/full_metadata.rds")
scrna_counts <- open_matrix_dir("/projects/b1169/boles/als_cns_scrnaseq/data/06_obj_reassembly/bpcells")

for (i in seq_len(nrow(tissues))){

  file <- tissues$file[i]

  message(paste0("scRNAseq reference: ", file))

  meta_sub <- scrna_meta %>%
    filter(tissue == tissues$scrna_tissue[i])

  counts_sub <- scrna_counts[, rownames(meta_sub)]

  obj <- CreateSeuratObject(counts = counts_sub, meta.data = meta_sub)

  counts_matrix <- as(GetAssayData(obj, layer = "counts"), "dgCMatrix")

  writeMM(counts_matrix, file = paste0(data_dir, file, "_sc_counts.mtx"))
  write.csv(obj@meta.data, file = paste0(data_dir, file, "_sc_cell_metadata.csv"), row.names = T)
  write.csv(data.frame(gene = rownames(counts_matrix)),
            file = paste0(data_dir, file, "_sc_gene_metadata.csv"), row.names = F)
}

# Visium queries, split by tissue the same way
message("Reading in Visium metadata, counts, and images")

visium_meta <- readRDS("data/04_spot_annotation/metadata.rds")
visium_counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
visium_counts <- visium_counts[, rownames(visium_meta)]
visium_images <- readRDS("data/04_spot_annotation/images.rds")

visium_obj <- CreateSeuratObject(counts = visium_counts, meta.data = visium_meta, assay = "Spatial")
visium_obj@images <- visium_images

for (i in seq_len(nrow(tissues))){

  file <- tissues$file[i]

  message(paste0("Visium query: ", file))

  sub <- visium_obj %>%
    subset(tissue == tissues$visium_tissue[i])

  counts_matrix <- as(GetAssayData(sub, layer = "counts"), "dgCMatrix")

  writeMM(counts_matrix, file = paste0(data_dir, file, "_spatial_counts.mtx"))
  write.csv(sub@meta.data, file = paste0(data_dir, file, "_spatial_cell_metadata.csv"), row.names = T)
  write.csv(data.frame(gene = rownames(counts_matrix)),
            file = paste0(data_dir, file, "_spatial_gene_metadata.csv"), row.names = F)
}

message("Done")
