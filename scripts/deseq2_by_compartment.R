# Pseudobulk DESeq2 by anatomical compartment (mcx GM/WM, sc GM/WM), pseudobulked per donor.

suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(DESeq2)
  library(apeglm)
  library(IHW)
})

setwd("/projects/b1169/boles/als_cns_visium")

SEED <- 256

results_dir <- "results/deseq2_by_compartment/"
dir.create(results_dir, showWarnings = F, recursive = T)

data_dir <- "data/deseq2_by_compartment/"
dir.create(data_dir, showWarnings = F, recursive = T)

# Load annotated metadata and raw counts -------------------------------------

message("Reading in metadata and raw counts")

meta <- readRDS("data/04_spot_annotation/metadata.rds")

counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
counts <- counts[, rownames(meta)]

obj <- CreateSeuratObject(counts = counts, meta.data = meta, assay = "Spatial")

# Factorize grouping variable, Control as the reference level ---------------

obj$group <- factor(obj$group, levels = c("Control", "sALS", "C9orf72"))
obj$sex <- factor(obj$sex)

# Define compartments (GM/WM only) ---------------------------------------

compartments <- data.frame(
  tissue = c("mcx", "mcx", "sc", "sc"),
  region = c("GM", "WM", "GM", "WM"),
  title = c("Motor cortex gray matter", "Motor cortex white matter",
           "Spinal cord gray matter", "Spinal cord white matter"),
  file = c("mcx_gm", "mcx_wm", "sc_gm", "sc_wm")
)

# Donors below this spot count are dropped from a compartment's pseudobulk.
min_spots_per_sample <- 10 # change as needed
min_samples_per_group <- 3 # change as needed

for (i in seq_len(nrow(compartments))){

  message(paste0(compartments$title[i], " (", i, "/", nrow(compartments), ")"))

  sub <- subset(obj,
               tissue == compartments$tissue[i] & region == compartments$region[i])

  file <- compartments$file[i]

  comp_results_dir <- paste0(results_dir, file, "/")
  dir.create(comp_results_dir, showWarnings = F, recursive = T)

  bulk <- AggregateExpression(sub,
                              assays = "Spatial",
                              return.seurat = F,
                              # layer = "counts",
                              group.by = c("sample"))

  exp <- bulk$Spatial

  spot_counts <- sub@meta.data %>%
    dplyr::count(sample, name = "n_spots")

  sample_table <- sub@meta.data %>%
    dplyr::select(sample, group) %>%
    distinct() %>%
    left_join(spot_counts, by = "sample") %>%
    mutate(retained = n_spots >= min_spots_per_sample) %>%
    arrange(group, sample)

  write.csv(sample_table,
            file = paste0(comp_results_dir, "sample_filtering.csv"),
            row.names = F)

  meta_comp <- sub@meta.data %>%
    dplyr::select(c(sample, group, sex, age)) %>%
    distinct() %>%
    left_join(spot_counts, by = "sample") %>%
    filter(n_spots >= min_spots_per_sample)

  if (any(table(meta_comp$group) < min_samples_per_group)){
    message(paste0("Skipping ", compartments$title[i], " -- fewer than ",
                   min_samples_per_group, " samples per group have >= ",
                   min_spots_per_sample, " spots."))
    next
  }

  meta_comp <- meta_comp %>%
    dplyr::select(-n_spots) %>%
    mutate(age_scale = scale(age, center = T, scale = T)[,1])

  exp <- exp[, meta_comp$sample, drop = F]

  idx <- match(colnames(exp), meta_comp$sample)
  meta_comp <- meta_comp[idx, ]
  rownames(meta_comp) <- meta_comp$sample

  tryCatch({

    dds <- DESeqDataSetFromMatrix(countData = exp,
                                  colData = meta_comp,
                                  design = ~ sex + age_scale + group) # change this as needed

    keep <- rowSums(counts(dds) >= 10) >= 10 # change these cutoffs as needed

    dds <- dds[keep, ]

    dds <- DESeq(dds)

    saveRDS(dds,
            file = paste0(data_dir, file, "_dds.rds"))

    # resultsNames(dds)

    set.seed(SEED)
    res <- results(dds,
                   contrast = c("group", "sALS", "Control"),
                   filterFun = ihw,
                   independentFiltering = T)

    res <- as.data.frame(res)

    write.csv(res,
              file = paste0(comp_results_dir, "sALS_vs_Control.csv"))

    suppressMessages({
      res_shrunk <- lfcShrink(dds,
                              coef = "group_sALS_vs_Control",
                              type = "apeglm")
    })

    write.csv(res_shrunk,
              file = paste0(comp_results_dir, "sALS_vs_Control_lfc_shrunk.csv"))

    set.seed(SEED)
    res <- results(dds,
                   contrast = c("group", "C9orf72", "Control"),
                   filterFun = ihw,
                   independentFiltering = T)

    res <- as.data.frame(res)

    write.csv(res,
              file = paste0(comp_results_dir, "C9orf72_vs_Control.csv"))

    suppressMessages({
      res_shrunk <- lfcShrink(dds,
                              coef = "group_C9orf72_vs_Control",
                              type = "apeglm")
    })

    write.csv(res_shrunk,
              file = paste0(comp_results_dir, "C9orf72_vs_Control_lfc_shrunk.csv"))

  }, error = function(e){
    message(paste0("Skipping ", compartments$title[i], " -- DESeq2 pipeline failed: ",
                   conditionMessage(e)))
  })

}
