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

results_dir <- "results/deseq2_by_pathology/"
dir.create(results_dir, showWarnings = F, recursive = T)

data_dir <- "data/deseq2_by_pathology/"
dir.create(data_dir, showWarnings = F, recursive = T)

# Load annotated metadata and raw counts -------------------------------------

message("Reading in metadata and raw counts")

meta <- readRDS("data/04_spot_annotation/metadata.rds")

counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
counts <- counts[, rownames(meta)]

obj <- CreateSeuratObject(counts = counts, meta.data = meta, assay = "Spatial")

# Factorize grouping variable, Control as the reference level ---------------

obj$sex <- factor(obj$sex)
obj$ptdp <- factor(obj$ptdp, 
                   levels = c(F, T))
obj$pga <- factor(obj$pga,
                  levels = c(F, T))

obj <- obj %>%
  subset(region == "GM")

# Define comparisons, GM only ---------------------------------------------
# groups is a list-column so a single filter expression covers both
# single-group and merged-group rows; group_label is the plain-string
# version used for file/column naming.

guide <- tibble(
  tissues = c("mcx", "sc", "mcx", "sc", "mcx", "mcx", "sc"),
  groups = list(c("sALS"), c("sALS"), c("C9orf72"), c("C9orf72"), c("C9orf72"),
               c("sALS", "C9orf72"), c("sALS", "C9orf72")),
  group_label = c("sALS", "sALS", "C9orf72", "C9orf72", "C9orf72",
                  "ALS_merged", "ALS_merged"),
  features = c("ptdp", "ptdp", "ptdp", "ptdp", "pga", "ptdp", "ptdp")
) %>%
  mutate(file = paste0(features, "_", tissues, "_", group_label))

# Donors below this spot count are dropped from a comparison's pseudobulk.
min_spots_per_sample <- 10 # change as needed
min_samples_per_group <- 3 # change as needed

for (i in seq_len(nrow(guide))){
  
  message(paste0(guide$features[i], " in ", guide$tissues[i], " in ", guide$group_label[i]))

  sub <- subset(obj,
                tissue == guide$tissues[i] & group %in% guide$groups[[i]])
  
  file <- guide$file[i]
  
  comp_results_dir <- paste0(results_dir, file, "/")
  dir.create(comp_results_dir, showWarnings = F, recursive = T)
  
  bulk <- AggregateExpression(sub,
                              assays = "Spatial",
                              return.seurat = F,
                              # layer = "counts",
                              group.by = c("sample", guide$features[i]))
  
  exp <- bulk$Spatial
  
  # complete() adds an explicit n_spots = 0 row for a donor missing one feature status entirely.
  spot_counts <- sub@meta.data %>%
    dplyr::count(sample, !!sym(guide$features[i]), name = "n_spots") %>%
    tidyr::complete(sample, !!sym(guide$features[i]), fill = list(n_spots = 0))

  sample_table <- spot_counts %>%
    mutate(retained = n_spots >= min_spots_per_sample) %>%
    arrange(sample)

  write.csv(sample_table,
            file = paste0(comp_results_dir, "sample_filtering.csv"),
            row.names = F)

  dump <- sample_table %>%
    filter(retained == F) %>%
    pull(sample) %>%
    unique()

  meta_comp <- sub@meta.data %>%
    dplyr::select(sample, all_of(guide$features[i]), sex, age) %>%
    distinct() %>%
    filter(!(sample %in% dump)) %>%
    left_join(spot_counts, by = c("sample", guide$features[i])) %>%
    filter(n_spots >= min_spots_per_sample)

  if (any(table(meta_comp[[guide$features[i]]]) < min_samples_per_group)){
    message(paste0("Skipping ", guide$features[i], " in ", guide$tissues[i],
                   " (", guide$group_label[i], ") -- fewer than ",
                   min_samples_per_group, " samples per feature status have >= ",
                   min_spots_per_sample, " spots."))
    next
  }
  
  # sex/age kept in colData for reference, not the design (collinear with the sample blocking term).
  meta_comp <- meta_comp %>%
    mutate(sample2 = paste0(sample, "_", !!sym(guide$features[i]))) %>%
    dplyr::select(-n_spots) %>%
    dplyr::rename("feature" = guide$features[i])
  
  exp <- exp[, meta_comp$sample2, drop = F]
  
  idx <- match(colnames(exp), meta_comp$sample2)
  meta_comp <- meta_comp[idx, ]
  rownames(meta_comp) <- meta_comp$sample2
  
  tryCatch({
    
    dds <- DESeqDataSetFromMatrix(countData = exp,
                                  colData = meta_comp,
                                  design = ~ sample + feature) # change this as needed
    
    keep <- rowSums(counts(dds) >= 10) >= 10 # change these cutoffs as needed
    
    dds <- dds[keep, ]
    
    dds <- DESeq(dds)
    
    saveRDS(dds,
            file = paste0(data_dir, file, "_dds.rds"))
    
    # resultsNames(dds)
    
    set.seed(SEED)
    res <- results(dds,
                   contrast = c("feature", T, F),
                   filterFun = ihw,
                   independentFiltering = T)
    
    res <- as.data.frame(res)
    
    write.csv(res,
              file = paste0(comp_results_dir, guide$group_label[i], ".csv"))
    
    suppressMessages({
      res_shrunk <- lfcShrink(dds,
                              coef = "feature_TRUE_vs_FALSE",
                              type = "apeglm")
    })
    
    write.csv(res_shrunk,
              file = paste0(comp_results_dir, guide$group_label[i], "_lfc_shrunk.csv"))

  }, error = function(e){
    message(paste0("Skipping ", guide$features[i], " in ", guide$tissues[i],
                   " (", guide$group_label[i], ") -- DESeq2 pipeline failed: ",
                   conditionMessage(e)))
  })
  
}
