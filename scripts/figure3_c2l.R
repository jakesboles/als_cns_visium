suppressMessages({
  library(tidyverse)
  library(Seurat)
  library(BPCells)
  library(SPOTlight)
})

setwd("/projects/b1169/boles/als_cns_visium")

# Draft scatterpie figure -- one mcx section, one sc section. Not wired up
# to save anything yet, per explicit request -- just the code to look at
# interactively. Same example sections as figure3_spatial_overview.R
# (JSB146-7 for mcx, AN72-4 for sc), for consistency with that figure.

label_type <- "discrete"  # fewer, coarser cell types -- ~13-14 categories
                          # is already a lot of pie slices to read; the
                          # microglia_subtypes label set would make this
                          # illegible (same reasoning as c2l_downstream_
                          # analysis.R's choice, and matching the ~13-
                          # category scale gatelabNW/als_immune_public's
                          # own scatterpie script used)

sections <- c(mcx = "JSB146-7", sc = "AN72-4")

# Load 04's full CNS Seurat object (same BPCells pattern as
# figure3_spatial_overview.R) ------------------------------------------------

visium_meta <- readRDS("data/04_spot_annotation/metadata.rds")
visium_counts <- open_matrix_dir("data/04_spot_annotation/bpcells_data")
visium_counts <- visium_counts[, rownames(visium_meta)]
visium_images <- readRDS("data/04_spot_annotation/images.rds")

visium_obj <- CreateSeuratObject(counts = visium_counts, meta.data = visium_meta, assay = "Spatial")
visium_obj@images <- visium_images

# Per-section scatterpie ------------------------------------------------------

make_scatterpie <- function(tissue, section) {

  message(paste0(tissue, ": ", section))

  s <- subset(visium_obj, code == section)

  # 07c's per-combo metadata -- prop_q05_<celltype> columns are already
  # normalized composition (fraction of that spot's estimated cells),
  # the right shape for pie slices. Joined explicitly by barcode, not
  # cbind()'d -- same reasoning as c2l_downstream_analysis.R's own fix:
  # nothing should be trusted to stay in matching row order across two
  # independently-read tables.
  c2l <- read.csv(paste0("results/07_c2l/", tissue, "_", label_type, "/c2l_spot_metadata.csv"),
                   row.names = 1) %>%
    rownames_to_column("barcode") %>%
    dplyr::select(barcode, starts_with("prop_q05_"))

  s_meta <- s@meta.data %>%
    rownames_to_column("barcode") %>%
    inner_join(c2l, by = "barcode")
  message(paste0(nrow(s_meta), " of ", ncol(s), " ", section, " spots matched to C2L predictions"))

  rownames(s_meta) <- s_meta$barcode

  coords <- as.matrix(GetTissueCoordinates(s, image = section))
  colnames(coords) <- c("coord_y", "coord_x")
  class(coords) <- "numeric"

  # plotSpatialScatterpie() matches x/y positionally, not by rowname --
  # force props into coords' own row order explicitly rather than
  # trusting s_meta/coords to already agree.
  props <- s_meta[rownames(coords), ] %>%
    dplyr::select(starts_with("prop_q05_"))
  colnames(props) <- str_remove_all(colnames(props), "prop_q05_")

  # Defensive -- SPOTlight expects every spot to have a valid (nonzero)
  # pie; matches gatelabNW/als_immune_public's own scatterpie script.
  props$None <- ifelse(rowSums(props) == 0, 1, 0)

  plotSpatialScatterpie(
    x = coords,
    y = props,
    cell_types = colnames(props),
    img = FALSE,
    pie_scale = 0.4   # unverified starting point -- tune against the
                       # actual rendered plot; gatelabNW's own script
                       # used 0.215 at a different spot density/figure size
  ) +
    scale_y_reverse() +
    ggtitle(paste0(section, " (", tissue, ") -- Cell2Location composition")) +
    theme_minimal()
}

p_mcx <- make_scatterpie("mcx", sections["mcx"])
p_sc <- make_scatterpie("sc", sections["sc"])

p_mcx
p_sc
