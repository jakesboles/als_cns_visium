# Supplementary WGCNA figure for this project's own consensus WGCNA
# analysis (wgcna_consensus.R/wgcna_consensus_analysis.R output): the
# dendrogram and soft-power diagnostics are redrawn directly from the
# saved hdWGCNA experiment object (data/wgcna_consensus/
# wgcna_experiment_2pct.rds -- just @misc[[wgcna_name]], not a full
# Seurat object, per that script's own save step) via PlotDendrogram()/
# PlotSoftPowers(), reattached to a dummy Seurat object just large
# enough to hold the experiment (no raw counts/real spots needed, so
# still no TOM/soft-power recomputation). Mirrors
# als_cns_scrnaseq/r_scripts/figure2_wgcna_supp.R's own technique for
# its analogous microglial consensus WGCNA (same reattach-to-dummy-
# object approach, same reason to avoid embedding the already-rendered
# PNGs via cowplot::draw_image()/magick). Interactive, not a SLURM job
# -- matches this repo's existing figure3_*.R scripts and
# dataset_overview_figs.R, none of which get a jobs/*.sh wrapper.
#
# Scope is deliberately just the two diagnostics asked for (dendrogram,
# soft power) -- als_cns_scrnaseq's figure2_wgcna_supp.R also redraws a
# ModuleCorrelogram() panel and a (marked "NOT USED"/dead) LMM
# significance heatmap from that script's own downstream analysis;
# neither is reproduced here, to stay scoped to what was asked rather
# than padding this out to match that script's full surface area.
#
# Compartment labels for the per-compartment soft-power panels are
# recovered from PlotSoftPowers()'s own named return list
# (names(plot_list)), not hardcoded -- unlike wgcna_consensus.R itself
# (which labels panels from its own compartments <- unique(obj$
# compartment) at run time), this script never reconstructs the full
# Visium object, so it has no independent way to confirm hdWGCNA's
# internal multi_groups ordering if PlotSoftPowers() ever returns an
# unnamed list for a consensus (multi-group) object; the stop() below
# guards against silently mislabeling panels if that assumption doesn't
# hold, rather than guessing a fallback order.

suppressMessages({
  library(ggplot2)
  library(tidyverse)
  library(patchwork)
  library(hdWGCNA)
  library(Seurat)
})

setwd("/projects/b1169/boles/als_cns_visium")

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

data_dir <- "data/wgcna_consensus/"
plots_dir <- "figures/figure3/"
dir.create(plots_dir, recursive = T, showWarnings = F)

wgcna_name <- "wgcna_consensus"

# Dendrogram + soft power -- redrawn from the saved hdWGCNA experiment ------

wgcna_experiment <- readRDS(paste0(data_dir, "wgcna_experiment_2pct.rds"))

dummy_mat <- matrix(0,
                    nrow = length(wgcna_experiment$wgcna_genes),
                    ncol = 3,
                    dimnames = list(wgcna_experiment$wgcna_genes,
                                    paste0("spot", 1:3)))

obj <- CreateSeuratObject(counts = dummy_mat)
obj@misc[[wgcna_name]] <- wgcna_experiment
obj <- SetActiveWGCNA(obj, wgcna_name)

# PlotDendrogram() draws with base graphics (WGCNA::plotDendroAndColors),
# not a ggplot object, so it has to be captured inside a pdf()/dev.off()
# device block rather than passed through save_figure().
pdf(file = paste0(plots_dir, "wgcna_dendrogram.pdf"),
    height = 4, width = 4, bg = "white")
PlotDendrogram(obj, main = "Consensus WGCNA dendrogram")
dev.off()

plot_list <- PlotSoftPowers(obj)

compartment_labels <- names(plot_list)
if (is.null(compartment_labels)){
  stop("PlotSoftPowers()'s returned list isn't named by compartment -- ",
       "this script has no reconstructed Visium object to independently ",
       "recover wgcna_consensus.R's own compartments <- unique(obj$",
       "compartment) order, so per-panel labels can't be assigned safely. ",
       "Check hdWGCNA's actual list-naming behavior for ",
       "TestSoftPowersConsensus()/PlotSoftPowers() on this consensus ",
       "(multi-group) object before fixing this, rather than guessing a ",
       "fallback order.")
}

p_list <- lapply(seq_along(compartment_labels), function(i){
  plot_list[[i]][[1]] +
    ggtitle(paste0("Compartment: ", compartment_labels[i])) +
    theme_als_project(title_size = 7) +
    theme(plot.title = element_text(hjust = 0.5))
})

p <- wrap_plots(p_list, ncol = 2)
save_figure(p,
           filename = paste0(plots_dir, "wgcna_soft_powers.pdf"),
           height = 6, width = 6)
