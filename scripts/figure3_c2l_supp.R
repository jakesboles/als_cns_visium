suppressMessages({
  library(tidyverse)
  library(patchwork)
})

setwd("/projects/b1169/boles/als_cns_visium")

plots_dir <- "figures/supp7/"
dir.create(plots_dir, recursive = T, showWarnings = F)

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

label_type <- "discrete"

tissues <- c(mcx = "MCX", sc = "SC")

# Reconstruction/QC panels, redrawn from 07a/07b's own saved CSV sidecars --
# no retraining or cluster access needed.

hist2d_panel <- function(csv_path, xcol, ycol, xlab, ylab, title){
  df <- read.csv(csv_path)

  ggplot(df, aes(x = log10(.data[[xcol]] + 1), y = log10(.data[[ycol]] + 1))) +
    geom_bin2d(bins = 50) +
    scale_fill_viridis_c(trans = "log10") +
    labs(x = xlab, y = ylab, title = title, fill = "Count") +
    theme_bw(base_size = 6) +
    theme_als_project()
}

elbo_panel <- function(csv_path, title){
  df <- read.csv(csv_path)
  epoch_col <- colnames(df)[1]
  elbo_col <- if ("elbo_train" %in% colnames(df)) "elbo_train" else tail(colnames(df), 1)

  ggplot(df, aes(x = .data[[epoch_col]], y = .data[[elbo_col]])) +
    geom_line(linewidth = 0.3) +
    labs(x = "Epoch", y = "ELBO", title = title) +
    theme_bw(base_size = 6) +
    theme_als_project()
}

make_tissue_row <- function(tissue, tissue_label){

  results_dir <- paste0("results/07_c2l/", tissue, "_", label_type, "/")

  p1 <- hist2d_panel(paste0(results_dir, "first_reconstruction_plot_data.csv"),
                     "observed", "predicted_mu",
                     "Data, log10", "Posterior expected value, log10",
                     paste0(tissue_label, ": reference model reconstruction"))

  p2 <- hist2d_panel(paste0(results_dir, "second_reconstruction_plot_data.csv"),
                     "cluster_mean_expression", "estimated_expression",
                     "Mean expression per cluster, log10", "Estimated expression, log10",
                     paste0(tissue_label, ": reference signature fit"))

  p3 <- elbo_panel(paste0(results_dir, "training_loss.csv"),
                   paste0(tissue_label, ": reference model training"))

  p4 <- elbo_panel(paste0(results_dir, "c2l_training_curve.csv"),
                   paste0(tissue_label, ": C2L model training"))

  p5 <- hist2d_panel(paste0(results_dir, "reconstruction_plot_data.csv"),
                     "observed", "predicted_mu",
                     "Data, log10", "Posterior expected value, log10",
                     paste0(tissue_label, ": C2L reconstruction"))

  list(p1, p2, p3, p4, p5)
}

panels <- c(make_tissue_row("mcx", tissues["mcx"]),
           make_tissue_row("sc", tissues["sc"]))

p <- wrap_plots(panels, nrow = 2, byrow = TRUE)

save_figure(p,
           filename = paste0(plots_dir, "c2l_qc_reconstruction.pdf"),
           height = 5.5, width = 13)
