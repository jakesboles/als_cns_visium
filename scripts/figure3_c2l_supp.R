suppressMessages({
  library(tidyverse)
  library(patchwork)
})

setwd("/projects/b1169/boles/als_cns_visium")

plots_dir <- "figures/supp7/"
dir.create(plots_dir, recursive = T, showWarnings = F)

source("../als_cns_scrnaseq/r_scripts/plot_theme.R")

label_type <- "microglia_subtypes"

tissues <- c(mcx = "MCX", sc = "SC")

csvs <- c("first_reconstruction_plot_data.csv",
          "second_reconstruction_plot_data.csv", 
          "training_loss.csv",
          "c2l_training_curve.csv",
          "reconstruction_plot_data.csv")

dfs <- list()

for (i in seq_along(csvs)) { 
  
  dfs[[i]] <- list()
  
  for (j in seq_along(tissues)) {
    
    dfs[[i]][[j]] <- read.csv(paste0("results/07_c2l/", names(tissues)[j], "_", label_type, "/", csvs[i]))
    
  }
  
  names(dfs[[i]]) <- tissues
}


# Reconstruction/QC panels, redrawn from 07a/07b's own saved CSV sidecars --
# no retraining or cluster access needed.

hist2d_panel <- function(df, xcol, ycol, xlab, ylab){

  ggplot(df, aes(x = log10(.data[[xcol]] + 1), y = log10(.data[[ycol]] + 1))) +
    geom_bin2d(bins = 50) +
    scale_fill_viridis_c(trans = "log10") +
    labs(x = xlab, y = ylab, fill = "Count") +
    theme_bw() +
    theme_als_project(title_size = 7) + 
    theme(legend.box.spacing = unit(0.01, "cm"),
          legend.position = "bottom",
          legend.text = element_text(angle = 90, vjust = 0.5, hjust = 1),
          plot.title = element_text(margin = margin(b = 1)))
}

elbo_panel <- function(df){
  epoch_col <- colnames(df)[1]
  elbo_col <- if ("elbo_train" %in% colnames(df)) "elbo_train" else tail(colnames(df), 1)

  
  df %>% 
    mutate(var = .data[[elbo_col]]/1e9) %>%
  ggplot(aes(x = .data[[epoch_col]], y = var)) +
    geom_line(linewidth = 0.3) +
    labs(x = "Epoch", y = "ELBO (1e9)") +
    scale_x_continuous(breaks = c(0, 125, 250)) +
    theme_bw() +
    theme_als_project(title_size = 7) + 
    theme(legend.box.spacing = unit(0.01, "cm"),
          plot.title = element_text(margin = margin(b = 1)))
}

p_list <- list()

mcx1 <- hist2d_panel(dfs[[1]]$MCX, "observed", "predicted_mu",
             "log10", "Post. expected\nvalue (log10)")
sc1 <- hist2d_panel(dfs[[1]]$SC, "observed", "predicted_mu",
                    "log10", "Post. expected\nvalue (log10)")
p_list[[1]] <- mcx1 + sc1 + 
  plot_layout(ncol = 1,
              guides = "collect") & 
  theme_als_project() &
  plot_annotation(title = "Reference reconstruction",
                  theme = theme(
                    plot.title = element_text(size = 7, hjust = 0.5))) & 
  theme(legend.position = "bottom",
        legend.box.spacing = unit(0.01, "cm"))

mcx2 <- hist2d_panel(dfs[[2]]$MCX, "cluster_mean_expression", "estimated_expression",
                     "Mean cluster exp (log10)", "Estimated\nexp (log10)")
sc2 <- hist2d_panel(dfs[[2]]$SC, "cluster_mean_expression", "estimated_expression",
                     "Mean cluster exp (log10)", "Estimated\nexp (log10)")

p_list[[2]] <- mcx2 + sc2 + 
  plot_layout(ncol = 1,
              guides = "collect") & 
  theme_als_project() &
  plot_annotation(title = "Reference signature fit",
                  theme = theme(
                    plot.title = element_text(size = 7, hjust = 0.5))) & 
  theme(legend.position = "bottom",
        legend.box.spacing = unit(0.01, "cm"))

# p2

mcx3 <- elbo_panel(dfs[[3]]$MCX)
sc3 <- elbo_panel(dfs[[3]]$SC)

p_list[[3]] <- mcx3 + sc3 + 
  plot_layout(ncol = 1) & 
  theme_als_project() & 
  plot_annotation(title = "Reference training",
                  theme = theme(
                    plot.title = element_text(size = 7, hjust = 0.5)))

# p3

mcx4 <- elbo_panel(dfs[[4]]$MCX)
sc4 <- elbo_panel(dfs[[4]]$SC)

p_list[[4]] <- mcx4 + sc4 + 
  plot_layout(ncol = 1) & 
  theme_als_project() & 
  plot_annotation(title = "Model training",
                  theme = theme(
                    plot.title = element_text(size = 7, hjust = 0.5)))

mcx5 <- hist2d_panel(dfs[[5]]$MCX,
                     "observed", "predicted_mu",
                     "log10", "Post. expected\nvalue (log10)")
sc5 <- hist2d_panel(dfs[[5]]$SC,
                     "observed", "predicted_mu",
                     "log10", "Post. expected\nvalue (log10)")

p_list[[5]] <- mcx5 + sc5 + 
  plot_layout(ncol = 1,
              guides = "collect") & 
  theme_als_project() &
  plot_annotation(title = "C2L reconstruction",
                  theme = theme(
                    plot.title = element_text(size = 7, hjust = 0.5))) & 
  theme(legend.position = "bottom",
        legend.box.spacing = unit(0.01, "cm"))

# p5

big_p <- wrap_plots(lapply(p_list, wrap_elements), 
                    nrow = 1)
save_figure(big_p,
            filename = paste0(plots_dir, "c2l_qc_reconstruction.pdf"),
            height = 2.7, width = 7)

make_tissue_row <- function(tissue, tissue_label){

  results_dir <- paste0("results/07_c2l/", tissue, "_", label_type, "/")

  p1 <- hist2d_panel(paste0(results_dir, "first_reconstruction_plot_data.csv"),
                     "observed", "predicted_mu",
                     "Data, log10", "Posterior expected value, log10",
                     paste0("Reference model reconstruction"))

  p2 <- hist2d_panel(paste0(results_dir, "second_reconstruction_plot_data.csv"),
                     "cluster_mean_expression", "estimated_expression",
                     "Mean expression per cluster, log10", "Estimated expression, log10",
                     paste0("Reference signature fit"))

  p3 <- elbo_panel(paste0(results_dir, "training_loss.csv"),
                   paste0("Reference model training"))

  p4 <- elbo_panel(paste0(results_dir, "c2l_training_curve.csv"),
                   paste0("Model training"))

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
           height = 2.7, width = 6.5)
