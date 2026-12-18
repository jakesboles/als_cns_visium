library(tidyverse)
library(Seurat)
library(scCustomize)
library(BPCells)
library(scales)

setwd("/projects/b1169/boles/als_cns_visium/")

data_dir <- "data/02_qc/"
results_dir <- "results/02_qc/"

dir.create(data_dir,
           F, T)
dir.create(results_dir,
           F, T)

counts <- open_matrix_dir("data/01_obj_creation/bpcells_muscle")
meta <- readRDS("data/01_obj_creation/muscle_metadata.rds")
images <- readRDS("data/01_obj_creation/muscle_images.rds")

obj <- CreateSeuratObject(counts = counts,
                          meta.data = meta,
                          assay = "Spatial")
obj@images <- images

obj <- Add_Mito_Ribo(obj,
                     species = "Hs")
obj <- Add_Cell_Complexity(obj,
                           assay = "Spatial")

saveRDS(obj@meta.data,
        file = paste0(data_dir, "prefilter_metadata.rds"))
# Set cutoffs ---------------------------------------

samples <- unique(obj$sample_id)
n_samples <- length(samples)

thresh_df <- data.frame(sample_id = samples,
                        umi_med = c(rep(NA, n_samples)),
                        umi_mad = c(rep(NA, n_samples)),
                        feature_med = c(rep(NA, n_samples)),
                        feature_mad = c(rep(NA, n_samples)),
                        max_col_idx = c(rep(NA, n_samples)),
                        max_row_idx = c(rep(NA, n_samples)),
                        min_col_idx = c(rep(NA, n_samples)),
                        min_row_idx = c(rep(NA, n_samples)))

meta <- obj@meta.data

for (i in seq_along(samples)){
  message(paste0("Getting cutoffs for ", samples[i]))
  
  df <- meta %>%
    filter(sample_id == samples[i])
  
  thresh_df$umi_med[i] <- median(log10(df$nCount_Spatial))
  
  thresh_df$umi_mad[i] <- stats::mad(log10(df$nCount_Spatial))
  
  thresh_df$feature_med[i] <- median(log10(df$nFeature_Spatial))
  
  thresh_df$feature_mad[i] <- stats::mad(log10(df$nFeature_Spatial))
  
  thresh_df$max_col_idx[i] <- max(df$array_col)
  
  thresh_df$max_row_idx[i] <- max(df$array_row)
  
  thresh_df$min_col_idx[i] <- min(df$array_col)
  
  thresh_df$min_row_idx[i] <- min(df$array_row)
  
}

# Pretty "strict" cutoffs of 2 x MA
thresh_df <- thresh_df %>%
  mutate(umi_lower = umi_med - 3*umi_mad,
         feature_lower = feature_med - 3*feature_mad,
         mito_upper = 20,
         umi_upper = umi_med + 2*umi_mad,
         feature_upper = feature_med + 2*feature_mad) %>%
  mutate(feature_lower = case_when(10^(feature_lower) < 300 ~ log10(300),
                                   .default = feature_lower),
         umi_lower = case_when(10^(umi_lower) < 300 ~ log10(300),
                               .default = umi_lower))

meta <- meta %>%
  rownames_to_column(var = "cell") %>%
  left_join(thresh_df,
            by = "sample_id")

qc_theme <- theme(
  axis.text.x = element_blank(),
  axis.ticks.x = element_blank(),
  legend.title = element_blank(),
  axis.title.x = element_blank(),
  strip.text = element_text(margin = margin(t = 1, b = 1, r = 2, l = 2)),
  plot.margin = margin(0, 0, 0, 0),
  plot.title = element_text(margin = margin(b = 1, "cm"),
                            hjust = 0.5),
  legend.box.spacing = unit(0.05, "cm")
)

qc_plot <- function(var,
                    title,
                    ylab,
                    log = c(T, F)){
  
  p <- meta %>% 
    # mutate(group = factor(group,
    #                       levels = c("Control", "sALS", "C9orf72"),
    #                       labels = c("Control", "sALS", "C9orf72-ALS")),
    #        tissue = factor(tissue, 
    #                        levels = c("mcx", "sc"),
    #                        labels = c("MCX", "SC"))) %>%
    # arrange(group) %>%
    # mutate(sample = fct_inorder(sample)) %>%
    ggplot(aes(x = sample_id,
               y = {{var}})) + 
    ggrastr::rasterize(
      geom_violin(linewidth = 0.25,
                  fill = "gray25"),
      dpi = 600) +
    # facet_wrap(. ~ tissue,
    #            ncol = 1) + 
    # scale_fill_manual(values = c("#b8b0a8", "#0CAA00", "#CC00FF")) + 
    labs(y = ylab) + 
    ggtitle(title) +
    theme_linedraw() + 
    # theme_als_project(title_size = 7) +
    qc_theme
  
  if (isTRUE(log)) { 
    p <- p + scale_y_log10()
  }
  
  return(p)
  
}

p_umi <- qc_plot(nCount_Spatial,
                 "Counts per spot",
                 "# UMIs per spot",
                 T)

p_feature <- qc_plot(nFeature_Spatial,
                     "Unique genes per spot",
                     "# genes per spot",
                     T)

p_mito <- qc_plot(percent_mito,
                  "Mitochondrial genes per spot",
                  "% mitochondrial\ngenes per spot",
                  F)

p_umi + p_feature + p_mito + 
  plot_layout(ncol = 1)

p <- meta %>%
  ggplot(aes(x = sample_id)) +
  geom_violin(aes(y = nFeature_Spatial)) +
  geom_point(aes(y = 10^(feature_lower))) +
  geom_point(aes(y = 10^(feature_upper))) +
  scale_y_log10() +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave(p,
       filename = paste0(results_dir, "nfeature_violins.png"),
       units = "in", dpi = 600,
       height = 6, width = 15)

# meta %>%
#   group_by(sample_id) %>%
#   summarize(n = n()) %>%
#   ggplot(aes(x = sample_id,
#              y = n)) +
#   geom_col() +
#   theme_linedraw() +
#   theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

p <- meta %>%
  ggplot(aes(x = sample_id)) +
  geom_violin(aes(y = nCount_Spatial)) +
  geom_point(aes(y = 10^(umi_lower))) +
  geom_point(aes(y = 10^(umi_upper))) +
  scale_y_log10() +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave(p,
       filename = paste0(results_dir, "ncount_violins.png"),
       units = "in", dpi = 600,
       height = 6, width = 15)

p <- meta %>% 
  ggplot(aes(x = sample_id)) + 
  geom_violin(aes(y = percent_mito)) +
  geom_hline(yintercept = 20) + 
  theme_linedraw() + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave(p,
       filename = paste0(results_dir, "mito_violins.png"),
       units = "in", dpi = 600,
       height = 6, width = 15)