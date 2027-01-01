suppressMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(multcomp)
})

# Raise emmeans's observation-count limit so joint_tests() uses Satterthwaite df, not asymptotic
emm_options(lmerTest.limit = Inf)

setwd("/projects/b1169/boles/als_cns_visium")

results_root <- "results/07_c2l"
results_out <- paste0(results_root, "/analysis/")
dir.create(results_out,
           showWarnings = F,
           recursive = T)

label_type <- "microglia_subtypes" # change if wanting to use microglia subtypes

# Load C2L metadata + Seurat metadata

mcx_c2l <- read.csv(paste0(results_root, "/mcx_", label_type, "/c2l_spot_metadata.csv"),
                    row.names = 1) %>%
  dplyr::select(-matches("q0001|q95|q50"))

sc_c2l <- read.csv(paste0(results_root, "/sc_", label_type, "/c2l_spot_metadata.csv"),
                   row.names = 1) %>%
  dplyr::select(-matches("q0001|q95|q50"))

mcx_meta <- read.csv("data/06_c2l_object_prep/mcx_spatial_cell_metadata.csv",
                     row.names = 1) %>%
  rownames_to_column("barcode")

sc_meta <- read.csv("data/06_c2l_object_prep/sc_spatial_cell_metadata.csv",
                    row.names = 1) %>%
  rownames_to_column("barcode")

# Join explicitly by barcode rather than relying on row order
mcx_full <- inner_join(mcx_meta, mcx_c2l %>% rownames_to_column("barcode"), by = "barcode")
message(paste0(nrow(mcx_full), " of ", nrow(mcx_meta), " mcx spots matched to C2L predictions"))

sc_full <- inner_join(sc_meta, sc_c2l %>% rownames_to_column("barcode"), by = "barcode")
message(paste0(nrow(sc_full), " of ", nrow(sc_meta), " sc spots matched to C2L predictions"))

# Restrict to GM everywhere
mcx_full <- mcx_full %>% filter(region == "GM")
sc_full <- sc_full %>% filter(region == "GM")

# Split cell types shared across tissues vs. unique to one
mcx_cells <- colnames(mcx_c2l)[str_starts(colnames(mcx_c2l), "q05")] %>%
  str_remove_all("q05_")

sc_cells <- colnames(sc_c2l)[str_starts(colnames(sc_c2l), "q05")] %>%
  str_remove_all("q05_")

shared_cells <- intersect(mcx_cells, sc_cells)
mcx_unique_cells <- setdiff(mcx_cells, sc_cells)
sc_unique_cells <- setdiff(sc_cells, mcx_cells)

fit <- list()
emm <- list()
stats <- list()
joint_tests_list <- list()

# pTDP: both tissues, ALS subtypes kept separate, Controls excluded

mcx_ptdp <- mcx_full %>%
  filter(group %in% c("sALS", "C9orf72")) %>%
  mutate(group = factor(group, levels = c("sALS", "C9orf72")),
         ptdp = factor(ptdp, levels = c(FALSE, TRUE)))

sc_ptdp <- sc_full %>%
  filter(group %in% c("sALS", "C9orf72")) %>%
  mutate(group = factor(group, levels = c("sALS", "C9orf72")),
         ptdp = factor(ptdp, levels = c(FALSE, TRUE)))

# Shared cells: full tissue*group*ptdp model

for (cell in shared_cells) {

  key <- paste0("ptdp_shared_", cell)
  message(paste0("ptdp (shared, both tissues): ", cell))

  cols <- c("code", "sample", "tissue", "group", "ptdp", "total_estimated_cells_q05", paste0("q05_", cell))

  tab <- rbind(mcx_ptdp %>% dplyr::select(all_of(cols)),
               sc_ptdp %>% dplyr::select(all_of(cols)))

  formula <- as.formula(paste0("log1p(q05_", cell, ") ~ tissue * group * ptdp + log1p(total_estimated_cells_q05) + (1 | sample/code) + (1 | sample:code:ptdp)"))

  # Isolate one cell type's fit failure from the rest
  tryCatch({

    fit[[key]] <- lmerTest::lmer(formula, data = tab)

    suppressMessages({
      jt <- joint_tests(fit[[key]])
      print(jt)

      emm[[key]] <- emmeans(fit[[key]], pairwise ~ ptdp | tissue * group)
    })

    jt_df <- as.data.frame(jt)

    joint_tests_list[[key]] <- jt_df %>%
      mutate(cell = cell, feature = "ptdp", cell_scope = "shared")

    stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = cell, feature = "ptdp", cell_scope = "shared")

  }, error = function(e) {
    message(paste0("  Skipping ", cell, " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

# MCX-unique / SC-unique cells: no tissue term possible

for (tissue_name in c("mcx", "sc")) {

  tissue_cells <- if (tissue_name == "mcx") mcx_unique_cells else sc_unique_cells
  tissue_tab_full <- if (tissue_name == "mcx") mcx_ptdp else sc_ptdp

  for (cell in tissue_cells) {

    key <- paste0("ptdp_", tissue_name, "_unique_", cell)
    message(paste0("ptdp (", tissue_name, "-unique): ", cell))

    cols <- c("sample", "group", "ptdp", "total_estimated_cells_q05", paste0("q05_", cell))

    tab <- tissue_tab_full %>% dplyr::select(all_of(cols))

    formula <- as.formula(paste0("log1p(q05_", cell, ") ~ group * ptdp + log1p(total_estimated_cells_q05) + (1 | sample) + (1 | sample:ptdp)"))

    # Isolate one cell type's fit failure from the rest
    tryCatch({

      fit[[key]] <- lmerTest::lmer(formula, data = tab)

      suppressMessages({
        jt <- joint_tests(fit[[key]])
        print(jt)

        emm[[key]] <- emmeans(fit[[key]], pairwise ~ ptdp | group)
      })

      jt_df <- as.data.frame(jt)

      joint_tests_list[[key]] <- jt_df %>%
        mutate(cell = cell, feature = "ptdp", cell_scope = paste0(tissue_name, "_unique"))

      stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
        mutate(.group = str_remove_all(.group, " ")) %>%
        mutate(cell = cell, feature = "ptdp", cell_scope = paste0(tissue_name, "_unique"))

    }, error = function(e) {
      message(paste0("  Skipping ", cell, " -- lmer/emmeans failed: ",
                     conditionMessage(e)))
    })
  }
}

# pGA: MCX only, C9orf72 only

mcx_pga <- mcx_full %>%
  filter(group == "C9orf72") %>%
  mutate(pga = factor(pga, levels = c(FALSE, TRUE)))

for (cell in mcx_cells) {

  key <- paste0("pga_mcx_", cell)
  message(paste0("pga (mcx, C9orf72 only): ", cell))

  cols <- c("sample", "pga", "total_estimated_cells_q05", paste0("q05_", cell))

  tab <- mcx_pga %>% dplyr::select(all_of(cols))

  formula <- as.formula(paste0("log1p(q05_", cell, ") ~ pga + log1p(total_estimated_cells_q05) + (1 | sample) + (1 | sample:pga)"))

  tryCatch({

    fit[[key]] <- lmerTest::lmer(formula, data = tab)

    suppressMessages({
      jt <- joint_tests(fit[[key]])
      print(jt)

      emm[[key]] <- emmeans(fit[[key]], pairwise ~ pga)
    })

    jt_df <- as.data.frame(jt)

    joint_tests_list[[key]] <- jt_df %>%
      mutate(cell = cell, feature = "pga", cell_scope = "mcx_only")

    stats[[key]] <- multcomp::cld(emm[[key]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = cell, feature = "pga", cell_scope = "mcx_only")

  }, error = function(e) {
    message(paste0("  Skipping ", cell, " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

# Save ------------------------------------------------------------------

saveRDS(fit,
        file = paste0(results_out, "lmer_fits_by_pathology.rds"))
saveRDS(emm,
        file = paste0(results_out, "lmer_emm_by_pathology.rds"))

stats_df <- list_rbind(compact(stats))

write.csv(stats_df,
          file = paste0(results_out, "lmer_group_comparisons_by_pathology.csv"),
          row.names = F)

# neg_log10_p avoids the underflow of raw p.value to exactly 0 at this N
joint_tests_df <- list_rbind(compact(joint_tests_list)) %>%
  dplyr::rename("term" = "model term") %>%
  mutate(neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10))

write.csv(joint_tests_df,
          file = paste0(results_out, "lmer_joint_tests_combined_by_pathology.csv"),
          row.names = F)

message("Plotting cell-type abundance by pathology status")

# Tissue-unique/pga-only models have no `tissue` term in their emmeans grid -- fill it in from cell_scope
stats_df <- stats_df %>%
  mutate(tissue = case_when(
    !is.na(tissue) ~ tissue,
    cell_scope == "mcx_unique" ~ "mcx",
    cell_scope == "sc_unique" ~ "sc",
    cell_scope == "mcx_only" ~ "mcx",
    TRUE ~ NA_character_
  ))

ptdp_stats <- stats_df %>% filter(feature == "ptdp")
n_ptdp_cells <- length(unique(ptdp_stats$cell))

p_ptdp <- ptdp_stats %>%
  ggplot(aes(x = ptdp,
             y = emmean)) +
  geom_crossbar(aes(ymin = lower.CL,
                    ymax = upper.CL,
                    fill = group),
                position = position_dodge(width = 1)) +
  geom_text(aes(label = .group,
                y = (upper.CL + emmean) / 2,
                group = group),
            position = position_dodge(width = 1)) +
  scale_x_discrete(breaks = c("FALSE", "TRUE"),
                   labels = c("pTDP-", "pTDP+")) +
  scale_fill_manual(breaks = c("sALS", "C9orf72"),
                    values = c("magenta1", "chartreuse1")) +
  facet_grid(tissue ~ cell,
             scales = "free_y") +
  labs(y = "EMM (log1p q05 abundance)", fill = NULL) +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text = element_text(color = "black"),
        legend.position = "bottom",
        strip.text = element_text(color = "white", face = "bold"),
        strip.background = element_rect(fill = "black"))
ggsave(p_ptdp,
       filename = paste0(results_out, "lmer_stats_overview_ptdp.png"),
       units = "in", dpi = 600,
       height = 6,
       width = n_ptdp_cells * 1.2)

pga_stats <- stats_df %>%
  filter(feature == "pga") %>%
  # The pga model is single-group (C9orf72) by construction and never fits `group` as a
  # term, so it has no real group column to color by; backfilled only so the legend/palette
  # matches the ptdp plot -- every bar below renders as this one color.
  mutate(group = "C9orf72")
n_pga_cells <- length(unique(pga_stats$cell))

p_pga <- pga_stats %>%
  ggplot(aes(x = pga,
             y = emmean)) +
  geom_crossbar(aes(ymin = lower.CL,
                    ymax = upper.CL,
                    fill = group),
                position = position_dodge(width = 1)) +
  geom_text(aes(label = .group,
                y = (upper.CL + emmean) / 2,
                group = group),
            position = position_dodge(width = 1)) +
  scale_x_discrete(breaks = c("FALSE", "TRUE"),
                   labels = c("pGA-", "pGA+")) +
  scale_fill_manual(breaks = c("sALS", "C9orf72"),
                    values = c("magenta1", "chartreuse1")) +
  facet_wrap(. ~ cell,
             scales = "free_y",
             nrow = 1) +
  labs(y = "EMM (log1p q05 abundance)", fill = NULL) +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text = element_text(color = "black"),
        legend.position = "bottom",
        strip.text = element_text(color = "white", face = "bold"),
        strip.background = element_rect(fill = "black"))
ggsave(p_pga,
       filename = paste0(results_out, "lmer_stats_overview_pga.png"),
       units = "in", dpi = 600,
       height = 4,
       width = n_pga_cells * 1.2)
