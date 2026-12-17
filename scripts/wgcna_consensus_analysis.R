suppressMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(multcomp)
  library(msigdbr)
  library(clusterProfiler)
})

emm_options(lmerTest.limit = Inf)

setwd("/projects/b1169/boles/als_cns_visium")

data_dir <- "data/wgcna_consensus/"
results_dir <- "results/wgcna_consensus/"

message("Reading in module UCell scores")

scores <- read.csv(paste0(results_dir, "module_scores_ucell.csv"))

scores <- scores %>%
  mutate(compartment = paste0(tissue, "_", region),
         compartment = factor(compartment, levels = sort(unique(compartment))),
         group = factor(group, levels = c("Control", "sALS", "C9orf72")))

cols <- colnames(scores)[str_detect(colnames(scores), "_UCell_kNN$")]
color <- str_remove_all(cols, "_UCell_kNN")

fit <- vector("list", length(cols))
emm <- vector("list", length(cols))
stats <- vector("list", length(cols))
joint_tests_list <- vector("list", length(cols))
names(fit) <- names(emm) <- names(stats) <- names(joint_tests_list) <- color

# Mixed model of module expression by group within each compartment
for (i in seq_along(cols)){

  message(color[i])

  df <- scores %>%
    dplyr::rename(active_col = all_of(cols[i]))

  tryCatch({

    fit[[i]] <- lmerTest::lmer(active_col ~ group * compartment + (1 | sample/code) + (1 | sample:compartment),
                               data = df)

    suppressMessages({
      jt <- joint_tests(fit[[i]])
      print(jt)

      emm[[i]] <- emmeans(fit[[i]], pairwise ~ group | compartment)
    })

    jt_df <- as.data.frame(jt)

    write.csv(jt_df,
              file = paste0(results_dir, color[i], "_lmer_joint_tests.csv"),
              row.names = F)

    joint_tests_list[[i]] <- jt_df %>%
      dplyr::rename("term" = "model term") %>%
      mutate(module = color[i])

    stats[[i]] <- multcomp::cld(emm[[i]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(module = color[i])

  }, error = function(e){
    message(paste0("Skipping ", color[i], " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })

}

message("Saving model objects and comparison table")

saveRDS(fit,
        file = paste0(data_dir, "lmer_fits.rds"))
saveRDS(emm,
        file = paste0(data_dir, "lmer_emm.rds"))

stats_df <- list_rbind(compact(stats))

write.csv(stats_df,
          file = paste0(results_dir, "lmer_group_comparisons.csv"),
          row.names = F)

# Combined module x term joint-tests table
joint_tests_df <- list_rbind(compact(joint_tests_list))

write.csv(joint_tests_df,
          file = paste0(results_dir, "lmer_joint_tests_combined.csv"),
          row.names = F)

message("Plotting module expression by group and compartment")

p <- stats_df %>%
  ggplot(aes(x = compartment,
             y = emmean)) +
  geom_crossbar(aes(ymin = lower.CL,
                    ymax = upper.CL,
                    fill = group),
                position = position_dodge(width = 1)) +
  geom_text(aes(label = .group,
                y = (upper.CL + emmean) / 2,
                group = group),
            position = position_dodge(width = 1)) +
  scale_fill_manual(values = c("dodgerblue1", "magenta1", "chartreuse1")) +
  facet_wrap(. ~ module,
             scales = "free_y") +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5),
        strip.text = element_text(color = "white", face = "bold"),
        strip.background = element_rect(fill = "black"))
ggsave(p,
       filename = paste0(results_dir, "lmer_stats_overview.png"),
       units = "in", dpi = 600,
       height = length(cols) * 0.9,
       width = length(cols) * 1.2)

message("Loading MSigDB gene sets")

m_t2g <- msigdbr(species = "Homo sapiens",
                 category = "C2")
m_t2g <- m_t2g %>%
  filter(gs_subcollection %in% c("CP:BIOCARTA", "CP:KEGG_LEGACY", "CP:REACTOME", "CP:WIKIPATHWAYS", "CP:PID")) %>%
  dplyr::select(c(gs_name, gene_symbol))

go_t2g <- msigdbr(species = "Homo sapiens",
                  category = "C5")
go_t2g <- go_t2g %>%
  dplyr::select(c(gs_name, gene_symbol))

t2g <- rbind(go_t2g, m_t2g)

message("Reading in modules")

modules <- read.csv(paste0(results_dir, "modules.csv"))

background <- modules$gene_name %>% unique()

module_names <- unique(modules$module)
module_names <- module_names[module_names != "grey"]

# Overrepresentation analysis on each module's gene membership
for (j in seq_along(module_names)){

  message(paste0(str_to_title(module_names[j]), " module"))

  genes <- modules %>%
    filter(module == module_names[j]) %>%
    pull(gene_name)

  tryCatch({

    em <- enricher(genes,
                   TERM2GENE = t2g,
                   universe = background)

    write.csv(as.data.frame(em@result),
              file = paste0(results_dir, module_names[j], "_ora.csv"))

    if (nrow(em@result) > 0 && min(em@result$p.adjust) < 0.05){
      p <- dotplot(em,
                   showCategory = 20,
                   x = "FoldEnrichment",
                   color = "p.adjust",
                   size = "GeneRatio")
      ggsave(p,
             filename = paste0(results_dir, module_names[j], "_ora.png"),
             units = "in", dpi = 600,
             height = 10, width = 8)
    }

  }, error = function(e){
    message(paste0("Skipping ", module_names[j], " -- enricher() failed: ",
                   conditionMessage(e)))
  })

}

message("Done")
