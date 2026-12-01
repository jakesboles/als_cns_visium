suppressMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(multcomp)
})

# Fit with lmerTest::lmer() (below), not plain lme4::lmer() -- with
# thousands of spots, emmeans::joint_tests() had no Satterthwaite/
# Kenward-Roger df to draw on from a plain lme4 fit, so it fell back to
# asymptotic (Wald) inference: df2 = Inf for every term, on every cell.
# Partial eta-squared ((df1*F)/(df1*F+df2)) is mathematically guaranteed
# to collapse to 0 whenever df2 = Inf, regardless of the true effect --
# an earlier version of this analysis computed exactly that (uninformative
# zeros everywhere), and the raw F/Chisq that emmeans substitutes in the
# Inf-df2 case isn't usable as an effect size either, since it scales
# directly with spot count rather than effect magnitude. lmerTest::lmer()
# attaches a real Satterthwaite df approximation to the fit, which
# emmeans picks up automatically, giving joint_tests() genuine finite df2
# and making the eta-squared conversion below meaningful. Note: this
# makes this script's df method inconsistent with
# wgcna_consensus_analysis.R, which still fits with plain lme4::lmer() --
# that script's module scores aren't bottlenecked on this same issue
# (not revisited here; flag if parity ever matters).

setwd("/projects/b1169/boles/als_cns_visium")

results_root <- "results/07_c2l"
results_out <- paste0(results_root, "/analysis/")
dir.create(results_out, 
           showWarnings = F,
           recursive = T)

label_type <- "discrete" # change if wanting to use microglia subtypes
tissues <- c("mcx", "sc")

# Load C2L metadata -------------------------------------------------------

mcx_c2l <- read.csv(paste0(results_root, "/mcx_", label_type, "/c2l_spot_metadata.csv"),
                    row.names = 1)

sc_c2l <- read.csv(paste0(results_root, "/sc_", label_type, "/c2l_spot_metadata.csv"),
                   row.names = 1)

# prune unwanted columns

mcx_c2l <- mcx_c2l %>%
  dplyr::select(-matches("q0001|q95|q50"))

sc_c2l <- sc_c2l %>%
  dplyr::select(-matches("q0001|q95|q50"))

# Wrap in metadata from Seurat objects for modeling -----------------------

mcx_meta <- read.csv("data/06_c2l_object_prep/mcx_spatial_cell_metadata.csv",
                 row.names = 1)

# Joined explicitly by barcode rather than cbind()'d positionally -- the
# two tables are independently read CSVs from different pipeline stages,
# and nothing guarantees their row order stays identical if an earlier
# step ever starts filtering/reordering spots. inner_join() also means a
# barcode present in only one table is dropped rather than silently
# shifting every row after it.
mcx_meta <- mcx_meta %>% rownames_to_column("barcode")
mcx_c2l_joined <- mcx_c2l %>% rownames_to_column("barcode")
mcx_full <- inner_join(mcx_meta, mcx_c2l_joined, by = "barcode")
message(paste0(nrow(mcx_full), " of ", nrow(mcx_meta), " mcx spots matched to C2L predictions"))

sc_meta <- read.csv("data/06_c2l_object_prep/sc_spatial_cell_metadata.csv",
                    row.names = 1)

sc_meta <- sc_meta %>% rownames_to_column("barcode")
sc_c2l_joined <- sc_c2l %>% rownames_to_column("barcode")
sc_full <- inner_join(sc_meta, sc_c2l_joined, by = "barcode")
message(paste0(nrow(sc_full), " of ", nrow(sc_meta), " sc spots matched to C2L predictions"))

# Identify joint and separate cells for modeling strategy -----------------

mcx_cells <- colnames(mcx_c2l)[str_starts(colnames(mcx_c2l), "q05")] %>% 
  str_remove_all("q05_")

sc_cells <- colnames(sc_c2l)[str_starts(colnames(sc_c2l), "q05")] %>%
  str_remove_all("q05_")

shared_cells <- intersect(mcx_cells, sc_cells)
mcx_unique_cells <- setdiff(mcx_cells, sc_cells)
sc_unique_cells <- setdiff(sc_cells, mcx_cells)


# LM on shared cells ------------------------------------------------------

n_tests <- length(c(shared_cells, mcx_unique_cells, sc_unique_cells))

fit <- vector("list", n_tests)
emm <- vector("list", n_tests)
stats <- vector("list", n_tests)
joint_tests_list <- vector("list", n_tests)
names(fit) <- names(emm) <- names(stats) <- names(joint_tests_list) <- c(shared_cells, mcx_unique_cells, sc_unique_cells)

for (i in seq_along(shared_cells)){
  message(shared_cells[i])
  
  cols <- c("code", "group", "sample", "tissue", "region", "total_estimated_cells_q05", paste0("q05_", shared_cells[i]))

  mcx_tab <- mcx_full %>% 
    dplyr::select(all_of(cols))
  
  sc_tab <- sc_full %>% 
    dplyr::select(all_of(cols))
  
  tab <- rbind(mcx_tab,
               sc_tab) %>% 
    filter(region %in% c("WM", "GM")) %>%
    mutate(compartment = paste0(tissue, "_", region),
           compartment = factor(compartment, levels = sort(unique(compartment))),
           group = factor(group, levels = c("Control", "sALS", "C9orf72")))
  
  formula <- as.formula(paste0("log1p(q05_", shared_cells[i], ") ~ group * compartment + log1p(total_estimated_cells_q05) + (1 | sample/code)"))
  
  # One module failing to converge (or erroring outright, e.g. a module
  # with near-constant scores in some compartment) shouldn't kill every
  # other module's fit.
  tryCatch({
    
    fit[[i]] <- lmerTest::lmer(formula,
                           data = tab)
    
    suppressMessages({
      jt <- joint_tests(fit[[i]])
      print(jt)

      emm[[i]] <- emmeans(fit[[i]], pairwise ~ group | compartment)
    })

    jt_df <- as.data.frame(jt)

    # write.csv(jt_df,
    #           file = paste0(results_out, shared_cells[i], "_lmer_joint_tests.csv"),
    #           row.names = F)

    joint_tests_list[[i]] <- jt_df %>%
      mutate(cell = shared_cells[i])

    stats[[i]] <- multcomp::cld(emm[[i]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = shared_cells[i])

  }, error = function(e){
    message(paste0("Skipping ", shared_cells[i], " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

# LM on MCX unique cells --------------------------------------------------

for (i in seq_along(mcx_unique_cells)){
  message(mcx_unique_cells[i])
  
  j <- i + length(shared_cells)
  
  cols <- c("code", "group", "sample", "tissue", "region", "total_estimated_cells_q05", paste0("q05_", mcx_unique_cells[i]))
  
  tab <- mcx_full %>% 
    dplyr::select(all_of(cols))
  
  tab <- tab %>% 
    filter(region %in% c("WM", "GM")) %>%
    mutate(compartment = paste0(tissue, "_", region),
           compartment = factor(compartment, levels = sort(unique(compartment))),
           group = factor(group, levels = c("Control", "sALS", "C9orf72")))
  
  formula <- as.formula(paste0("log1p(q05_", mcx_unique_cells[i], ") ~ group * compartment + log1p(total_estimated_cells_q05) + (1 | sample)"))
  
  # One module failing to converge (or erroring outright, e.g. a module
  # with near-constant scores in some compartment) shouldn't kill every
  # other module's fit.
  tryCatch({
    
    fit[[j]] <- lmerTest::lmer(formula,
                           data = tab)
    
    suppressMessages({
      jt <- joint_tests(fit[[j]])
      print(jt)

      emm[[j]] <- emmeans(fit[[j]], pairwise ~ group | compartment)
    })

    jt_df <- as.data.frame(jt)

    # write.csv(jt_df,
    #           file = paste0(results_out, mcx_unique_cells[i], "_lmer_joint_tests.csv"),
    #           row.names = F)

    joint_tests_list[[j]] <- jt_df %>%
      mutate(cell = mcx_unique_cells[i])

    stats[[j]] <- multcomp::cld(emm[[j]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = mcx_unique_cells[i])

  }, error = function(e){
    message(paste0("Skipping ", mcx_unique_cells[i], " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

# LM on SC unique cells ---------------------------------------------------

for (i in seq_along(sc_unique_cells)){
  message(sc_unique_cells[i])
  
  j <- i + length(shared_cells) + length(mcx_unique_cells)
  
  cols <- c("code", "group", "sample", "tissue", "region", "total_estimated_cells_q05", paste0("q05_", sc_unique_cells[i]))
  
  tab <- sc_full %>% 
    dplyr::select(all_of(cols))
  
  tab <- tab %>% 
    filter(region %in% c("WM", "GM")) %>%
    mutate(compartment = paste0(tissue, "_", region),
           compartment = factor(compartment, levels = sort(unique(compartment))),
           group = factor(group, levels = c("Control", "sALS", "C9orf72")))
  
  formula <- as.formula(paste0("log1p(q05_", sc_unique_cells[i], ") ~ group * compartment + log1p(total_estimated_cells_q05) + (1 | sample)"))

  # One module failing to converge (or erroring outright, e.g. a module
  # with near-constant scores in some compartment) shouldn't kill every
  # other module's fit.
  tryCatch({

    fit[[j]] <- lmerTest::lmer(formula,
                           data = tab)

    suppressMessages({
      jt <- joint_tests(fit[[j]])
      print(jt)

      emm[[j]] <- emmeans(fit[[j]], pairwise ~ group | compartment)
    })

    jt_df <- as.data.frame(jt)

    # write.csv(jt_df,
    #           file = paste0(results_out, sc_unique_cells[i], "_lmer_joint_tests.csv"),
    #           row.names = F)

    joint_tests_list[[j]] <- jt_df %>%
      mutate(cell = sc_unique_cells[i])

    stats[[j]] <- multcomp::cld(emm[[j]], Letters = letters) %>%
      mutate(.group = str_remove_all(.group, " ")) %>%
      mutate(cell = sc_unique_cells[i])

  }, error = function(e){
    message(paste0("Skipping ", sc_unique_cells[i], " -- lmer/emmeans failed: ",
                   conditionMessage(e)))
  })
}

saveRDS(fit,
        file = paste0(results_out, "lmer_fits.rds"))
saveRDS(emm,
        file = paste0(results_out, "lmer_emm.rds"))

stats_df <- list_rbind(compact(stats))

write.csv(stats_df,
          file = paste0(results_out, "lmer_group_comparisons.csv"),
          row.names = F)

# eta_sq_partial is only meaningful because fit[[]] now comes from
# lmerTest::lmer() (see header note) -- df2 is a real Satterthwaite
# approximation here, not Inf, so (df1*F)/(df1*F+df2) reflects actual
# effect magnitude rather than mathematically collapsing to 0. p_adj is
# BH-corrected PER model term (across cells), not pooled across every
# term -- group/compartment/group:compartment/the covariate are
# different hypotheses, so correcting them together would be too
# conservative.
#
# neg_log10_p: with thousands of spots, joint_tests()'s own p.value can
# genuinely underflow to exactly 0 in double precision for a large
# enough F-statistic -- a real floating-point floor in the F-distribution
# tail-probability calculation itself, not a write.csv/display rounding
# issue (format() at the default 7 significant figures would still show
# a correctly-scaled tiny number in scientific notation; it's pf()'s own
# linear-scale result that's already exactly 0.0 by the time it gets
# here). Computed directly from the already-saved F.ratio/df1/df2 via
# pf(..., log.p = TRUE), which returns a finite ln(p) via a numerically
# stable path that doesn't underflow the same way -- then converted to
# -log10(p) (positive, larger = more significant, the standard genomics-
# style scale). Does NOT fix p_adj the same way (p_adj inherits p.value's
# 0s via a direct BH formula on the linear scale) -- ask if that's wanted
# too; it'd need p.adjust()'s own algorithm reimplemented in log-space,
# not just a one-line conversion like this one.
joint_tests_df <- list_rbind(compact(joint_tests_list)) %>%
  dplyr::rename("term" = "model term") %>%
  mutate(eta_sq_partial = (df1 * F.ratio) / (df1 * F.ratio + df2),
         neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10)) %>%
  group_by(term) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  mutate(sig = case_when(
           p.value < 0.001 ~ "***",
           p.value < 0.01  ~ "**",
           p.value < 0.05  ~ "*",
           TRUE ~ ""
         ),
         sig_adj = case_when(
           p_adj < 0.001 ~ "***",
           p_adj < 0.01  ~ "**",
           p_adj < 0.05  ~ "*",
           TRUE ~ ""
         ))

write.csv(joint_tests_df,
          file = paste0(results_out, "lmer_joint_tests_combined.csv"),
          row.names = F)
