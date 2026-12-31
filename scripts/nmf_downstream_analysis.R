# Per-factor donor-level mixed models of NMF spatial-factor loadings by disease group x region, and by pathology status.

suppressMessages({
  library(tidyverse)
  library(glmmTMB)
  library(emmeans)
  library(multcomp)
})

setwd("/projects/b1169/boles/als_cns_visium")

label_type <- "microglia_subtypes"

TISSUE_CONFIG <- list(
  mcx = list(n_fact = 15),
  sc  = list(n_fact = 18)
)

for (tissue in names(TISSUE_CONFIG)) {

  n_fact <- TISSUE_CONFIG[[tissue]]$n_fact
  combo <- paste0(tissue, "_whole")
  results_dir <- paste0("results/08_nmf/", label_type, "/", combo, "/")

  message(paste0("=== ", combo, " (K = ", n_fact, ") ==="))

  # Load + join -------------------------------------------------------------

  meta <- read.csv(paste0(results_dir, "base_spot_metadata.csv"), row.names = 1) %>%
    rownames_to_column("barcode")

  loadings <- read.csv(paste0(results_dir, "n_fact", n_fact, "_location_factors.csv"),
                       row.names = 1, check.names = FALSE) %>%
    rownames_to_column("barcode")

  factor_ids <- setdiff(colnames(loadings), "barcode")

  full <- inner_join(meta, loadings, by = "barcode")
  message(paste0("  ", nrow(full), " of ", nrow(meta), " ", combo,
                 " spots matched to factor loadings"))

  message(paste0("  spots by region: ", paste(names(table(full$region)), table(full$region), sep = "=", collapse = ", ")))
  full <- full %>%
    filter(region %in% c("GM", "WM")) %>%
    mutate(group = factor(group, levels = c("Control", "sALS", "C9orf72")),
           region = factor(region, levels = sort(unique(region))))

  # Group x region, both GM and WM, all 3 groups

  eps <- 1e-4                 # clamp for qlogis(); donor means rarely get near it
  min_region_weight <- 0.001   # a region counts as "present" if its across-donor mean >= this
  
  agg <- full %>%
    group_by(sample, group, region) %>%
    summarize(n_spots = n(),
              across(all_of(factor_ids), mean),
              .groups = "drop")

  fit_gr <- vector("list", length(factor_ids))
  emm_gr <- vector("list", length(factor_ids))
  stats_gr <- vector("list", length(factor_ids))
  jt_gr <- vector("list", length(factor_ids))
  names(fit_gr) <- names(emm_gr) <- names(stats_gr) <- names(jt_gr) <- factor_ids

  for (fid in factor_ids) {
    message(paste0(combo, " group x region: factor ", fid))

    df <- agg %>%
      transmute(sample, group, region, n_spots,
                w = .data[[fid]],
                y = qlogis(pmin(pmax(w, eps), 1 - eps)))
    
    n_clamped <- sum(df$w < eps | df$w > 1 - eps)
    if (n_clamped > 0) message("  ", n_clamped, " donor x region mean(s) clamped at eps")

    present <- df %>%
      group_by(region) %>%
      summarize(m = mean(w), .groups = "drop") %>%
      filter(m >= min_region_weight) %>%
      pull(region) %>%
      as.character()
    
    tryCatch({
      
      if (length(present) == 2) {
        fit <- lmerTest::lmer(y ~ group * region + (1 | sample), data = df)
        spec <- pairwise ~ group | region
      } else if (length(present) == 1) {
        message("  only present in ", present, " -- testing group within ", present)
        df <- df %>% filter(region == present)
        fit <- lm(y ~ group, data = df)   # one row per donor: no random effect left
        spec <- pairwise ~ group
      } else {
        stop("mean weight below min_region_weight in both regions")
      }
      fit_gr[[fid]] <- fit
      
      jt <- joint_tests(fit)
      print(jt)
      
      # back-transform from logit to the weight scale
      rg <- update(ref_grid(fit), tran = "logit")
      emm_gr[[fid]] <- emmeans(rg, spec, type = "response")
      
      jt_gr[[fid]] <- as.data.frame(jt) %>%
        dplyr::rename(term = `model term`) %>%
        mutate(factor = fid, regions_tested = paste(present, collapse = "+"))
      
      stats_gr[[fid]] <- multcomp::cld(emm_gr[[fid]]$emmeans, Letters = letters) %>%
        as.data.frame() %>%
        mutate(.group = str_remove_all(.group, " "), factor = fid)
      
    }, error = function(e) {
      message("  Skipping ", fid, " -- ", conditionMessage(e))
    })
  }

  saveRDS(fit_gr, file = paste0(results_dir, "nmf_glmmtmb_fits.rds"))
  saveRDS(emm_gr, file = paste0(results_dir, "nmf_glmmtmb_emm.rds"))

  stats_gr_df <- list_rbind(compact(stats_gr))
  write.csv(stats_gr_df,
            file = paste0(results_dir, "nmf_glmmtmb_group_comparisons.csv"),
            row.names = F)

  jt_gr_df <- list_rbind(compact(jt_gr)) %>%
    mutate(neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10))
  write.csv(jt_gr_df,
            file = paste0(results_dir, "nmf_glmmtmb_joint_tests_combined.csv"),
            row.names = F)

  # Pathology: pTDP (sALS/C9orf72 only, both tissues), pGA (mcx/C9orf72 only), GM only

  path_keys <- c(paste0("ptdp_", factor_ids),
                 if (tissue == "mcx") paste0("pga_", factor_ids))

  fit_path <- vector("list", length(path_keys))
  emm_path <- vector("list", length(path_keys))
  stats_path <- vector("list", length(path_keys))
  jt_path <- vector("list", length(path_keys))
  names(fit_path) <- names(emm_path) <- names(stats_path) <- names(jt_path) <- path_keys
  
  ptdp_agg <- full %>%
    filter(region == "GM" & group %in% c("sALS", "C9orf72")) %>%
    mutate(group = droplevels(group),
           ptdp = factor(ptdp, 
                         levels = c("False", "True"),
                         labels = c(FALSE, TRUE))) %>%
    group_by(sample, group, ptdp) %>%
    summarize(n_spots = n(), 
              across(all_of(factor_ids), mean), 
              .groups = "drop") %>%
    filter(n_spots >= 10)
  
  for (fid in factor_ids) {
    key <- paste0("ptdp_", fid)
    message(paste0(combo, " ptdp (donor means): factor ", fid))
    
    df <- ptdp_agg %>%
      transmute(sample, group, ptdp,
                w = .data[[fid]],
                y = qlogis(pmin(pmax(w, eps), 1 - eps)))
    
    tryCatch({
      if (nlevels(droplevels(df$ptdp)) < 2) stop("ptdp has < 2 levels after filtering")
      
      fit_path[[key]] <- lmerTest::lmer(y ~ group * ptdp + (1 | sample), data = df)
      
      jt <- joint_tests(fit_path[[key]])
      print(jt)
      
      rg <- update(ref_grid(fit_path[[key]]), tran = "logit")
      emm_path[[key]] <- emmeans(rg, pairwise ~ ptdp | group, type = "response")
      
      jt_path[[key]] <- as.data.frame(jt) %>%
        dplyr::rename(term = `model term`) %>%
        mutate(factor = fid, feature = "ptdp")
      
      stats_path[[key]] <- multcomp::cld(emm_path[[key]]$emmeans, Letters = letters) %>%
        as.data.frame() %>%
        mutate(.group = str_remove_all(.group, " "), factor = fid, feature = "ptdp")
      
    }, error = function(e) {
      message("  Skipping ", fid, " -- ", conditionMessage(e))
    })
  }
  
  # pGA: mcx only, C9orf72 only
  if (tissue == "mcx") {
    
    pga_agg <- full %>%
      filter(region == "GM" & group %in% c("C9orf72")) %>%
      mutate(group = droplevels(group),
             pga = factor(pga, 
                           levels = c("False", "True"),
                           labels = c(FALSE, TRUE))) %>%
      group_by(sample, group, pga) %>%
      summarize(n_spots = n(), 
                across(all_of(factor_ids), mean), 
                .groups = "drop") %>%
      filter(n_spots >= 10)

    for (fid in factor_ids) {
      key <- paste0("pga_", fid)
      message(paste0(combo, " pga (donor means): factor ", fid))
      
      df <- pga_agg %>%
        transmute(sample, group, pga,
                  w = .data[[fid]],
                  y = qlogis(pmin(pmax(w, eps), 1 - eps)))
      
      tryCatch({
        if (nlevels(droplevels(df$pga)) < 2) stop("pga has < 2 levels after filtering")
        
        fit_path[[key]] <- lmerTest::lmer(y ~ pga + (1 | sample), data = df)
        
        jt <- joint_tests(fit_path[[key]])
        print(jt)
        
        rg <- update(ref_grid(fit_path[[key]]), tran = "logit")
        emm_path[[key]] <- emmeans(rg, pairwise ~ pga , type = "response")
        
        jt_path[[key]] <- as.data.frame(jt) %>%
          dplyr::rename(term = `model term`) %>%
          mutate(factor = fid, feature = "pga")
        
        stats_path[[key]] <- multcomp::cld(emm_path[[key]]$emmeans, Letters = letters) %>%
          as.data.frame() %>%
          mutate(.group = str_remove_all(.group, " "), factor = fid, feature = "pga")
        
      }, error = function(e) {
        message("  Skipping ", fid, " -- ", conditionMessage(e))
      })
    }
  }

  saveRDS(fit_path, file = paste0(results_dir, "nmf_glmmtmb_fits_by_pathology.rds"))
  saveRDS(emm_path, file = paste0(results_dir, "nmf_glmmtmb_emm_by_pathology.rds"))

  stats_path_df <- list_rbind(compact(stats_path))
  write.csv(stats_path_df,
            file = paste0(results_dir, "nmf_glmmtmb_group_comparisons_by_pathology.csv"),
            row.names = F)

  jt_path_df <- list_rbind(compact(jt_path)) %>%
    mutate(neg_log10_p = -pf(F.ratio, df1, df2, lower.tail = FALSE, log.p = TRUE) / log(10))
  write.csv(jt_path_df,
            file = paste0(results_dir, "nmf_glmmtmb_joint_tests_combined_by_pathology.csv"),
            row.names = F)
}

message("Done")
