#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name wgcna_scnrnaseq_module_scores
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 16
#SBATCH --mem 220G
#SBATCH --time 6:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Single task, no --array -- this script scores one fixed, externally-
# supplied module table (the scRNAseq sibling repo's own consensus
# WGCNA microglial modules) against every spot in the full Visium
# dataset in one pass; there's no per-target axis to loop over the way
# wgcna_consensus.R's own single-pass design also doesn't need one.
#
# --ntasks-per-node matches enableWGCNAThreads(nThreads = 16) in the
# script, same as jobs/wgcna_consensus.sh.
#
# --mem/--time sized down substantially from jobs/wgcna_consensus.sh's
# own 200G/24:00:00 -- this script does no metacell construction and
# builds no new co-expression network/TOM at all (the module
# definitions are already fixed, read from disk), so its real cost is
# just loading the full Visium object, NormalizeData(), and two scoring
# calls (AddModuleScore_UCell(), SmoothKNN()) -- a small fraction of
# wgcna_consensus.R's own workload. A reasoned-down, NOT measured,
# starting point (no cluster access in this session) -- check
# `seff <jobid>` after the first real run and adjust.
#
# Must run after als_cns_scrnaseq's own wgcna_consensus_cns.R (task 1,
# Microglia) has completed on that project's cluster allocation --
# this script reads that task's saved modules.csv directly by its
# known absolute path (see the script's own header for that path and
# why it isn't configurable here).

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/wgcna_scnrnaseq_module_scores.R"
