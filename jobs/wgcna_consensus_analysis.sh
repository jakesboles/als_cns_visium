#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name wgcna_consensus_analysis
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 220GB
#SBATCH --time 2-00:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# NEW wrapper -- this script previously ran interactively (no jobs/*.sh
# existed for it), which was fine with a plain lme4::lmer() fit (no
# Satterthwaite computation). No longer safe to run interactively now
# that the script raises emm_options(lmerTest.limit = Inf), per explicit
# user request to match c2l_downstream_analysis.R's own modeling
# approach -- see that script's own jobs/c2l_downstream_analysis.sh for
# the full rationale, not repeated here: emmeans silently falls back to
# asymptotic inference above 3000 observations per model, which every
# per-module fit here trips with thousands of spots, and Satterthwaite's
# cost scales with N. --mem/--time copied directly from
# jobs/c2l_downstream_analysis.sh's own starting point, not independently
# measured for this script's own (different) module count/formula --
# check `seff <jobid>` after the first real run and adjust.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/wgcna_consensus_analysis.R"
