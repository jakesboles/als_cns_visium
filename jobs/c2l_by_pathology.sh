#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name c2l_by_pathology
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 250GB
#SBATCH --time 2-00:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Not an interactive run on purpose -- same reason as
# jobs/c2l_downstream_analysis.sh: this script also raises
# emm_options(lmerTest.limit = Inf) so emmeans actually computes real
# Satterthwaite df2 instead of falling back to asymptotic (df2 = Inf)
# inference above its hard-coded 3000-observation default. --mem
# 250GB / --time 2-00:00:00 are carried over unmeasured from that job
# script's own starting point, not re-derived for this one -- the
# per-cell-type model count and per-model observation count both differ
# somewhat here (Controls are excluded from the pTDP models, and
# everything is GM-only), but there's no measurement yet to size this
# job independently. Check `seff <jobid>` after the first real run and
# adjust.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/c2l_by_pathology.R"
