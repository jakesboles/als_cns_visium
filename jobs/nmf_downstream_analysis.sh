#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name nmf_downstream_analysis
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 150GB
#SBATCH --time 1-00:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Batch job, not interactive, matching every other per-spot mixed-model
# script in this repo (c2l_downstream_analysis.R/c2l_by_pathology.R/
# wgcna_consensus_analysis.R) -- same scale of per-spot data (tens to low
# hundreds of thousands of spots per tissue). No Satterthwaite computation
# here (glmmTMB/ordbeta has no lmerTest-style df escalation to control),
# so this job is sized down from those scripts' 250GB/2-day starting
# point -- still an unmeasured guess, not a measured one. Check
# `seff <jobid>` after the first real run and adjust.
#
# Requires glmmTMB (with ordbeta() support -- added in a relatively
# recent glmmTMB release) to be installed against this module's R 4.4.0
# library. Not confirmed present -- this session has no cluster access to
# check the actual library path.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/nmf_downstream_analysis.R"
