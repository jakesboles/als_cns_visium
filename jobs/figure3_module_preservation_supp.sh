#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name figure3_module_preservation_supp
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 250GB
#SBATCH --time 2-00:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# NEW wrapper -- this script previously ran interactively (documented in
# its own header as "Interactive, not a SLURM job... cheap"), which was
# true with a plain lme4::lmer() fit. No longer safe to run interactively
# now that fit_module() also raises emm_options(lmerTest.limit = Inf),
# per explicit user request to match c2l_downstream_analysis.R's/
# wgcna_consensus_analysis.R's modeling approach -- see those scripts'
# own job wrappers for the full rationale, not repeated here. --mem/--time
# copied directly from those scripts' own starting point, not
# independently measured for this script's own (much smaller) module
# count -- check `seff <jobid>` after the first real run and adjust
# (likely downward, given far fewer modules fit here than in either of
# those two scripts, but genuinely unmeasured).
#
# Delete any existing results/wgcna_cross_modality/module_preservation_
# {lmm,joint_tests}.csv before running, if they predate this change --
# this script caches fit results to those files and will silently reuse
# stale pre-lmerTest results otherwise (see this script's own header).

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/figure3_module_preservation_supp.R"
