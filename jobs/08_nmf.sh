#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 08_nmf
#SBATCH --array=1-126
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 64GB
#SBATCH --time 6:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# --array matches scripts/08_nmf.py's own flattened TASKS list: 6
# (tissue, region) combos -- mcx/sc GM, mcx/sc WM, plus two whole-tissue
# combos (GM+WM pooled, not split), added per explicit user request --
# x 21 n_fact values (5 through 25 inclusive, widened from 5-19 per
# explicit user request), combo-major, 6*21 = 126 tasks total. No GPU
# requested: ArchetypalAnalysis (py_pcha) is a CPU-only (numpy)
# algorithm, same as 07a/07b (also CPU now, not GPU-trained -- see that
# pair's own job scripts/CLAUDE.md section).
#
# REDESIGNED, per explicit user request, from a 6-task array (one task
# per combo, each one internally looping over n_fact = 5..19
# sequentially, taking days for the larger combos) to this 126-task
# array (one task per (combo, n_fact) pair, each training/evaluating/
# saving exactly one archetype model). --mem/--time dropped accordingly
# -- the old 500GB/48:00:00 was sized (unmeasured) for up to 15 trained
# model objects accumulating in one process's memory across a
# sequential sweep (run_colocation()'s own res_dict keeps every
# n_fact's trained `mod` object resident until the whole sweep
# finishes); each task here only ever holds one. Per the user, a single
# n_fact's own training (5 restarts) + stability eval + posterior
# sampling + saving should take roughly an hour or two, so --time
# 6:00:00 leaves real margin over that estimate. Both numbers are a
# reasoned-down, NOT measured, starting point -- check `seff <jobid>`
# after the first real run of this array and adjust (mem in particular
# is a guess with no prior single-n_fact measurement to anchor it).
#
# Must run after jobs/07b_c2l.sh's matching tissue task has finished
# (reads that step's saved adata_vis_after.h5ad) -- e.g.:
#   id2=$(sbatch --parsable jobs/07b_c2l.sh)
#   sbatch --dependency=afterok:$id2 jobs/08_nmf.sh
# (afterok here, not aftercorr: with TASKS built combo-major (21
# contiguous n_fact tasks per combo, in COMBOS order -- mcx GM, mcx WM,
# sc GM, sc WM, mcx whole, sc whole), mcx tasks are array indices 1-42
# and 85-105, and sc tasks are 43-84 and 106-126 -- not a clean 1:1
# index match, so wait on the whole 07b array instead of trying to line
# up individual indices.)

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf.py
