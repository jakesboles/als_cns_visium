#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics-himem
#SBATCH --job-name 08_nmf
#SBATCH --array=1-42
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 500GB
#SBATCH --time 48:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# --array matches scripts/08_nmf.py's own flattened TASKS list: 2
# combos (mcx whole, sc whole -- one archetype factorization per
# tissue, NOT split by anatomical compartment) x 21 n_fact values (5
# through 25 inclusive, widened from 5-19 per explicit user request),
# combo-major, 2*21 = 42 tasks total. This used to be 6 combos (the 4
# per-compartment combos -- mcx/sc GM, mcx/sc WM -- sat alongside these
# same 2 whole-tissue ones) = 126 tasks; those 4 were DROPPED entirely,
# per explicit user request, specifically to cut the task count once
# the n_fact axis below was also parallelized. No GPU requested:
# ArchetypalAnalysis (py_pcha) is a CPU-only (numpy) algorithm, same as
# 07a/07b (also CPU now, not GPU-trained -- see that pair's own job
# scripts/CLAUDE.md section).
#
# REDESIGNED, per explicit user request, from a 6-task array (one task
# per combo, each one internally looping over n_fact = 5..19
# sequentially, taking days for the larger combos) to this 42-task
# array (one task per (combo, n_fact) pair, each training/evaluating/
# saving exactly one archetype model). --mem/--time dropped accordingly
# at the time of this redesign -- the old 500GB/48:00:00 was sized
# (unmeasured) for up to 15 trained model objects accumulating in one
# process's memory across a sequential sweep (run_colocation()'s own
# res_dict keeps every n_fact's trained `mod` object resident until the
# whole sweep finishes); each task here only ever holds one. Per the
# user, a single n_fact's own training (5 restarts) + stability eval +
# posterior sampling + saving was expected to take roughly an hour or
# two, so --time was first set to 6:00:00 -- this estimate turned out
# to be well off for the high end of n_fact (see below).
#
# --mem/--time BOTH re-raised twice since, based on real runs, not
# further guessing:
# - --mem raised from 64GB to 500GB (and --account/--partition switched
#   to b1042/genomics-himem) after real OOMs on the actual cluster.
# - --time raised from 6:00:00 to 24:00:00, then to 48:00:00, after
#   confirming via `sacct -j <jobid> --format=JobID,Elapsed,NodeList,
#   State` on two real full-array runs that elapsed time climbs
#   steeply and genuinely with n_fact -- ~2h at n_fact=5 up to 10-16h+
#   (and outright TIMEOUT at the 12:05:xx mark under the then-current
#   --time) at the high end of n_fact=20-25, for BOTH combos, on single
#   nodes with no sign of resource contention -- so this is real
#   per-n_fact cost, not an artifact of how the array is parallelized.
#   48:00:00 is a flat, uniform ceiling for every task (per explicit
#   user request, not scaled per n_fact/combo -- the cheap low-n_fact
#   tasks finish in ~2h regardless and simply don't use their full
#   budget; SLURM doesn't charge for unused time within a job's own
#   allocation, it only affects queue scheduling class).
# - Separately (not a --time/--mem issue): several tasks were crashing
#   outright, confirmed from real logs, on a KeyError inside
#   run_colocation()'s own final sp_data.write() call while serializing
#   adata_vis.layers -- see scripts/08_nmf.py's own header for the full
#   diagnosis and fix (dropping .layers before run_colocation() is
#   called, since nothing reads it and it was likely also inflating
#   every task's real wall-clock cost on top of the genuine n_fact
#   scaling above).
#
# Must run after jobs/07b_c2l.sh's matching tissue task has finished
# (reads that step's saved adata_vis_after.h5ad) -- e.g.:
#   id2=$(sbatch --parsable jobs/07b_c2l.sh)
#   sbatch --dependency=afterok:$id2 jobs/08_nmf.sh
# With only 2 combos now, TASKS' combo-major ordering gives a clean
# split: mcx tasks are array indices 1-21, sc tasks are 22-42 -- still
# submitted with --dependency=afterok (not aftercorr) against 07b's
# whole array regardless, since 07b's own array isn't indexed the same
# way (2 tissues x 2 label sets = 4 tasks, not aligned with this job's
# own indexing).
#
# scripts/08_nmf.py's own LABEL_SET constant switched from
# "microglia_subtypes" to "discrete", per explicit user request --
# every output path it writes is namespaced by LABEL_SET specifically
# so this doesn't overwrite the already-completed "microglia_subtypes"
# run (see that script's own header for the full reasoning).

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf.py
