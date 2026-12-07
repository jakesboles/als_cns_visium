#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 08_nmf_model_selection
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 16GB
#SBATCH --time 1:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Not a SLURM array like 08_nmf.py -- this step only reloads 08_nmf.py's
# already-pickled nmf_res.pkl files (one per (combo, n_fact) task, 42
# total -- 2 whole-tissue combos x 21 n_fact values, see 08_nmf.py's
# own header for why there are only 2 combos now) and computes cheap
# derived summaries (variance explained, restart-to-restart stability,
# pairwise factor redundancy) from their already-fit parameters -- no
# retraining, no GPU. Each pickled model object is modest
# (location_factors/cell_type_factors are small matrices, X_data is the
# same size as the original cell-type-abundance input), so looping over
# all 42 in one process is cheap -- matches jobs/07c_c2l_spot_metadata.sh's
# own "not a SLURM array -- cheap enough" precedent and its 16GB/1h
# sizing, a reasoned-down, NOT measured, starting point (no cluster
# access in this session) -- check `seff <jobid>` after the first real
# run and adjust.
#
# Must run after jobs/08_nmf.sh's full 42-task array has finished
# (reads every {combo}_n_fact{n}_nmf_res.pkl):
#   id2=$(sbatch --parsable jobs/08_nmf.sh)
#   sbatch --dependency=afterok:$id2 jobs/08_nmf_model_selection.sh
#
# scripts/08_nmf_model_selection.py's own LABEL_SET constant must match
# whichever label set jobs/08_nmf.sh was actually run against most
# recently (currently "discrete", switched from "microglia_subtypes" --
# see that script's own header) -- both scripts namespace every output
# path by LABEL_SET, so this one reading the wrong value would just
# find no pickles at all, not silently read stale ones.

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf_model_selection.py
