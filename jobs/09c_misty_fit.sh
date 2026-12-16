#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09c_misty_fit
#SBATCH --array=1-47
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 48:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per section = one row of data/09_misty/09a_setup/sections.csv.
# 1-47 assumes 24 mcx + 23 sc CNS sections; 09a prints the real count at
# the end -- change --array to match. A task index past the table's end
# exits cleanly, so an over-long array wastes nothing.
#
# Submit after the whole 09b array finishes:
#   sbatch --dependency=afterok:<09b array jobid> jobs/09c_misty_fit.sh
# A task whose section has no saved views exits with status 1 (shows as
# FAILED), so it can be resubmitted once 09b is fixed for that section.
#
# Each task fits 5 models x 3 target domains (all, GM, WM). The lr model
# (one random forest per receptor, hundreds of receptors) dominates the
# runtime. --cpus-per-task feeds the script's furrr plan (one worker per
# CPU, parallel over targets). Sizing is unmeasured -- check
# `seff <jobid>_<task>` on a few tasks after the first run. If extra
# workers turn out slower (as torch threads did for 07a), set
# --cpus-per-task 1.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09c_misty_fit.R"
