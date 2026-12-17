#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09c_misty_fit_ligres
#SBATCH --array=1-47
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 12:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per section (row of data/09_misty/09a_setup/sections.csv); --array must match 09a's printed section count.
# Needs only 09b's saved views; existing 09c fits are untouched. Then rerun jobs/09d_misty_aggregate.sh (skips combos already aggregated) and the combine job.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09c_misty_fit_ligres.R"
