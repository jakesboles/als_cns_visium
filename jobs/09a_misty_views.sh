#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 09a_misty_views
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 64GB
#SBATCH --time 12:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# One job, not an array: view building (radius searches, a sparse weight
# matrix product and one PROGENy mlm per section) is cheap next to 09b's
# random forests. Memory is sized for one section's dense expression
# block (PROGENy footprint + ligand/receptor genes x a few thousand
# spots) plus the tissue-wide detection pass over BPCells. Unmeasured --
# check `seff <jobid>` after the first run.
#
# get_progeny()/import_intercell_network() download from OmniPath. If
# compute nodes can't reach the internet, run the script once on a login
# node (or just those two calls) to fill OmnipathR's cache first.
#
# Prints the number of sections at the end: 09b's --array must match it
# (data/09a_misty_views/sections.csv has one row per array task).

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09a_misty_views.R"
