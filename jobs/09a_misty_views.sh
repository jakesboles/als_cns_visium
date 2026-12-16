#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09a_misty_views
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 24:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# One job, not an array: loops over sections. The juxta/paraviews come
# from mistyR's own add_juxtaview()/add_paraview(), which loop over spots
# through furrr; --cpus-per-task sets the script's future plan (one worker
# per CPU). The untruncated Gaussian paraview of the ligand table (every
# spot weighted against every other spot, hundreds of ligand columns) is
# the slowest part. Memory covers one section's dense expression block
# plus the pairwise distance matrix used for the radii. Unmeasured --
# check `seff <jobid>` after the first run; if more workers turn out
# slower, set --cpus-per-task 1.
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
