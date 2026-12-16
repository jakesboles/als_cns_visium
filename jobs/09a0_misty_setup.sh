#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09a0_misty_setup
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 32GB
#SBATCH --time 2:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# One small job: the tissue-level decisions shared by every 09a array task
# (PROGENy network, ligand/receptor lists, composition columns, section
# list). The heaviest step is the ligand/receptor detection pass over each
# tissue's spots, streamed from BPCells, plus reading 07c's C2L table.
# Unmeasured -- check `seff <jobid>`.
#
# The only step in 09a that downloads from OmniPath. If compute nodes
# can't reach the internet, run it on a login node, or run just
# get_progeny()/import_intercell_network() there first to fill
# OmnipathR's cache.
#
# Prints the number of sections at the end: --array in jobs/09a_misty_views.sh
# and jobs/09b_misty_fit.sh must match it.
#
# Account/partition match jobs/09a_misty_views.sh (b1042/genomics, switched
# there directly by the user).

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09a0_misty_setup.R"
