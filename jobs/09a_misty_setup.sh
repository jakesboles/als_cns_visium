#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09a_misty_setup
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 32GB
#SBATCH --time 2:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Runs 09a_misty_setup.R; prints the section count used for --array in jobs/09b_misty_views.sh and jobs/09c_misty_fit.sh.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09a_misty_setup.R"
