#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 10a_misty_fit
#SBATCH --array=1-47
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 48:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per section (row of data/09_misty/09a_setup/sections.csv, same as 09b/09c). No new 10_ setup/views step -- reads 09a/09b's output directly.
# Submit after the whole 09b array finishes: sbatch --dependency=afterok:<09b array jobid> jobs/10a_misty_fit.sh

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0
module load gsl/2.7.1-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/10a_misty_fit.R"
