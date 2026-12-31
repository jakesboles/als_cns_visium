#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 10e_misty_aggregate_windowed
#SBATCH --array=1-24
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 6:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per tissue x model x region x target x window combo (mcx ptdp + pga, sc ptdp, x 4 models x 2 windows = 24); the first task log prints the real count.
# Submit after the whole 10d array finishes: sbatch --dependency=afterok:<10d array jobid> jobs/10e_misty_aggregate_windowed.sh
# Then: sbatch --dependency=afterok:<10e array jobid> jobs/10e_misty_aggregate_windowed_combine.sh

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/10e_misty_aggregate_windowed.R"
