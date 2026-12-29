#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 10d_misty_aggregate
#SBATCH --array=1-8
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 6:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per tissue x model x region combo (2 tissues x 4 models x 1 region [GM only] = 8); the first task's log prints the real count.
# Submit after the whole 10c array finishes: sbatch --dependency=afterok:<10c array jobid> jobs/10d_misty_aggregate.sh
# Then: sbatch --dependency=afterok:<10d array jobid> jobs/10d_misty_aggregate_combine.sh

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/10d_misty_aggregate.R"
