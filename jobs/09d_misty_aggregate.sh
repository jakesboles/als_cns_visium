#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 09d_misty_aggregate
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 64GB
#SBATCH --time 12:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Submit after the whole 09c array finishes: sbatch --dependency=afterok:<09c array jobid> jobs/09d_misty_aggregate.sh

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09d_misty_aggregate.R"
