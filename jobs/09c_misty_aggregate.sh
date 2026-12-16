#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 09c_misty_aggregate
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 64GB
#SBATCH --time 12:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Reads every 09b fit (collect_results() per tissue x model x region, plus
# separate Control and ALS collections for the group contrast). The
# per-section importances of the lr model (receptors x ligands x
# sections) are the largest object -- memory sized for that, unmeasured.
#
# Submit after the whole 09b array finishes:
#   sbatch --dependency=afterok:<09b array jobid> jobs/09c_misty_aggregate.sh

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09c_misty_aggregate.R"
