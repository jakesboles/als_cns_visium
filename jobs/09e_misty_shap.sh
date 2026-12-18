#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09e_misty_shap
#SBATCH --array=1-47
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 32GB
#SBATCH --time 12:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per section (row of data/09_misty/09a_setup/sections.csv). The target is the first argument:
#   sbatch jobs/09e_misty_shap.sh Microglia4
# Then: sbatch --dependency=afterok:<this array jobid> jobs/09e_misty_shap_summarize.sh Microglia4

if [ -z "$1" ]; then echo "Usage: sbatch jobs/09e_misty_shap.sh <target>"; exit 1; fi

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09e_misty_shap.R" "$1"
