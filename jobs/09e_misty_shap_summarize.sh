#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09e_misty_shap_summarize
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 32GB
#SBATCH --time 2:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Aggregates one target's 09e section files across donors and draws the plots:
#   sbatch --dependency=afterok:<09e array jobid> jobs/09e_misty_shap_summarize.sh Microglia4

if [ -z "$1" ]; then echo "Usage: sbatch jobs/09e_misty_shap_summarize.sh <target>"; exit 1; fi

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09e_misty_shap.R" "$1" summarize
