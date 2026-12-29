#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 10e_misty_shap_summarize
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 32GB
#SBATCH --time 2:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Aggregates one target's 10e section files across donors and draws the plots:
#   sbatch --dependency=afterok:<10e array jobid> jobs/10e_misty_shap_summarize.sh ptdp

if [ -z "$1" ]; then echo "Usage: sbatch jobs/10e_misty_shap_summarize.sh <ptdp|pga>"; exit 1; fi

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/10e_misty_shap.R" "$1" summarize
