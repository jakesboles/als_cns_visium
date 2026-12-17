#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name wgcna_consensus_analysis
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 220GB
#SBATCH --time 2-00:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/wgcna_consensus_analysis.R"
