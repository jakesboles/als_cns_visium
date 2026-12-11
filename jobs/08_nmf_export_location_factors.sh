#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 08_nmf_export_location_factors
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 16GB
#SBATCH --time 0:30:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# One-off fix, not a SLURM array -- loads exactly 2 already-pickled models
# (mcx_whole n_fact15, sc_whole n_fact18) and re-exports a corrected
# n_fact<K>_location_factors.csv for each directly from
# mod.samples["post_sample_means"]["location_factors"] -- no retraining,
# no GPU. See the script's own header for the bug this fixes
# (n_fact<K>_location_factors.csv, as 08_nmf.py actually wrote it, is
# nUMI_factors, not location_factors -- confirmed against cell2location's
# own source). Cheap enough that this could also just be run interactively
# with the cell2location env active, if that's easier than a batch job for
# a 2-model, seconds-long task -- a batch job is provided anyway, matching
# this repo's "every cluster script gets a jobs/*.sh wrapper" convention.
# 16GB/30min is an unmeasured but generous guess for loading two modest
# pickled model objects.

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf_export_location_factors.py
