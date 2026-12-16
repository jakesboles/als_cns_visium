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

# One-off fix, not a SLURM array -- loads the 2 already-pickled models in
# use and re-exports a corrected n_fact<K>_location_factors.csv for each.

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf_export_location_factors.py
