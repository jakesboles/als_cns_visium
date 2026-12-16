#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 08_nmf_model_selection
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 16GB
#SBATCH --time 1:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Not a SLURM array -- reloads 08_nmf.py's already-pickled nmf_res.pkl files
# (42 total) and computes derived summaries, no retraining.
# Must run after jobs/08_nmf.sh's full 42-task array has finished.

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf_model_selection.py
