#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics-himem
#SBATCH --job-name 08_nmf
#SBATCH --array=1-42
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 500GB
#SBATCH --time 48:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per (combo, n_fact) pair: 2 combos x 21 n_fact values (5-25) = 42 tasks.
# Must run after jobs/07b_c2l.sh's matching tissue task has finished.

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/08_nmf.py
