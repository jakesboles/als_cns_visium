#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 07c_c2l_spot_metadata
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 16GB
#SBATCH --time 1:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Not a SLURM array like 07a/07b/08 -- this step only reshapes 07b's
# already-saved obsm matrices into flat CSVs (no model fitting), so it
# loops over both tissues and both label sets itself in one process.
#
# --mem dropped from 250GB (still OOM'd) back down to 16GB: the OOM
# traced to scripts/07c_c2l_spot_metadata.py loading the full saved
# AnnData via sc.read_h5ad(), which pulled in every dense per-cell-type
# expected-expression layer 07b_c2l.py writes -- this script never
# touches those. Script rewritten to read only the specific obs/obsm
# HDF5 groups it needs (see that script's own header), so actual memory
# use should now be a small multiple of 4 tables' worth of per-spot x
# per-cell-type floats, nowhere near the old footprint. 16GB is a
# reasoned-down starting point, not a measured one (no cluster access
# in this session) -- check `seff <jobid>` after the first real run and
# adjust (likely downward), same as this repo's other resource-sizing
# caveats.
#
# Must run after jobs/07b_c2l.sh's array has finished for all 4 combos
# (reads every {tissue}_{label_set}_adata_vis_after.h5ad):
#   id2=$(sbatch --parsable jobs/07b_c2l.sh)
#   sbatch --dependency=afterok:$id2 jobs/07c_c2l_spot_metadata.sh

module purge
module load python-miniconda3/4.10.3
module load mamba/23.1.0

source activate "/projects/b1169/boles/als_cns_visium/envs/cell2location"

python3 /projects/b1169/boles/als_cns_visium/scripts/07c_c2l_spot_metadata.py
