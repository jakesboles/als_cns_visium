#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name mistyr
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 64GB
#SBATCH --time 24:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# First use of mistyR/decoupleR/OmnipathR anywhere in this repo -- none of
# the three is confirmed installed in this cluster's R 4.4.0 library, and
# this job's sizing is a pure guess, not measured: scripts/mistyr.R loops
# over every CNS section sequentially (one run_misty() call per section,
# per tissue), so wall-clock scales with section count in a way no other
# job in this repo does. If this times out or queues badly, the documented
# next step (see scripts/mistyr.R's own header) is splitting the per-
# section loop into a SLURM array plus a small follow-up aggregation
# script, matching 08_nmf.py's own precedent for exactly this situation.
# Check `seff <jobid>` after the first real run and adjust.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/mistyr.R"
