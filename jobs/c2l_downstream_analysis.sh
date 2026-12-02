#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name c2l_downstream_analysis
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 250GB
#SBATCH --time 2-00:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Not an interactive run on purpose -- the script itself raises
# emm_options(lmerTest.limit = Inf) so emmeans actually computes real
# Satterthwaite df2 (see that option's own header comment in the script
# for why it defaults off: emmeans silently falls back to asymptotic
# inference above 3000 observations per model, which every fit here
# trips with thousands of spots). Satterthwaite's cost scales with N,
# and per the user, running this with the limit raised in an
# interactive session already scaled prohibitively -- hence a batch job
# instead. --mem 250GB / --time 2-00:00:00 are starting points the user
# asked for, not measured numbers -- check `seff <jobid>` after the
# first real run and adjust (likely downward on mem, possibly way up or
# down on time -- genuinely unmeasured at this N).

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/c2l_downstream_analysis.R"
