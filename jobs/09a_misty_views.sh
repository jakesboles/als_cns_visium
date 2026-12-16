#!/bin/bash
#SBATCH --account b1042
#SBATCH --partition genomics
#SBATCH --job-name 09a_misty_views
#SBATCH --array=1-47
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 8
#SBATCH --mem 64GB
#SBATCH --time 12:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%A_%a.log
#SBATCH --verbose

# One task per section = one row of data/09a0_misty_setup/sections.csv.
# 1-47 assumes 24 mcx + 23 sc CNS sections; 09a0 prints the real count --
# change --array to match. A task past the table's end, or whose views are
# already saved (OVERWRITE <- FALSE in the script), exits cleanly, so
# resubmitting the whole array only rebuilds missing/failed sections. To
# rerun specific tasks: sbatch --array=1,7,30 jobs/09a_misty_views.sh
#
# Submit after 09a0:  sbatch --dependency=afterok:<09a0 jobid> jobs/09a_misty_views.sh
#
# Was one 64GB job looping over every section, which ran out of memory
# after ~23 sections; each task now holds a single section. Per task, the
# largest pieces are that section's dense expression block (PROGENy +
# ligand/receptor genes x its spots), its spot-by-spot distance matrix
# for the vignette's radius formula (~1 GB at 12k spots), and the
# untruncated ligand paraview, whose per-spot loop runs across
# --cpus-per-task furrr workers (forked, so some memory is duplicated per
# worker). 64GB per task is a generous, unmeasured start for the largest
# sections -- check `seff <jobid>_<task>` on a few tasks (especially the
# biggest mcx sections) and lower it, or lower --cpus-per-task if forks
# push memory up. Time is per task now, not for all sections.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/09a_misty_views.R"
