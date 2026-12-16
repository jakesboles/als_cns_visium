#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name nmf_gene_corr
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --mem 64GB
#SBATCH --time 4:00:00
#SBATCH --output /gpfs/projects/b1169/boles/als_cns_visium/logs/%x_%j.log
#SBATCH --verbose

# Sizing is a reasoned-down, unmeasured starting point, not tested on the
# cluster: this loads one tissue's worth of the whole-dataset BPCells
# normalized expression matrix at a time (every GM/WM spot in that
# tissue, not one section), then coerces a gene-filtered subset of it to
# a dgCMatrix for the correlation step -- the dgCMatrix stays sparse
# throughout (sparse_cor() never densifies it), so peak memory should
# track the filtered sparse matrix's nnz, not genes x spots dense, but
# that hasn't been measured against the real matrix. Check `seff <jobid>`
# after the first real run and adjust.
#
# FACTOR_CONTRASTS in scripts/nmf_gene_corr.R ships with CHANGE_ME
# placeholders -- fill in the real factor id(s) before submitting, or
# this job will only produce each tissue's gene_factor_corr.csv and skip
# the Microglia4-vs-myeloid contrast entirely (with a message explaining
# why, not a failure).

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript "/gpfs/projects/b1169/boles/als_cns_visium/scripts/nmf_gene_corr.R"
