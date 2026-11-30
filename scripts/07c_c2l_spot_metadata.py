# Pulls C2L's per-spot cell-type abundance predictions out of 07b's saved
# Visium-mapped objects (data/07_c2l/{tissue}_{label_set}_adata_vis_after.h5ad)
# and reshapes them into one flat per-spot CSV per (tissue, label_set) combo
# -- 4 tables total, written into that combo's existing
# results/07_c2l/{combo}/ subfolder (the same one 07a/07b already write
# their own diagnostic plots/CSVs into), meant to be read in R and joined
# onto a Seurat object's @meta.data by barcode (see the join-key note
# below). Separate tables per tissue, not one combined mcx+sc table, since
# that's the shape that matches this repo's existing per-combo results
# layout and the per-combo level C2L itself actually operates at (07a/07b
# never produce a cross-tissue object -- see CLAUDE.md's own cross-tissue
# discussion). Pure read/reshape of already-saved 07b output -- does not
# touch or rerun 07a/07b.
#
# Deliberately does NOT bake in an "enriched for cell type X" threshold call
# anywhere -- per explicit user request, the point is to hand over the raw
# quantile data so enrichment can be defined (and changed) however's useful
# while actually making figures in R, rather than being locked into one
# fixed cutoff decided here.
#
# Quantiles pulled: q0001/q05/q50/q95 -- confirmed directly against
# 07b_c2l.py's own export_posterior() call (`add_to_obsm=["q05", "q50",
# "q95", "q0001"], use_quantiles=True`), not the cell2location default
# (["means", "stds", "q05", "q95"]). use_quantiles=True drops "means"/"stds"
# entirely (confirmed against cell2location's own _cell2location_model.py:
# export_posterior() filters add_to_obsm down to quantile-only entries and
# never computes mean/sd when use_quantiles=True), so there is no posterior
# mean/stdev anywhere in 07b's saved output -- uncertainty here is the
# q05-q95 90% credible interval width, not a standard deviation.
#
# Per-cell-type columns written, for every quantile q in {q0001, q05, q50,
# q95}: `{q}_<cell_type>` (raw estimated abundance). Plus, derived from q05
# only (cell2location's own recommended point estimate for downstream use):
# `ci90_width_<cell_type>` (q95 - q05), `prop_q05_<cell_type>` (composition
# as a fraction of that spot's total estimated cells), `total_estimated_
# cells_q05`, `dominant_cell_type_q05`/`dominant_cell_type_prop_q05`
# (argmax of prop_q05), `composition_shannon_entropy_q05`. None of these
# derived columns are threshold/enrichment calls -- they're descriptive
# summaries of the same q05 numbers, kept separate from the raw per-quantile
# columns so either can be ignored independently.
#
# Each obsm/{q}_cell_abundance_w_sf table's own columns are NOT bare cell
# type names -- confirmed against cell2location's own sample2df_obs()
# (models/base/_pyro_mixin.py): it names them
# f"{summary_name}cell_abundance_w_sf_{celltype}", e.g.
# "q05cell_abundance_w_sf_Microglia2". That prefix is stripped right after
# reading each table (below), before this script's own `{q}_`/`prop_q05_`
# prefixes go on -- otherwise columns come out doubled, e.g.
# "q05_q05cell_abundance_w_sf_Microglia2" (a real naming bug caught after
# an actual run produced exactly that column name).
#
# Join key: barcodes (adata.obs_names) trace back unchanged through
# 07a/07b <- 06b <- 06a's `write.csv(obj@meta.data, ..., row.names = T)`
# (confirmed in 06a_c2l_object_prep.R) <- 06b's `pd.read_csv(...,
# index_col=0)` (confirmed in 06b_c2l_object_prep.py), so the leading-
# underscore barcode quirk documented in CLAUDE.md is preserved as-is, not
# stripped or re-added anywhere in 06-07. Spot-check a handful of rownames
# against the Seurat object's @meta.data before trusting the join, same
# caution as any other cross-script barcode join in this repo.
#
# Loops over all 4 (tissue, label_set) combos itself in one process --
# this step is cheap (reshaping already-saved obsm matrices, no model
# fitting), so unlike 07a/07b it is not a SLURM array job.
#
# Does NOT load the saved .h5ad as a full AnnData (originally did, via
# sc.read_h5ad() -- that OOM'd at 250GB on the cluster). Root cause,
# confirmed directly against the installed anndata==0.10.8 source
# (_io/h5ad.py): sc.read_h5ad()/ad.read_h5ad() load every top-level
# slot into memory, and 07b_c2l.py writes one DENSE (n_spots x n_genes)
# layer PER CELL TYPE (`for i, n in enumerate(mod.factor_names_):
# adata_vis.layers[n] = expected_dict['mu'][i]`) -- with
# microglia_subtypes' many fine-grained labels, that's dozens of full
# gene-expression-sized dense matrices, none of which this script ever
# uses (it only ever touched .obsm and .obs_names). backed='r' does NOT
# avoid this either -- confirmed against the same source: read_h5ad's
# own backed path (read_h5ad_backed()) only defers X; its own
# `attributes = ["obsm", "varm", "obsp", "varp", "uns", "layers"]` list
# is read eagerly via read_elem() regardless of backed mode, so .layers
# still loads fully either way.
#
# Fixed by reading only the specific HDF5 groups actually needed --
# `obs` (for barcodes) and each `obsm/{q}_cell_abundance_w_sf` table --
# via anndata.experimental.read_elem() on the individual h5py group,
# never constructing an AnnData object at all. This is anndata's own
# supported partial-read mechanism (its own backed-mode docstring
# points at exactly this technique), and it skips /X and /layers
# entirely rather than merely deferring them.

import os

import anndata as ad
import h5py
import numpy as np
import pandas as pd

os.chdir("/projects/b1169/boles/als_cns_visium")

input_dir = "data/07_c2l/"
results_dir = "results/07_c2l/"

TISSUES = ["mcx", "sc"]
LABEL_SETS = ["discrete", "microglia_subtypes"]
QUANTILES = ["q0001", "q05", "q50", "q95"]

for tissue in TISSUES:
    for label_set in LABEL_SETS:
        combo = f"{tissue}_{label_set}"
        print(f"### {combo} ###")

        with h5py.File(f"{input_dir}{combo}_adata_vis_after.h5ad", "r") as f:
            obs_names = ad.experimental.read_elem(f["obs"]).index
            quant = {}
            for q in QUANTILES:
                df_q = ad.experimental.read_elem(f[f"obsm/{q}_cell_abundance_w_sf"])
                df_q.columns = df_q.columns.str.removeprefix(f"{q}cell_abundance_w_sf_")
                df_q.index = obs_names
                quant[q] = df_q

        # raw abundance at every saved quantile, per cell type -- the inputs
        # needed to define "enriched" any way desired downstream
        parts = [quant[q].add_prefix(f"{q}_") for q in QUANTILES]

        # 90% credible interval width per cell type -- uncertainty on each call
        ci90_width = (quant["q95"] - quant["q05"]).add_prefix("ci90_width_")
        parts.append(ci90_width)

        # composition (proportion) off q05 -- not an enrichment call, just a
        # normalized version of the same q05 numbers so spots with different
        # total capture are comparable
        total_cells_q05 = quant["q05"].sum(axis=1)
        prop_q05 = quant["q05"].div(total_cells_q05, axis=0).fillna(0)
        parts.append(prop_q05.add_prefix("prop_q05_"))

        spot_meta = pd.concat(parts, axis=1)
        spot_meta["total_estimated_cells_q05"] = total_cells_q05
        spot_meta["dominant_cell_type_q05"] = prop_q05.idxmax(axis=1)
        spot_meta["dominant_cell_type_prop_q05"] = prop_q05.max(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            spot_meta["composition_shannon_entropy_q05"] = -(
                prop_q05 * np.log(prop_q05.where(prop_q05 > 0))
            ).sum(axis=1)

        combo_results_dir = f"{results_dir}{combo}/"
        os.makedirs(combo_results_dir, exist_ok=True)
        out_path = f"{combo_results_dir}c2l_spot_metadata.csv"
        spot_meta.to_csv(out_path)
        print(f"  wrote {out_path} ({spot_meta.shape[0]} spots, {spot_meta.shape[1]} columns)")
