# Reshapes 07b's saved per-spot cell-type abundance predictions
# (data/07_c2l/{tissue}_{label_set}_adata_vis_after.h5ad) into one flat
# per-spot CSV per (tissue, label_set) combo. Reads only the specific
# obs/obsm HDF5 groups needed, not a full AnnData, to avoid loading the
# dense per-cell-type expression layers 07b_c2l.py also writes.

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

        # raw abundance at every saved quantile, per cell type
        parts = [quant[q].add_prefix(f"{q}_") for q in QUANTILES]

        # 90% credible interval width per cell type
        ci90_width = (quant["q95"] - quant["q05"]).add_prefix("ci90_width_")
        parts.append(ci90_width)

        # composition (proportion) off q05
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
