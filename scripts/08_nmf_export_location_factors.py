# Fixes a mislabeled output of 08_nmf.py: n_fact<K>_location_factors.csv, as
# that script writes it, is actually ArchetypalAnalysis's nUMI_factors (not
# bounded [0,1], doesn't sum to 1 per spot), not the true convex
# location_factors weights. Re-exports a corrected CSV for the two
# (combo, n_fact) pairs in use, directly from the already-pickled models'
# mod.samples["post_sample_means"]["location_factors"] -- no retraining.
# Overwrites the same path nmf_downstream_analysis.R reads from.
#
# Needs the cell2location conda env for the unpickle to succeed;
# _ArchetypalAnalysisCompat is duplicated verbatim from 08_nmf.py since
# pickle resolves a class by (module, qualname).

import os
import sys
import pickle
import numpy as np
import pandas as pd
from cell2location.models.downstream import ArchetypalAnalysis as _ArchetypalAnalysis

PROJECT_ROOT = "/projects/b1169/boles/als_cns_visium"
LABEL_SET = "microglia_subtypes"

# (tissue, region, n_fact) choices in use, matching nmf_downstream_analysis.R's TISSUE_CONFIG
TARGETS = [
    ("mcx", "whole", 15),
    ("sc", "whole", 18),
]


class _ArchetypalAnalysisCompat(_ArchetypalAnalysis):
    def __init__(self, *args, init=None, nmf_kwd_args=None, alpha=None, **kwargs):
        super().__init__(*args, **kwargs)

    def plot_cell_type_loadings(self, selected_cell_types=None, **kwargs):
        if selected_cell_types is None:
            selected_cell_types = self.var_names_read

        self.plot_gene_loadings(
            sel_var_names=selected_cell_types,
            var_names=self.var_names_read,
            fact_filt=self.fact_filt,
            loadings_attr="cell_type_fractions",
            gene_fact_name="cell_type_fractions",
            fun_type="dotplot",
            cmap="RdPu",
            figsize=[5 + 0.12 * self.n_fact, 5 + 0.1 * self.n_var],
            **kwargs
        )


def main():
    os.chdir(PROJECT_ROOT)
    data_dir = f"data/08_nmf/{LABEL_SET}/"

    for tissue, region, n_fact in TARGETS:
        combo = f"{tissue}_{region}"
        results_folder = f"results/08_nmf/{LABEL_SET}/{combo}/"
        pkl_path = f"{data_dir}{combo}_n_fact{n_fact}_nmf_res.pkl"

        print(f"INFO: {combo} n_fact={n_fact} -- loading {pkl_path}")
        with open(pkl_path, "rb") as f:
            res_dict = pickle.load(f)
        mod = res_dict[f"n_fact{n_fact}"]["mod"]

        # The real convex weights, not mod.location_factors_df (nUMI_factors)
        loadings = pd.DataFrame(
            mod.samples["post_sample_means"]["location_factors"],
            index=mod.obs_names,
            columns=list(mod.fact_names),
        )

        row_sums = loadings.sum(axis=1)
        bad_rows = ((row_sums - 1).abs() > 1e-3).sum()
        bad_vals = ((loadings < -1e-6) | (loadings > 1 + 1e-6)).to_numpy().sum()
        if bad_rows > 0 or bad_vals > 0:
            sys.exit(
                f"ERROR: {combo} n_fact={n_fact} -- corrected location_factors "
                f"failed the sanity check ({bad_rows} rows don't sum to 1 within "
                f"1e-3, {bad_vals} values outside [0,1]). Do NOT trust this "
                f"output -- something else is still wrong, worth re-checking "
                f"before running nmf_downstream_analysis.R again."
            )

        out_path = f"{results_folder}n_fact{n_fact}_location_factors.csv"
        loadings.to_csv(out_path, index=True)
        print(f"INFO: {combo} n_fact={n_fact} -- wrote corrected {out_path} "
              f"(row sums in [{row_sums.min():.6f}, {row_sums.max():.6f}])")

    print("INFO: Done")


if __name__ == "__main__":
    main()
