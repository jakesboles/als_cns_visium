# Targeted fix for a real bug found in 08_nmf.py, confirmed directly against
# cell2location's own source (BayraktarLab/cell2location, cloned/read on
# GitHub): n_fact<K>_location_factors.csv is NOT the per-spot convex
# archetype weights it's named for. 08_nmf.py builds it from
# mod.location_factors_df, and ArchetypalAnalysis.sample2df()'s default
# node_name is "nUMI_factors", not "location_factors" --
#   "location_factors": np.array(S.T)                          (fit())
#   "nUMI_factors":      np.array(S.T) * np.array(XC).sum(0)    (fit())
# i.e. nUMI_factors is location_factors rescaled by a PER-ARCHETYPE
# (per-column) total abundance, not a per-row renormalization -- so its
# values are not bounded [0,1] and don't sum to 1 per spot. This is
# exactly why nmf_downstream_analysis.R's glmmTMB(family = ordbeta())
# fit failed on every single factor with "y values must be 0 <= y <= 1":
# it was reading the wrong quantity.
#
# NOT a 08_nmf.py rewrite (deferred, per explicit user request) -- this
# script instead reads the already-pickled, already-fit models for just
# the two (combo, n_fact) pairs actually in use (mcx_whole K=15,
# sc_whole K=18) and re-exports a corrected CSV directly from
# mod.samples["post_sample_means"]["location_factors"] (the real convex
# weights -- confirmed via ArchetypalAnalysis.fit()'s own assignment
# above). No retraining: the full posterior-samples dict, including this
# key, is still intact inside the pickle. Overwrites the same path
# nmf_downstream_analysis.R already reads from
# (results/08_nmf/<label_set>/<combo>/n_fact<K>_location_factors.csv) --
# a drop-in fix, no R-script changes needed.
#
# mod.obs_names/mod.fact_names, both used below exactly as sample2df()
# itself uses them, are now confirmed real attributes (not an assumption
# carried over from 08_nmf_model_selection.py) -- directly quoted from
# ArchetypalAnalysis.sample2df()'s own source:
#   pd.DataFrame.from_records(self.samples["post_sample_means"][node_name],
#                              index=self.obs_names,
#                              columns=["mean_" + node_name + i for i in self.fact_names])
#
# Sanity check added below (new here, not in 08_nmf.py/08_nmf_model_
# selection.py): after building the corrected matrix, verify every row
# sums to ~1 and every value is in [0,1] before writing, and fail loudly
# if not. PCHA's own archetypal-analysis constraint (confirmed via
# ArchetypalAnalysis's own docstring: sum_r i_sr = 1) should guarantee
# this, but that constraint is enforced inside py_pcha's own
# optimization, not re-validated anywhere in cell2location's wrapper --
# this check exists so a second real data problem, if there is one,
# surfaces here (seconds, no cluster time) rather than inside another
# submitted glmmTMB job.
#
# Needs the cell2location conda env (same as 08_nmf.py/
# 08_nmf_model_selection.py) for the unpickle to succeed --
# _ArchetypalAnalysisCompat is duplicated verbatim from those scripts,
# for the same reason documented in their own headers: pickle resolves
# a class by (module, qualname), and this class was bound to
# __main__._ArchetypalAnalysisCompat when the pickles were written, so
# any standalone script unpickling them must define the identical class
# at its own top level.
#
# NOTE: this session has no cluster/Python access -- written and checked
# by reading cell2location's actual source directly (not guessed), but
# not executed.

import os
import sys
import pickle
import numpy as np
import pandas as pd
from cell2location.models.downstream import ArchetypalAnalysis as _ArchetypalAnalysis

PROJECT_ROOT = "/projects/b1169/boles/als_cns_visium"
LABEL_SET = "microglia_subtypes"

# The two (tissue, region, n_fact) choices actually in use, matching
# nmf_downstream_analysis.R's own TISSUE_CONFIG. Add more rows here if
# the chosen K ever changes or a third combo is added -- nothing else
# in this script is tissue-specific.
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

        # The real convex weights -- NOT mod.location_factors_df, which
        # is nUMI_factors (see header). Built the same way sample2df()
        # itself builds location_factors_df, just pointed at the correct
        # posterior-samples key directly.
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
