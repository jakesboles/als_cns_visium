# Follow-up to 08_nmf.py: summarizes three diagnostics across the
# n_fact=5-25 sweep for each of the 2 (tissue, region) combos (mcx
# whole, sc whole -- 08_nmf.py no longer runs per-compartment combos at
# all, see that script's own header for why), so a "best" n_fact --
# highest variance explained, without near-duplicate ("redundant")
# archetypes, while still training stably across restarts -- can be
# chosen by inspection rather than baked into an automated cutoff here.
# Per explicit user request, and matching this repo's established
# "give the raw numbers, don't bake in a threshold" philosophy (see
# 07c_c2l_spot_metadata.py's own enrichment-threshold decision) -- this
# writes one combined metrics table plus one elbow-style comparison
# plot per combo, and stops there; no automated single-n_fact pick.
#
# Reads each (combo, n_fact) task's already-pickled
# data/08_nmf/{LABEL_SET}/{combo}_n_fact{n}_nmf_res.pkl (08_nmf.py's
# own final save) -- no retraining, no GPU/heavy compute, just loading
# already-fit models and computing cheap derived summaries from their
# already-fit parameters. Not a SLURM array (see
# jobs/08_nmf_model_selection.sh) -- 42 total (combo, n_fact) pickles
# to load, each a modest-sized trained model object (location_factors:
# n_obs x n_fact, cell_type_factors: n_var x n_fact), cheap enough to
# loop over in one process -- matches 07c_c2l_spot_metadata.py's own
# "not a SLURM array -- cheap enough" precedent for a pure
# aggregation/reshaping step.
#
# LABEL_SET: must match whichever label set 08_nmf.py was actually run
# against most recently -- see the constant below and 08_nmf.py's own
# header for why its output paths are namespaced by label set (so a
# "discrete" run and a "microglia_subtypes" run can coexist on disk
# without overwriting each other). This script's own output is
# namespaced the same way, so re-running it after switching LABEL_SET
# produces a parallel, non-overwriting set of results too.
#
# IMPORTANT, confirmed directly against Python's own pickle class-
# resolution mechanism: unpickling each nmf_res.pkl requires
# _ArchetypalAnalysisCompat (defined in 08_nmf.py) to be importable as
# (module="__main__", qualname="_ArchetypalAnalysisCompat") at load
# time -- pickle reconstructs a class instance via
# getattr(sys.modules[module], qualname), it never stores the class
# object itself. This is the exact same mechanism documented in
# 08_nmf.py's own header as the root cause of a real PicklingError
# found on the cluster. Since 08_nmf.py is always run as a standalone
# script (python3 scripts/08_nmf.py), its own top-level
# _ArchetypalAnalysisCompat class was bound to
# __main__._ArchetypalAnalysisCompat when each pickle was written -- so
# THIS script, also always run standalone, must define the identical
# class at its own top level for pickle.load() to resolve it the same
# way. Duplicated here verbatim rather than imported from 08_nmf.py
# (which is a script meant to be run, not an importable module, and
# this repo has no shared-utility-module convention to factor it into
# instead).

import os
import sys
import pickle
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
import matplotlib as mpl
import matplotlib.pyplot as plt
from cell2location.models.downstream import ArchetypalAnalysis as _ArchetypalAnalysis

sys.stdout.reconfigure(line_buffering=True)

os.chdir("/projects/b1169/boles/als_cns_visium")


# Duplicated verbatim from 08_nmf.py -- see header note above for why
# this exact duplication (not an import) is required for unpickling.
# __name__/__qualname__ are deliberately left at their natural values
# too, for the same pickling reason documented in 08_nmf.py.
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


# Same LABEL_SET/combo/n_fact grid as 08_nmf.py -- kept as separate
# literals (not imported) since 08_nmf.py is a script, not an
# importable module; if any of this changes, update both files.
LABEL_SET = "discrete"
COMBOS = [
    ("mcx", "whole"), ("sc", "whole"),
]
N_FACT_VALUES = list(range(5, 26))

# Both namespaced by LABEL_SET, matching 08_nmf.py's own paths exactly
# -- see the header note above for why.
data_dir = f"data/08_nmf/{LABEL_SET}/"
results_dir = f"results/08_nmf/{LABEL_SET}/"  # shared with 08_nmf.py's own per-combo output -- no new subfolder beyond that, per this repo's downstream-analysis-script convention
os.makedirs(results_dir, exist_ok=True)


def aligned_corr(fac1, fac2):
    """Best-match correlation between columns of fac1/fac2 (factors in
    columns, same orientation ArchetypalAnalysis itself uses) --
    reimplements BaseModel.align_plot_stability()'s own alignment
    numerically (confirmed directly against
    cell2location/models/base/base_model.py) instead of only plotting
    it: Pearson correlation between every column pair, best 1:1 match
    via linear_sum_assignment (Hungarian algorithm on 2 - corr, which
    maximizes total correlation), returning the matched pairs' own
    correlations.

    NOTE: despite evaluate_stability()'s own docstring language, this
    is Pearson correlation (np.corrcoef), not cosine similarity -- the
    two coincide only when the compared vectors are already zero-mean,
    which these non-negative factor loadings generally aren't. Using
    the exact quantity the library already computes (and only plots)
    rather than a literal cosine similarity, since the goal here is to
    put a number on that existing diagnostic, not introduce a different
    one.
    """
    corr = np.corrcoef(fac1, fac2, rowvar=False)
    n = fac1.shape[1]
    corr = corr[:n, n:]
    corr[np.isnan(corr)] = -1
    row_ind, col_ind = linear_sum_assignment(2 - corr)
    return corr[row_ind, col_ind]


def stability_scores(mod):
    """Mean best-match correlation of cell_type_factors/location_factors
    between training restart 1 and every other restart -- the exact
    same comparisons evaluate_stability() makes (init_1 vs init_i for
    i=2..n_restarts; confirmed against ArchetypalAnalysis.
    evaluate_stability()'s own loop), just averaged into one number per
    node instead of only plotted. mod.results (populated by fit(), one
    entry per restart) is plain object state with no custom pickle
    hook on BaseModel/ArchetypalAnalysis (confirmed by grepping both
    for __reduce__/__getstate__/__setstate__ -- none), so it survives
    the plain pickle.dump()/pickle.load() round trip run_colocation()
    uses, same as every other attribute on mod.
    """
    restart_names = sorted(mod.results.keys(), key=lambda s: int(s.split("_")[1]))
    ref = restart_names[0]
    others = restart_names[1:]
    ct_scores, loc_scores = [], []
    for other in others:
        ct_scores.append(aligned_corr(
            mod.results[ref]["post_sample_means"]["cell_type_factors"],
            mod.results[other]["post_sample_means"]["cell_type_factors"],
        ).mean())
        loc_scores.append(aligned_corr(
            mod.results[ref]["post_sample_means"]["location_factors"],
            mod.results[other]["post_sample_means"]["location_factors"],
        ).mean())
    return float(np.mean(ct_scores)), float(np.mean(loc_scores))


def redundancy_scores(mod):
    """Within THIS n_fact's retained model (mod.samples -- the last
    training restart processed by fit(), not a best-of-restarts
    selection; confirmed directly against ArchetypalAnalysis.fit()'s
    own `self.samples = self.results[name]` reassignment inside its
    restart loop, which is unconditional and not keyed on SSE/varexpl
    at all -- the restarts are purely for the stability check above,
    not for picking a winner), the largest off-diagonal pairwise
    correlation between any two factors: in cell-type composition
    (mod.cell_type_fractions, confirmed populated by sample2df(),
    already called on this object inside run_colocation() before it
    was pickled) and in spatial pattern (mod.location_factors_df, same).
    High = some pair of archetypes is a near-duplicate in that respect.
    Reported as two raw numbers, not collapsed into a single pass/fail
    flag or threshold -- matching this repo's established preference
    (see 07c_c2l_spot_metadata.py) for leaving cutoff calls to be made
    while actually inspecting results, not baked in here.
    """
    ct = mod.cell_type_fractions.to_numpy()
    loc = mod.location_factors_df.to_numpy()
    n_fact = ct.shape[1]
    if n_fact < 2:
        return np.nan, np.nan
    ct_corr = np.corrcoef(ct, rowvar=False)
    loc_corr = np.corrcoef(loc, rowvar=False)
    off_diag = ~np.eye(n_fact, dtype=bool)
    return float(np.nanmax(ct_corr[off_diag])), float(np.nanmax(loc_corr[off_diag]))


rows = []
for tissue, region in COMBOS:
    combo = f"{tissue}_{region}"
    for n_fact in N_FACT_VALUES:
        pkl_path = f"{data_dir}{combo}_n_fact{n_fact}_nmf_res.pkl"
        if not os.path.exists(pkl_path):
            print(f"WARNING: missing {pkl_path} -- skipping (has 08_nmf.py's "
                  f"array task for this (combo, n_fact) run/finished yet?)")
            continue

        with open(pkl_path, "rb") as f:
            res_dict = pickle.load(f)
        mod = res_dict[f"n_fact{n_fact}"]["mod"]

        # Variance explained -- two related but distinct measures, both
        # derivable from the already-fit model with no retraining:
        # (1) PCHA's own varexpl = 1 - SSE/SST (SST = uncentered total
        #     sum of squares of the full input cell-type-abundance
        #     matrix -- confirmed directly against py_pcha's own
        #     PCHA.py source, not re-derived/assumed), read straight
        #     off the retained model's samples.
        # (2) Pearson correlation (and its square, as an R^2-like
        #     number) between the model's own reconstructed expected
        #     abundance (mod.mu, from compute_expected() -- a plain
        #     deterministic matrix product of the already-fit
        #     location_factors/cell_type_factors, not a retrain) and
        #     the real observed abundance (mod.X_data). This is
        #     mathematically closely related to (1) (mu IS the same
        #     archetype reconstruction (1)'s SSE is computed from),
        #     just expressed as a correlation rather than a variance-
        #     ratio -- the two numbers should track each other closely;
        #     reported separately rather than assumed redundant.
        varexpl = float(mod.samples["post_sample_means"]["varexpl"])
        mod.compute_expected()
        mu = mod.mu.flatten()
        data = mod.X_data.flatten()
        recon_r = float(np.corrcoef(mu, data)[0, 1])

        ct_stability, loc_stability = stability_scores(mod)
        ct_redundancy, loc_redundancy = redundancy_scores(mod)

        rows.append({
            "combo": combo, "tissue": tissue, "region": region, "n_fact": n_fact,
            "varexpl_pcha": varexpl,
            "reconstruction_r": recon_r,
            "reconstruction_r2": recon_r ** 2,
            "stability_cell_type_factors": ct_stability,
            "stability_location_factors": loc_stability,
            "max_pairwise_corr_cell_type_composition": ct_redundancy,
            "max_pairwise_corr_spatial_pattern": loc_redundancy,
        })
        print(f"INFO: {combo} n_fact={n_fact} -- varexpl={varexpl:.4f}, "
              f"recon_r={recon_r:.4f}, stability(ct/loc)="
              f"{ct_stability:.3f}/{loc_stability:.3f}, "
              f"max_redundancy(ct/loc)={ct_redundancy:.3f}/{loc_redundancy:.3f}")

metrics = pd.DataFrame(rows)
metrics.to_csv(f"{results_dir}n_fact_model_selection_metrics.csv", index=False)

# Per-combo elbow-style comparison plot -- one multi-panel figure per
# combo, all three diagnostics vs. n_fact, for manual inspection rather
# than an automated single pick -- per explicit user request.
for combo, sub in metrics.groupby("combo"):
    sub = sub.sort_values("n_fact")
    fig, axes = plt.subplots(3, 1, figsize=(6, 10), sharex=True)

    axes[0].plot(sub["n_fact"], sub["varexpl_pcha"], marker="o", label="PCHA varexpl (1 - SSE/SST)")
    axes[0].plot(sub["n_fact"], sub["reconstruction_r2"], marker="o", label="reconstruction R² (mu vs. data)")
    axes[0].set_ylabel("Variance explained")
    axes[0].legend(fontsize=7)

    axes[1].plot(sub["n_fact"], sub["stability_cell_type_factors"], marker="o", label="cell-type factors")
    axes[1].plot(sub["n_fact"], sub["stability_location_factors"], marker="o", label="location factors")
    axes[1].set_ylabel("Stability\n(restart-to-restart r)")
    axes[1].legend(fontsize=7)

    axes[2].plot(sub["n_fact"], sub["max_pairwise_corr_cell_type_composition"], marker="o", label="cell-type composition")
    axes[2].plot(sub["n_fact"], sub["max_pairwise_corr_spatial_pattern"], marker="o", label="spatial pattern")
    axes[2].set_ylabel("Max pairwise factor\ncorrelation (redundancy)")
    axes[2].set_xlabel("n_fact")
    axes[2].legend(fontsize=7)

    fig.suptitle(combo)
    fig.tight_layout()
    fig.savefig(f"{results_dir}{combo}_n_fact_elbow.png", dpi=150)
    plt.close(fig)

print("INFO: Done")
