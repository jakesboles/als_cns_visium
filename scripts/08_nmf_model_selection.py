# Follow-up to 08_nmf.py: summarizes diagnostics across the n_fact=5-25 sweep
# for each (tissue, region) combo, so a "best" n_fact can be chosen by
# inspection -- variance explained, restart/factor stability, redundancy,
# and per-factor/per-pair representation and donor/section spread. Writes
# combined metrics tables plus one elbow-style comparison plot per combo; no
# automated single-n_fact pick.
#
# Outputs: n_fact_model_selection_metrics.csv, n_fact_factor_diagnostics.csv
# (per factor), n_fact_factor_pairs.csv (per factor pair),
# n_fact_factor_donor_weights.csv (donor x factor mean weight), and
# {combo}_n_fact_elbow.png.
#
# Reads each (combo, n_fact) task's already-pickled
# data/08_nmf/{LABEL_SET}/{combo}_n_fact{n}_nmf_res.pkl -- no retraining.
#
# LABEL_SET must match whichever label set 08_nmf.py was run against; output
# here is namespaced the same way.
#
# _ArchetypalAnalysisCompat is duplicated verbatim from 08_nmf.py: pickle
# resolves a class via (module="__main__", qualname), so this script must
# define the identical class at its own top level to unpickle the models.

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

PROJECT_ROOT = "/projects/b1169/boles/als_cns_visium"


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


# Same LABEL_SET/combo/n_fact grid as 08_nmf.py
LABEL_SET = "microglia_subtypes"
COMBOS = [
    ("mcx", "whole"), ("sc", "whole"),
]
N_FACT_VALUES = list(range(5, 26))

data_dir = f"data/08_nmf/{LABEL_SET}/"
results_dir = f"results/08_nmf/{LABEL_SET}/"
meta_dir = "data/06_c2l_object_prep/"

# Pseudocount for CLR / log-ratios on proportions
EPS = 1e-3

# Visium hex-grid neighbours in (array_row, array_col) coordinates.
HEX_OFFSETS = [(0, -2), (0, 2), (1, -1), (1, 1), (-1, -1), (-1, 1)]


def aligned_corr(fac1, fac2):
    """Best-match Pearson correlation between columns of fac1/fac2, via linear_sum_assignment."""
    corr = np.corrcoef(fac1, fac2, rowvar=False)
    n = fac1.shape[1]
    corr = corr[:n, n:]
    corr[np.isnan(corr)] = -1
    row_ind, col_ind = linear_sum_assignment(2 - corr)
    return corr[row_ind, col_ind]


def stability_scores(mod):
    """Mean and worst best-match correlation of cell_type_factors/location_factors between restart 1 and every other restart."""
    restart_names = sorted(mod.results.keys(), key=lambda s: int(s.split("_")[1]))
    ref = restart_names[0]
    others = restart_names[1:]
    ct_scores, loc_scores = [], []
    for other in others:
        ct_scores.append(aligned_corr(
            mod.results[ref]["post_sample_means"]["cell_type_factors"],
            mod.results[other]["post_sample_means"]["cell_type_factors"],
        ))
        loc_scores.append(aligned_corr(
            mod.results[ref]["post_sample_means"]["location_factors"],
            mod.results[other]["post_sample_means"]["location_factors"],
        ))
    return {
        "ct_mean": float(np.mean([s.mean() for s in ct_scores])),
        "loc_mean": float(np.mean([s.mean() for s in loc_scores])),
        "ct_min": float(np.min([s.min() for s in ct_scores])),
        "loc_min": float(np.min([s.min() for s in loc_scores])),
    }


def restart_varexpl(mod):
    """PCHA varexpl of every restart, in restart order."""
    restart_names = sorted(mod.results.keys(), key=lambda s: int(s.split("_")[1]))
    return np.array([float(mod.results[r]["post_sample_means"]["varexpl"])
                     for r in restart_names])


def redundancy_scores(mod):
    """Largest off-diagonal pairwise correlation between any two factors, in cell-type composition and in spatial pattern."""
    ct = mod.cell_type_fractions.to_numpy()
    loc = mod.location_factors_df.to_numpy()
    n_fact = ct.shape[1]
    if n_fact < 2:
        return np.nan, np.nan
    ct_corr = np.corrcoef(ct, rowvar=False)
    loc_corr = np.corrcoef(loc, rowvar=False)
    off_diag = ~np.eye(n_fact, dtype=bool)
    return float(np.nanmax(ct_corr[off_diag])), float(np.nanmax(loc_corr[off_diag]))


# Per-model diagnostics -------------------------------------------------------

def load_spot_meta(tissue):
    """Spot metadata (barcode index) for one tissue, from 06a's export."""
    meta = pd.read_csv(f"{meta_dir}{tissue}_spatial_cell_metadata.csv", index_col=0)
    needed = ["code", "sample", "group", "region"]
    missing = [c for c in needed if c not in meta.columns]
    if missing:
        sys.exit(f"{meta_dir}{tissue}_spatial_cell_metadata.csv lacks column(s) "
                 f"{missing} -- needed for donor/section/region diagnostics.")
    keep = needed + [c for c in ("array_row", "array_col") if c in meta.columns]
    return meta[keep]


def align_meta(meta, obs_names):
    """Reindex spot metadata to the model's own obs_names; returns the aligned frame and a match mask."""
    aligned = meta.reindex(pd.Index(obs_names))
    ok = aligned["code"].notna().to_numpy()
    if ok.mean() < 1:
        print(f"WARNING: {(~ok).sum()} of {len(ok)} model spots have no row in the "
              f"spot metadata -- left out of donor/section diagnostics. Spot-check "
              f"barcodes if this is more than a handful.")
    return aligned, ok


def hex_neighbour_pairs(code, row, col):
    """(i, j) index pairs of hex-grid neighbours within the same section."""
    n = len(code)
    lookup = pd.Series(np.arange(n),
                       index=pd.MultiIndex.from_arrays([code, row, col]))
    lookup = lookup[~lookup.index.duplicated()]
    ii, jj = [], []
    for dr, dc in HEX_OFFSETS:
        j = lookup.reindex(pd.MultiIndex.from_arrays([code, row + dr, col + dc])).to_numpy()
        hit = ~np.isnan(j)
        ii.append(np.arange(n)[hit])
        jj.append(j[hit].astype(int))
    return np.concatenate(ii), np.concatenate(jj)


def neighbour_coherence(share, code, pairs):
    """Per factor: Pearson r between each spot's weight and its hex neighbours' mean, within section."""
    ii, jj = pairs
    n, k = share.shape
    centred = share - pd.DataFrame(share).groupby(code).transform("mean").to_numpy()
    nbr_sum = np.zeros((n, k))
    np.add.at(nbr_sum, ii, centred[jj])
    nbr_n = np.bincount(ii, minlength=n)
    has = nbr_n > 0
    nbr_mean = nbr_sum[has] / nbr_n[has, None]
    out = np.full(k, np.nan)
    for f in range(k):
        x, y = centred[has, f], nbr_mean[:, f]
        if x.std() > 0 and y.std() > 0:
            out[f] = np.corrcoef(x, y)[0, 1]
    return out


def ss_between(y, labels):
    g = pd.Series(y).groupby(np.asarray(labels))
    return float((g.count() * (g.mean() - y.mean()) ** 2).sum())


def eta2_beyond_region(y, region, unit):
    """Fraction of spot-level variance in y explained by region, and the extra fraction explained by unit beyond region."""
    tot = float(((y - y.mean()) ** 2).sum())
    if tot == 0:
        return np.nan, np.nan
    ss_r = ss_between(y, region)
    ss_ru = ss_between(y, pd.Series(region).astype(str).values + "|" +
                       pd.Series(unit).astype(str).values)
    return ss_r / tot, (ss_ru - ss_r) / tot


def eff_number(means):
    """Inverse Simpson of non-negative unit means (size-adjusted)."""
    m = np.clip(np.asarray(means, dtype=float), 0, None)
    if m.sum() == 0:
        return np.nan
    p = m / m.sum()
    return float(1.0 / (p ** 2).sum())


def clr(comp):
    """Centred log-ratio of each archetype composition (columns)."""
    l = np.log(comp + EPS)
    return l - l.mean(axis=0, keepdims=True)


def model_diagnostics(mod, meta, combo, n_fact, prev_comp):
    """Per-factor and per-pair diagnostics for one trained model. Returns
    (factor_rows, pair_rows, donor_weight_rows, summary dict, comp)."""
    share = np.asarray(mod.samples["post_sample_means"]["location_factors"])  # spots x K, rows sum to 1
    xc = np.asarray(mod.samples["post_sample_means"]["cell_type_factors"])    # cell types x K
    comp = xc / np.clip(xc.sum(axis=0, keepdims=True), 1e-12, None)
    ct_names = list(mod.var_names_read) if getattr(mod, "var_names_read", None) is not None \
        else [f"ct{i}" for i in range(comp.shape[0])]
    fact_names = [str(f) for f in mod.fact_names] if getattr(mod, "fact_names", None) is not None \
        else [f"fact_{i}" for i in range(n_fact)]
    k = share.shape[1]

    aligned, ok = align_meta(meta, mod.obs_names)
    s = share[ok]
    md = aligned.loc[ok].reset_index(drop=True)
    code = md["code"].astype(str).to_numpy()
    donor = md["sample"].astype(str).to_numpy()
    region = md["region"].astype(str).to_numpy()

    sdf = pd.DataFrame(s, columns=range(k))
    donor_means = sdf.groupby(donor).mean()
    section_means = sdf.groupby(code).mean()
    donor_group = md.groupby("sample")["group"].first()
    donor_group.index = donor_group.index.astype(str)
    donor_group = donor_group.reindex(donor_means.index)
    groups = sorted(donor_group.dropna().unique())
    donor_n = pd.Series(donor).value_counts().reindex(donor_means.index)

    if {"array_row", "array_col"} <= set(md.columns):
        pairs = hex_neighbour_pairs(code, md["array_row"].to_numpy(int), md["array_col"].to_numpy(int))
        coherence = neighbour_coherence(s, code, pairs)
    else:
        coherence = np.full(k, np.nan)

    # persistence from n_fact - 1: best composition match of each factor
    if prev_comp is not None:
        pc = np.corrcoef(comp, prev_comp, rowvar=False)[:k, k:]
        best_prev = np.nanmax(pc, axis=1)
        r_i, c_i = linear_sum_assignment(2 - np.nan_to_num(pc, nan=-1))
        persistence = float(pc[r_i, c_i].mean())
    else:
        best_prev = np.full(k, np.nan)
        persistence = np.nan

    dominant = share.argmax(axis=1)
    factor_rows, donor_rows = [], []
    for f in range(k):
        w = share[:, f]
        order = np.argsort(comp[:, f])[::-1][:3]
        eta_r, eta_sec = eta2_beyond_region(s[:, f], region, code)
        _, eta_don = eta2_beyond_region(s[:, f], region, donor)
        dm = donor_means[f]
        row = {
            "combo": combo, "n_fact": n_fact, "factor": fact_names[f],
            # representation
            "mass_share": float(w.mean()),
            "dominant_spot_frac": float((dominant == f).mean()),
            "eff_spots_frac": float(w.sum() ** 2 / (len(w) * (w ** 2).sum())) if (w ** 2).sum() > 0 else np.nan,
            "eff_n_cell_types": float(np.exp(-(comp[:, f] * np.log(comp[:, f] + 1e-12)).sum())),
            "top_cell_types": "; ".join(f"{ct_names[i]} {comp[i, f]:.2f}" for i in order),
            "spatial_coherence": float(coherence[f]),
            "best_match_corr_prev_n_fact": float(best_prev[f]),
            # donor / section spread
            "n_donors": int(len(dm)),
            "eff_n_donors": eff_number(dm.values),
            "max_donor_frac": float(dm.max() / dm.sum()) if dm.sum() > 0 else np.nan,
            "top_donor": str(dm.idxmax()),
            "n_sections": int(len(section_means)),
            "eff_n_sections": eff_number(section_means[f].values),
            "max_section_frac": float(section_means[f].max() / section_means[f].sum())
                                if section_means[f].sum() > 0 else np.nan,
            "eta2_region": eta_r,
            "eta2_section_beyond_region": eta_sec,
            "eta2_donor_beyond_region": eta_don,
        }
        for g in groups:
            gm = dm[donor_group == g]
            row[f"n_donors_{g}"] = int(len(gm))
            row[f"eff_n_donors_{g}"] = eff_number(gm.values)
        factor_rows.append(row)
        for d in dm.index:
            donor_rows.append({"combo": combo, "n_fact": n_fact, "factor": fact_names[f],
                               "sample": d, "group": donor_group.get(d),
                               "n_spots": int(donor_n.get(d)), "mean_weight": float(dm[d])})

    # pairs
    ct_corr = np.corrcoef(comp, rowvar=False)
    clr_corr = np.corrcoef(clr(comp), rowvar=False)
    loc_corr = np.corrcoef(share, rowvar=False)
    sec_corr = section_means.rank().corr().to_numpy()
    pair_rows = []
    for a in range(k):
        for b in range(a + 1, k):
            lr = np.log((donor_means[a] + EPS) / (donor_means[b] + EPS))
            ok_g = donor_group.notna().to_numpy()
            tot = float(((lr[ok_g] - lr[ok_g].mean()) ** 2).sum())
            eta_g = ss_between(lr[ok_g].to_numpy(), donor_group[ok_g].to_numpy()) / tot if tot > 0 else np.nan
            pair_rows.append({
                "combo": combo, "n_fact": n_fact,
                "factor_a": fact_names[a], "factor_b": fact_names[b],
                "corr_composition": float(ct_corr[a, b]),
                "corr_composition_clr": float(clr_corr[a, b]),
                "corr_spatial": float(loc_corr[a, b]),
                "spearman_section_profiles": float(sec_corr[a, b]),
                "eta2_group_donor_logratio": eta_g,
            })

    fr = pd.DataFrame(factor_rows)
    off = ~np.eye(k, dtype=bool)
    summary = {
        "max_pairwise_corr_composition_clr": float(np.nanmax(clr_corr[off])) if k > 1 else np.nan,
        "persistence_from_prev_n_fact": persistence,
        "min_mass_share": float(fr["mass_share"].min()),
        "min_eff_n_donors_frac": float((fr["eff_n_donors"] / fr["n_donors"]).min()),
        "max_eta2_section_beyond_region": float(fr["eta2_section_beyond_region"].max()),
        "min_spatial_coherence": float(fr["spatial_coherence"].min()),
    }
    return factor_rows, pair_rows, donor_rows, summary, comp


# Main ------------------------------------------------------------------------

def main():
    os.chdir(PROJECT_ROOT)
    os.makedirs(results_dir, exist_ok=True)

    rows, factor_rows, pair_rows, donor_rows = [], [], [], []
    for tissue, region in COMBOS:
        combo = f"{tissue}_{region}"
        meta = load_spot_meta(tissue)
        prev_comp, prev_n = None, None
        for n_fact in N_FACT_VALUES:
            pkl_path = f"{data_dir}{combo}_n_fact{n_fact}_nmf_res.pkl"
            if not os.path.exists(pkl_path):
                print(f"WARNING: missing {pkl_path} -- skipping (has 08_nmf.py's "
                      f"array task for this (combo, n_fact) run/finished yet?)")
                prev_comp, prev_n = None, None
                continue

            with open(pkl_path, "rb") as f:
                res_dict = pickle.load(f)
            mod = res_dict[f"n_fact{n_fact}"]["mod"]

            # PCHA's own varexpl, and R^2 of the reconstruction vs data
            varexpl = float(mod.samples["post_sample_means"]["varexpl"])
            mod.compute_expected()
            recon_r = float(np.corrcoef(mod.mu.flatten(), mod.X_data.flatten())[0, 1])
            restarts = restart_varexpl(mod)

            stab = stability_scores(mod)
            ct_redundancy, loc_redundancy = redundancy_scores(mod)

            f_rows, p_rows, d_rows, summ, comp = model_diagnostics(
                mod, meta, combo, n_fact,
                prev_comp if prev_n == n_fact - 1 else None)
            factor_rows += f_rows
            pair_rows += p_rows
            donor_rows += d_rows
            prev_comp, prev_n = comp, n_fact

            rows.append({
                "combo": combo, "tissue": tissue, "region": region, "n_fact": n_fact,
                "varexpl_pcha": varexpl,
                "varexpl_restart_min": float(restarts.min()),
                "varexpl_restart_max": float(restarts.max()),
                "reconstruction_r": recon_r,
                "reconstruction_r2": recon_r ** 2,
                "stability_cell_type_factors": stab["ct_mean"],
                "stability_location_factors": stab["loc_mean"],
                "stability_cell_type_factors_min": stab["ct_min"],
                "stability_location_factors_min": stab["loc_min"],
                "max_pairwise_corr_cell_type_composition": ct_redundancy,
                "max_pairwise_corr_spatial_pattern": loc_redundancy,
                **summ,
            })
            print(f"INFO: {combo} n_fact={n_fact} -- varexpl={varexpl:.4f} "
                  f"(restarts {restarts.min():.4f}-{restarts.max():.4f}), "
                  f"stability min(ct/loc)={stab['ct_min']:.3f}/{stab['loc_min']:.3f}, "
                  f"max clr redundancy={summ['max_pairwise_corr_composition_clr']:.3f}, "
                  f"min eff donors frac={summ['min_eff_n_donors_frac']:.2f}, "
                  f"max section eta2={summ['max_eta2_section_beyond_region']:.2f}")

    metrics = pd.DataFrame(rows)
    metrics.to_csv(f"{results_dir}n_fact_model_selection_metrics.csv", index=False)
    pd.DataFrame(factor_rows).to_csv(f"{results_dir}n_fact_factor_diagnostics.csv", index=False)
    pd.DataFrame(pair_rows).to_csv(f"{results_dir}n_fact_factor_pairs.csv", index=False)
    pd.DataFrame(donor_rows).to_csv(f"{results_dir}n_fact_factor_donor_weights.csv", index=False)

    # Per-combo elbow-style plot, 4 panels
    for combo, sub in metrics.groupby("combo"):
        sub = sub.sort_values("n_fact")
        fig, axes = plt.subplots(4, 1, figsize=(6, 13), sharex=True)
        x = sub["n_fact"]

        axes[0].plot(x, sub["varexpl_pcha"], marker="o", color="C0", label="PCHA varexpl (retained restart)")
        axes[0].fill_between(x, sub["varexpl_restart_min"], sub["varexpl_restart_max"],
                             color="C0", alpha=0.2, lw=0, label="range across restarts")
        axes[0].plot(x, sub["reconstruction_r2"], marker="o", color="C1", label="reconstruction R² (mu vs. data)")
        axes[0].set_ylabel("Variance explained")
        axes[0].legend(fontsize=7)

        axes[1].plot(x, sub["stability_cell_type_factors"], marker="o", color="C0", label="cell-type factors (mean)")
        axes[1].plot(x, sub["stability_location_factors"], marker="o", color="C1", label="location factors (mean)")
        axes[1].plot(x, sub["stability_cell_type_factors_min"], marker="o", ls="--", color="C0", mfc="white", label="cell-type factors (worst factor)")
        axes[1].plot(x, sub["stability_location_factors_min"], marker="o", ls="--", color="C1", mfc="white", label="location factors (worst factor)")
        axes[1].set_ylabel("Stability\n(restart-to-restart r)")
        axes[1].legend(fontsize=7)

        axes[2].plot(x, sub["max_pairwise_corr_cell_type_composition"], marker="o", color="C0", label="composition (raw proportions)")
        axes[2].plot(x, sub["max_pairwise_corr_composition_clr"], marker="o", ls="--", color="C0", mfc="white", label="composition (CLR)")
        axes[2].plot(x, sub["max_pairwise_corr_spatial_pattern"], marker="o", color="C1", label="spatial pattern")
        axes[2].plot(x, sub["persistence_from_prev_n_fact"], marker="s", color="C2", label="persistence from n_fact-1")
        axes[2].set_ylabel("Max pairwise factor corr.\n/ persistence")
        axes[2].legend(fontsize=7)

        axes[3].plot(x, sub["min_eff_n_donors_frac"], marker="o", color="C3", label="worst factor: eff. donors / donors")
        axes[3].plot(x, sub["max_eta2_section_beyond_region"], marker="o", color="C4", label="worst factor: section η² beyond region")
        axes[3].plot(x, sub["min_spatial_coherence"], marker="o", color="C5", label="worst factor: spatial coherence")
        axes[3].set_ylabel("Worst-factor\nrepresentation")
        axes[3].set_xlabel("n_fact")
        axes[3].legend(fontsize=7)

        fig.suptitle(combo)
        fig.tight_layout()
        fig.savefig(f"{results_dir}{combo}_n_fact_elbow.png", dpi=150)
        plt.close(fig)

    print("INFO: Done")


if __name__ == "__main__":
    main()
