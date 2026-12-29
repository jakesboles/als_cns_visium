# NMF-style co-location analysis (Cell2Location's ArchetypalAnalysis via
# run_colocation()) on 07b_c2l.py's per-spot cell-type abundances: finds
# archetypal tissue zones -- spatially coherent combinations of co-located
# cell types. Runs as a SLURM array, one task per (tissue, region, n_fact).

import os
import sys
import pickle
import numpy as np
np.random.seed(0)
import scanpy as sc
import anndata as ad
import h5py
from cell2location import run_colocation
from cell2location.models.downstream import ArchetypalAnalysis as _ArchetypalAnalysis

sys.stdout.reconfigure(line_buffering=True)

os.chdir("/projects/b1169/boles/als_cns_visium")

# h5py can't chunk/compress scalar datasets; strip those kwargs when the data is scalar
_orig_create_dataset = h5py.Group.create_dataset


def _create_dataset_allow_scalars(self, name, shape=None, dtype=None, data=None, **kwds):
    is_scalar = shape == () or (data is not None and np.asarray(data).shape == ())
    if is_scalar:
        for key in ("compression", "compression_opts", "chunks", "shuffle", "fletcher32", "scaleoffset"):
            kwds.pop(key, None)
    return _orig_create_dataset(self, name, shape=shape, dtype=dtype, data=data, **kwds)


h5py.Group.create_dataset = _create_dataset_allow_scalars


# Subclass that absorbs/discards sklearn-NMF-style kwargs ArchetypalAnalysis doesn't accept
class _ArchetypalAnalysisCompat(_ArchetypalAnalysis):
    def __init__(self, *args, init=None, nmf_kwd_args=None, alpha=None, **kwargs):
        super().__init__(*args, **kwargs)

    # plot_cell_type_loadings, copied from CoLocatedGroupsSklearnNMF since ArchetypalAnalysis lacks it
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


# Which 07a/07b label-set combo to read cell-type abundances from
LABEL_SET = "microglia_subtypes"

# (tissue, region) combos -- "whole" means GM+WM pooled, not split by compartment
COMBOS = [
    ("mcx", "whole"), ("sc", "whole"),
]

# n_fact sweep
N_FACT_VALUES = list(range(5, 26))

# One task per (combo, n_fact) pair
TASKS = [(tissue, region, n_fact) for (tissue, region) in COMBOS for n_fact in N_FACT_VALUES]

task_id_str = os.environ.get("SLURM_ARRAY_TASK_ID")
if task_id_str is None:
    sys.exit("SLURM_ARRAY_TASK_ID is not set -- this script is meant to run "
              "as a SLURM job array (see jobs/08_nmf.sh), one task per "
              "(tissue, region, n_fact) combination in TASKS, not as a "
              "standalone invocation.")
task_id = int(task_id_str)
if task_id < 1 or task_id > len(TASKS):
    sys.exit(f"SLURM_ARRAY_TASK_ID ({task_id}) is out of range for "
             f"{len(TASKS)} tasks -- check the --array range in "
             f"jobs/08_nmf.sh.")
tissue, region, n_fact = TASKS[task_id - 1]
combo = f"{tissue}_{region}"

print(f"INFO: Started! Combo: {combo}, n_fact: {n_fact} (task {task_id}/{len(TASKS)}, label set: {LABEL_SET})")

input_dir = "data/07_c2l/"
data_dir = f"data/08_nmf/{LABEL_SET}/"
results_folder = f"results/08_nmf/{LABEL_SET}/{combo}/"
os.makedirs(data_dir, exist_ok=True)
os.makedirs(results_folder, exist_ok=True)

adata_vis = sc.read_h5ad(f"{input_dir}{tissue}_{LABEL_SET}_adata_vis_after.h5ad")

if region == "whole":
    adata_vis = adata_vis[adata_vis.obs['region'].isin(["GM", "WM"])].copy()
else:
    adata_vis = adata_vis[adata_vis.obs['region'] == region].copy()

# Drop per-cell-type dense expression layers -- large, unused downstream, and a source of write failures
for _layer_key in list(adata_vis.layers.keys()):
    del adata_vis.layers[_layer_key]

# Write this combo's spot metadata once, from the first n_fact task only
if n_fact == N_FACT_VALUES[0]:
    base_meta = adata_vis.obs.copy()
    if "spatial" in adata_vis.obsm:
        base_meta["spatial_x"] = adata_vis.obsm["spatial"][:, 0]
        base_meta["spatial_y"] = adata_vis.obsm["spatial"][:, 1]
    base_meta.to_csv(f"{results_folder}base_spot_metadata.csv", index=True)

# Pre-create run_colocation()'s per-combo output directory tree to avoid a race across concurrent n_fact tasks
cell_abundance_obsm = "q05_cell_abundance_w_sf"  # run_colocation()'s own train_args default -- not overridden below
n_obs_combo = adata_vis.obsm[cell_abundance_obsm].shape[0]
n_var_combo = adata_vis.obsm[cell_abundance_obsm].shape[1]
path_name = f"_ArchetypalAnalysisCompat_{n_obs_combo}locations_{n_var_combo}factors"
combo_run_path = f"{results_folder}{path_name}/"
for _sub in ("stability_plots", "predictive_accuracy", "factor_markers",
             "location_factors_mean", "cell_type_fractions_mean",
             "cell_type_fractions_heatmap", "models", "anndata", "spatial"):
    os.makedirs(f"{combo_run_path}{_sub}/", exist_ok=True)

# Give run_colocation()'s shared sp.h5ad write a per-n_fact-unique filename to avoid a cross-task lock conflict
_orig_adata_write = ad.AnnData.write


def _write_unique_sp_h5ad(self, filename=None, *args, **kwargs):
    if filename is not None and str(filename).endswith("sp.h5ad"):
        filename = str(filename)[:-len("sp.h5ad")] + f"sp_n_fact{n_fact}.h5ad"
    return _orig_adata_write(self, filename, *args, **kwargs)


ad.AnnData.write = _write_unique_sp_h5ad

res_dict, adata_vis = run_colocation(
    adata_vis,
    model_name=_ArchetypalAnalysisCompat,
    # verbose=True hits a KeyError inside run_colocation() itself; keep False
    verbose=False,
    train_args={
        'n_fact': [n_fact],          # single value -- this task's own n_fact
        'sample_name_col': 'code',   # per-Visium-section id
        'n_iter': 5000,
        'random_state': 0
    },
    # ArchetypalAnalysis only accepts random_state/pcha_kwd_args, not run_colocation()'s sklearn-NMF defaults
    model_kwargs={'random_state': 0},
    # PNG output; per-section spatial plotting left enabled (scanpy_coords_name at its default)
    export_args={'path': results_folder, 'plot_extension': 'png'}
)

# adata_vis return value isn't saved -- downstream needs come straight off the trained model
mod = res_dict[f"n_fact{n_fact}"]["mod"]

# Per-spot factor loadings, indexed by barcode
location_factors = mod.location_factors_df.copy()
location_factors.columns = location_factors.columns.str.replace("mean_nUMI_factors", "", regex=False)
location_factors.to_csv(f"{results_folder}n_fact{n_fact}_location_factors.csv", index=True)

# Each factor's cell-type composition
mod.cell_type_fractions.to_csv(f"{results_folder}n_fact{n_fact}_cell_type_fractions.csv", index=True)

# Pickle keyed by n_fact as well as combo, since many n_fact tasks share a combo
with open(f"{data_dir}{combo}_n_fact{n_fact}_nmf_res.pkl", "wb") as f:
    pickle.dump(res_dict, f)

print(f"INFO: Done ({combo}, n_fact={n_fact})")
