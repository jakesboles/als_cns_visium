# Step 2 of Cell2Location: maps 07a_c2l.py's trained reference cell-type
# signatures onto the Visium data, estimating absolute cell-type abundance
# at each spot. Runs as a 4-task SLURM array matching 07a_c2l.py's COMBOS.

import os
import sys
import rich.pretty
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import cell2location
from scvi import REGISTRY_KEYS
import scvi

sys.stdout.reconfigure(line_buffering=True)

os.chdir("/projects/b1169/boles/als_cns_visium")

SEED = 0
scvi.settings.seed = SEED

TISSUES = ["mcx", "sc"]

LABEL_SETS = ["discrete", "microglia_subtypes"]

COMBOS = [(tissue, label_set) for tissue in TISSUES for label_set in LABEL_SETS]

task_id_str = os.environ.get("SLURM_ARRAY_TASK_ID")
if task_id_str is None:
    sys.exit("SLURM_ARRAY_TASK_ID is not set -- this script is meant to run "
              "as a SLURM job array (see jobs/07b_c2l.sh), one task per "
              "(tissue, label set) combo in COMBOS, not as a standalone "
              "invocation.")
task_id = int(task_id_str)
if task_id < 1 or task_id > len(COMBOS):
    sys.exit(f"SLURM_ARRAY_TASK_ID ({task_id}) is out of range for "
             f"{len(COMBOS)} combos -- check the --array range in "
             f"jobs/07b_c2l.sh.")
tissue, label_set = COMBOS[task_id - 1]
combo = f"{tissue}_{label_set}"

print(f"INFO: Started! Combo: {combo} (task {task_id}/{len(COMBOS)})")

input_dir = "data/06_c2l_object_prep/"
data_dir = "data/07_c2l/"
results_folder = f"results/07_c2l/{combo}"

os.makedirs(data_dir, exist_ok=True)
os.makedirs(results_folder, exist_ok=True)

adata_ref = sc.read(f"{data_dir}{combo}_ref_after_training.h5ad")
adata_vis = sc.read(f"{input_dir}{tissue}_query.h5ad")

# Create "SYMBOL" variable for gene names
adata_vis.var['SYMBOL'] = adata_vis.var.index

# Remove MT and HB genes, store original expression in obsm
adata_vis.var['MT_gene'] = [gene.startswith('MT-') for gene in adata_vis.var_names]
adata_vis.var['HB_gene'] = [gene.startswith('HB') for gene in adata_vis.var_names]
adata_vis.obsm['MT'] = adata_vis[:, adata_vis.var['MT_gene'].values].X.toarray()
adata_vis = adata_vis[:, ~adata_vis.var['MT_gene'].values]
adata_vis.obsm['HB'] = adata_vis[:, adata_vis.var['HB_gene'].values].X.toarray()
adata_vis = adata_vis[:, ~adata_vis.var['HB_gene'].values]

mod = cell2location.models.RegressionModel.load(f"{data_dir}{combo}_regression_model", adata_ref)

# Export estimated expression in each cell type
if 'means_per_cluster_mu_fg' in adata_ref.varm.keys():
    inf_aver = adata_ref.varm['means_per_cluster_mu_fg'][[f'means_per_cluster_mu_fg_{i}'
                                    for i in adata_ref.uns['mod']['factor_names']]].copy()
else:
    inf_aver = adata_ref.var[[f'means_per_cluster_mu_fg_{i}'
                                    for i in adata_ref.uns['mod']['factor_names']]].copy()
inf_aver.columns = adata_ref.uns['mod']['factor_names']
inf_aver.to_csv(f"{results_folder}/inf_aver.csv")

# Subset to shared genes
intersect = np.intersect1d(adata_vis.var_names, inf_aver.index)
adata_vis = adata_vis[:, intersect].copy()
inf_aver = inf_aver.loc[intersect, :].copy()
inf_aver.to_csv(f"{results_folder}/inf_aver_genes_used.csv")

cell2location.models.Cell2location.setup_anndata(
    adata=adata_vis, batch_key="code",
    continuous_covariate_keys=["age"], categorical_covariate_keys=["sex"]
)

# Initialize model: https://github.com/BayraktarLab/cell2location/blob/master/docs/images/Note_on_selecting_hyperparameters.pdf
mod = cell2location.models.Cell2location(
    adata_vis, cell_state_df=inf_aver,
    # Expected average cell abundance: tissue-dependent hyper-prior which can be estimated from paired histology
    N_cells_per_location=7,
    # Hyperparameter controlling normalisation of within-experiment variation in RNA detection
    detection_alpha=20  # Recommended to test 20 and 200 (see tutorial for details) - lower for more within-sample technical effects
)

# View anndata_setup as a sanity check (only prints in log, doesn't save to pdf)
mod.view_anndata_setup()

print("INFO: Training!")
mod.train(max_epochs=250,
          batch_size=10000,  # Set to None to train using all data
          train_size=1,  # Use all data points in training because we need to estimate cell abundance at all locations
          accelerator='cpu')

mod.history_["elbo_train"].to_csv(f"{results_folder}/c2l_training_curve.csv")

mod.plot_history(0)
plt.legend(labels=['full data training'])
plt.savefig(f"{results_folder}/c2l_training_curve.png", format="png", bbox_inches="tight")
plt.close()
plt.cla()
plt.clf()

# Export the estimated cell abundance (summary of the posterior distribution)
# https://github.com/BayraktarLab/cell2location/issues/316
print("INFO: Exporting posterior!")
adata_vis = mod.export_posterior(
    adata_vis, use_quantiles=True,
    add_to_obsm=["q05", "q50", "q95", "q0001"],
    sample_kwargs={'batch_size': 2500, 'accelerator': 'cpu'}
)

mod.save(f"{data_dir}{combo}_c2l_model", overwrite=True)

expected_dict = mod.module.model.compute_expected_per_cell_type(
    mod.samples["post_sample_q05"], mod.adata_manager
)

for i, n in enumerate(mod.factor_names_):
    adata_vis.layers[n] = expected_dict['mu'][i]

# One h5ad per Visium section, plus the combined object
for section in adata_vis.obs['code'].unique():
    adat = adata_vis[adata_vis.obs['code'] == section].copy()
    adata_file = f"{data_dir}{combo}_adata_vis_{section}.h5ad"
    adat.write(adata_file)

adata_vis.write_h5ad(f"{data_dir}{combo}_adata_vis_after.h5ad")

use_n_obs = 1000
summary_name = "q50"
ind_x = np.random.choice(mod.adata_manager.adata.n_obs, np.min((use_n_obs, mod.adata.n_obs)), replace=False)
expected_nb_param = mod.module.model.compute_expected(
    mod.samples[f"post_sample_{summary_name}"], mod.adata_manager, ind_x=ind_x
)
x_data = mod.adata_manager.get_from_registry(REGISTRY_KEYS.X_KEY)[ind_x, :]
if hasattr(x_data, "toarray"):
    x_data = np.asarray(x_data.toarray())

pd.DataFrame({
    "observed": x_data.flatten(),
    "predicted_mu": expected_nb_param["mu"].flatten(),
}).to_csv(f"{results_folder}/reconstruction_plot_data.csv", index=False)

plt.figure(figsize=(5.5, 5.5))
plt.hist2d(
    np.log10(x_data.flatten() + 1),
    np.log10(expected_nb_param["mu"].flatten() + 1),
    bins=50,
    norm=mpl.colors.LogNorm(),
)
plt.gca().set_aspect("equal", adjustable="box")
plt.xlabel("Data, log10")
plt.ylabel("Posterior expected value, log10")
plt.title("Reconstruction accuracy")
plt.tight_layout()
plt.savefig(f"{results_folder}/reconstruction_plot.png", format="png", bbox_inches="tight")
plt.close()
plt.cla()
plt.clf()

print("INFO: Done")
