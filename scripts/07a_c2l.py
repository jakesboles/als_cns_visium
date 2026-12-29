# Step 1 of Cell2Location: trains the NB regression model on the scRNAseq
# reference to get per-cell-type average expression signatures for 07b_c2l.py.
# Runs as a 4-task SLURM array: 2 tissues x 2 label sets (see LABEL_SETS below).

import os
import sys
import rich.pretty
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import cell2location as c2l
from cell2location.utils.filtering import filter_genes
from cell2location.models import RegressionModel
from matplotlib import rcParams
from scvi import REGISTRY_KEYS
import scvi

sys.stdout.reconfigure(line_buffering=True)
rcParams['pdf.fonttype'] = 42

os.chdir("/projects/b1169/boles/als_cns_visium")

SEED = 0
scvi.settings.seed = SEED

TISSUES = ["mcx", "sc"]

# Maps a human-readable name to the scRNAseq metadata column used as labels_key
LABEL_SETS = {
    "discrete": "cell_type3",
    "microglia_subtypes": "cell_type4",
}

COMBOS = [(tissue, label_set) for tissue in TISSUES for label_set in LABEL_SETS]

task_id_str = os.environ.get("SLURM_ARRAY_TASK_ID")
if task_id_str is None:
    sys.exit("SLURM_ARRAY_TASK_ID is not set -- this script is meant to run "
              "as a SLURM job array (see jobs/07a_c2l.sh), one task per "
              "(tissue, label set) combo in COMBOS, not as a standalone "
              "invocation.")
task_id = int(task_id_str)
if task_id < 1 or task_id > len(COMBOS):
    sys.exit(f"SLURM_ARRAY_TASK_ID ({task_id}) is out of range for "
             f"{len(COMBOS)} combos -- check the --array range in "
             f"jobs/07a_c2l.sh.")
tissue, label_set = COMBOS[task_id - 1]
labels_key = LABEL_SETS[label_set]
combo = f"{tissue}_{label_set}"

print(f"INFO: Started! Combo: {combo} (task {task_id}/{len(COMBOS)})")

input_dir = "data/06_c2l_object_prep/"
data_dir = "data/07_c2l/"
results_folder = f"results/07_c2l/{combo}"

os.makedirs(data_dir, exist_ok=True)
os.makedirs(results_folder, exist_ok=True)

sc_ref = sc.read_h5ad(f"{input_dir}{tissue}_ref.h5ad")

selected = filter_genes(sc_ref, cell_count_cutoff=5, cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)

plt.savefig(f"{results_folder}/filter_genes.png", bbox_inches="tight")
plt.close()

sc_ref = sc_ref[:, selected].copy()

c2l.models.RegressionModel.setup_anndata(adata=sc_ref,
                                         labels_key=labels_key,
                                         batch_key="batch")

mod = RegressionModel(sc_ref)
mod.view_anndata_setup()

print("INFO: Training!")
mod.train(max_epochs=250, batch_size=5000, train_size=1, lr=0.002, accelerator='cpu')

sc_ref = mod.export_posterior(
    sc_ref, sample_kwargs={'num_samples': 1000, 'batch_size': 5000, 'accelerator': 'cpu'}
)

summary_name = "means"
use_n_obs = 1000
scale_average_detection = True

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
}).to_csv(f"{results_folder}/first_reconstruction_plot_data.csv", index=False)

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
plt.savefig(f"{results_folder}/first_reconstruction_plot.png", format="png", bbox_inches="tight")
plt.close()
plt.cla()
plt.clf()

aver = mod._compute_cluster_averages(key=REGISTRY_KEYS.LABELS_KEY)
aver = aver[mod.factor_names_]
inf_aver_plot = mod.samples[f"post_sample_{summary_name}"]["per_cluster_mu_fg"].T
if scale_average_detection and ("detection_y_c" in list(mod.samples[f"post_sample_{summary_name}"].keys())):
  inf_aver_plot = inf_aver_plot * mod.samples[f"post_sample_{summary_name}"]["detection_y_c"].mean()

pd.DataFrame({
    "cluster_mean_expression": aver.values.flatten(),
    "estimated_expression": inf_aver_plot.flatten(),
}).to_csv(f"{results_folder}/second_reconstruction_plot_data.csv", index=False)

plt.hist2d(
  np.log10(aver.values.flatten() + 1),
  np.log10(inf_aver_plot.flatten() + 1),
  bins=50,
  norm=mpl.colors.LogNorm(),
)

plt.xlabel("Mean expression for every gene in every cluster")
plt.ylabel("Estimated expression for every gene in every cluster")

plt.savefig(f"{results_folder}/second_reconstruction_plot.png", format="png", bbox_inches="tight")
plt.close()
plt.cla()
plt.clf()

mod.history_["elbo_train"].to_csv(f"{results_folder}/training_loss.csv")

mod.plot_history(0)
plt.savefig(f"{results_folder}/training_loss.png", format="png", bbox_inches="tight")
plt.close()
plt.cla()
plt.clf()

print("INFO: Saving!")

mod.save(f"{data_dir}{combo}_regression_model", overwrite=True)

adata_file = f"{data_dir}{combo}_ref_after_training.h5ad"
sc_ref.write(adata_file)

print("INFO: Done")
