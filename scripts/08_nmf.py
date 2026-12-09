# NMF-style co-location analysis (Cell2Location's downstream
# ArchetypalAnalysis model, run via run_colocation()) on 07b_c2l.py's
# per-spot cell-type abundance estimates: finds "archetypal" tissue zones
# -- spatially coherent combinations of co-located cell types.
#
# There are 2 combos: mcx whole, sc whole -- one archetype factorization
# per tissue, NOT split by anatomical compartment (gray vs. white
# matter). This used to also run 4 additional per-compartment combos
# (mcx GM, mcx WM, sc GM, sc WM) alongside these 2 whole-tissue ones;
# those 4 were DROPPED entirely, per explicit user request, specifically
# to cut the task count once the n_fact axis below was also parallelized
# (6 combos x 21 n_fact values was 126 tasks; 2 combos x 21 is 42). A
# "whole" combo still excludes Meninges/Nerve bundle spots
# (region %in% c("GM","WM")), matching what the dropped per-compartment
# combos always excluded too -- the only thing "whole" ever meant is
# "don't split GM/WM apart", not a different spot-eligibility filter.
#
# REDESIGNED, per explicit user request, to parallelize much more
# aggressively: this used to run as a 6-task SLURM array, one task per
# combo, with EACH task internally looping over n_fact = 5..19 (15
# values) SEQUENTIALLY inside one call to run_colocation() --
# run_colocation() itself iterates `for n_fact in train_args["n_fact"]:`
# (confirmed directly against the pinned cell2location==0.1.4 source,
# cell2location/run_colocation.py), training/evaluating/saving each
# n_fact value's model one after another in the same process before
# moving to the next. With each n_fact's own training+stability-eval+
# posterior-sampling costing roughly an hour or two per the user, a
# 15-value sequential sweep inside one task took days, not hours.
# Now runs as a flattened 42-task SLURM array (jobs/08_nmf.sh): one
# task per (combo, n_fact) pair, 2 combos x 21 n_fact values (5 through
# 25 inclusive, widened from 5-19 per explicit user request) -- 2, not
# 6, combos because the 4 per-compartment combos were dropped in the
# same request that cut this down to whole-tissue-only (see above).
# Each task calls run_colocation() with a single-element
# train_args['n_fact'] list, so it trains/evaluates/saves exactly one
# archetype model (still with the same 5 training restarts per model as
# before -- that part of train_args is unchanged) and exits -- the unit
# of SLURM parallelism is now one archetype model, not one combo's whole
# sweep. All 42 tasks are fully independent.
#
# This redesign introduced three new correctness issues, all fixed
# below (none was present under the old one-task-per-combo design,
# since only one task ever called run_colocation() for a given combo
# there):
# 1. Output-filename collision: this script's own final save calls
#    used to be named only by combo (`{combo}_AfterNMF.h5ad`,
#    `{combo}_nmf_res.pkl`), which was fine when one task owned a
#    combo's entire sweep and wrote them once at the end. With 21
#    separate n_fact tasks now sharing a combo, they would all write to
#    the exact same filenames, each one clobbering whichever task
#    finished writing last -- silently losing 20 of 21 n_fact values'
#    results. Fixed by keying every per-n_fact output on n_fact too
#    (now: `nmf_res.pkl` plus two small CSVs -- AfterNMF.h5ad was later
#    dropped entirely, see further below) -- see the
#    final save calls below).
# 2. Output-directory creation race: run_colocation() builds its own
#    per-combo results subdirectory tree (<results_folder>/<path_name>/
#    {stability_plots,predictive_accuracy,factor_markers,
#    location_factors_mean,cell_type_fractions_mean,
#    cell_type_fractions_heatmap,models,anndata}/, where path_name is
#    built from the model class name + n_obs + n_var -- NOT n_fact, so
#    it's identical across every n_fact task for the same combo) using
#    plain `if not os.path.exists(path): os.makedirs(...)` /
#    `if not os.path.exists(path): mkdir(path)` guards -- confirmed
#    directly against cell2location/run_colocation.py that neither call
#    passes exist_ok=True. With up to 21 tasks per combo now racing to
#    create those same not-yet-existing directories at (near) the same
#    moment, this is a real, not hypothetical, FileExistsError. Fixed by
#    pre-creating that exact directory tree ourselves, before calling
#    run_colocation(), using exist_ok=True (which IS safe under
#    concurrent callers -- it's a try/except around the actual mkdir
#    syscall, not a check-then-act race) -- see the pre-creation block
#    below, right before the run_colocation() call.
# 3. Shared-file WRITE race (confirmed on an actual production run,
#    where it hit EVERY single task): run_colocation()'s very last
#    line is `sp_data.write(filename=f"{save_path}sp.h5ad",
#    compression="gzip")`, where save_path is built from the SAME
#    n_fact-independent path_name as #2 above -- so every n_fact task
#    for a combo writes to the exact same HDF5 file path. Unlike #2,
#    this is a genuine file-level lock conflict, not something
#    exist_ok=True-style idempotence can fix: two concurrent processes
#    cannot hold an HDF5 write lock on the same file at once. The real
#    error: `BlockingIOError: [Errno 11] Unable to synchronously create
#    file (unable to lock file, errno = 11, error message = 'Resource
#    temporarily unavailable')`, raised from inside anndata's own
#    write_h5ad(), at exactly this call. This file is a combined-
#    summary AnnData accumulating every n_fact's own annotation across
#    run_colocation()'s per-n_fact loop -- already documented above
#    (see the point 1 crash writeup) as redundant even under the OLD
#    design, since this script's own two final save calls already
#    capture everything actually needed, and neither this script nor
#    08_nmf_model_selection.py ever reads anndata/sp.h5ad. Fixed by
#    patching AnnData.write (NOT write_h5ad -- `write` is an alias
#    assigned to the same function object as write_h5ad at
#    class-definition time, confirmed directly against anndata==0.10.8's
#    own source; run_colocation() calls `sp_data.write(...)`, not
#    `sp_data.write_h5ad(...)`, and reassigning one name doesn't
#    retroactively change what the other points to) so any call whose
#    filename ends in the literal "sp.h5ad" cell2location hardcodes
#    gets this task's own n_fact spliced in first -- every task then
#    writes to a distinct path, with no lock contention at all. See the
#    patch right before the run_colocation() call below.
#
# REWORKED, per explicit user request, to fix both the storage-cost
# tradeoff above AND the per-task runtime cost: this used to call
# adata_vis.write_h5ad() once per (combo, n_fact) task, writing out the
# full base AnnData (X, every original obsm table) redundantly up to
# 21x per combo even though the only thing that actually differed
# between those files was one `.obs` annotation column and one
# `.uns[...]` slot. Dropped entirely -- nothing in this script or
# 08_nmf_model_selection.py ever read AfterNMF.h5ad back in, so no
# information is lost. Replaced with two small, targeted CSV exports
# per (combo, n_fact) task, both pulled straight off the already-fit
# `mod` object (no new computation): `location_factors_df` (per-spot
# factor loadings, already indexed by obs_names/barcode -- confirmed
# via ArchetypalAnalysis.sample2df()) and `cell_type_fractions` (each
# factor's cell-type composition, indexed by var_names) -- see the
# final save block below. CSVs, not another pickle/h5ad, specifically
# so downstream analyses (e.g. joining factor loadings onto a Seurat
# object's @meta.data by barcode) don't need Python/anndata at all --
# matches this repo's established convention for per-spot tables meant
# for R (see 07c_c2l_spot_metadata.py). A third CSV, this combo's own
# (n_fact-independent) spot metadata/coordinates, is written ONCE per
# combo rather than once per task -- see that block, right after the
# region filter below, for why a single designated task (not every
# task, and not a directory-style exist_ok guard) is what makes this
# safe under concurrency.
#
# Per-section spatial PNG plotting -- DISABLED, then RE-ENABLED, per two
# separate explicit user requests. Originally skipped entirely (one
# plotnine figure rendered and saved per Visium section, per task, for
# combos with dozens of sections) via `export_args={'scanpy_coords_name':
# None, ...}` -- run_colocation()'s own spatial-plotting block is gated
# behind `if export_args["scanpy_coords_name"] is not None:` for data
# without scanpy's own `.uns['spatial']` (confirmed directly against
# cell2location/run_colocation.py -- this is the actual branch taken for
# this project's data, confirmed from a real log showing the plotnine/
# `c2l_pl.plot_factor_spatial()` path, not `sc.pl.spatial()`), so passing
# None there disabled it cleanly through the library's own existing API.
# RE-ENABLED after two real full-array runs' sacct data (see jobs/
# 08_nmf.sh's own --time history) showed per-task wall-clock cost
# tracks n_fact itself, not this plotting step -- dropping it hadn't
# actually been the speedup it looked like it might be -- and the user
# wants these plots back to help pick a final n_fact when reviewing
# results. `export_args` below no longer overrides `scanpy_coords_name`
# at all, so run_colocation()'s own "spatial" default applies and this
# block executes again, same plotnine fallback path as before.
#
# Cleaned up from a colleague's stale draft (hardcoded to motor
# cortex/white matter only, with a commented-out alternative
# CoLocatedGroupsSklearnNMF call left in place). Real bugs fixed, both
# confirmed directly against cell2location's own source (not guessed):
# - train_args={'sample_id': 'sample_id', ...} -- run_colocation() never
#   reads a key called "sample_id" at all; it reads "sample_name_col"
#   (confirmed in cell2location/run_colocation.py). As written, this key
#   was silently ignored, and run_colocation() would have fallen back to
#   collapsing every spot onto a single pseudo-sample name when
#   "sample_name_col" isn't given explicitly. Fixed to the real key,
#   pointing at "code" (this project's actual per-Visium-section id
#   column -- "sample_id" doesn't exist in this project's metadata at
#   all).
# - The active ArchetypalAnalysis call never passed model_kwargs, so
#   run_colocation()'s own sklearn-NMF-shaped defaults (init, alpha,
#   nmf_kwd_args) got forwarded into ArchetypalAnalysis.__init__(), which
#   doesn't accept any of them (confirmed directly against
#   cell2location/models/downstream/ArchetypalAnalysis.py's signature) --
#   this would have raised a TypeError before training ever started.
#   ORIGINALLY "fixed" by passing model_kwargs={'random_state': 0}
#   explicitly -- this was NOT actually sufficient, and the real
#   production run of this script crashed with exactly the predicted
#   TypeError ("unexpected keyword argument 'init'") despite that fix
#   being in place. Root cause, confirmed directly against
#   cell2location/run_colocation.py's actual source: run_colocation()
#   builds its model_kwargs as `d_model_kwargs = {"init": "random",
#   "random_state": 0, "nmf_kwd_args": {...}, "alpha": 0.01}` and then
#   does `for k in model_kwargs.keys(): d_model_kwargs[k] =
#   model_kwargs[k]` -- a plain dict UPDATE, not a replacement. Passing
#   model_kwargs={'random_state': 0} only ever overwrote the
#   random_state entry; init/nmf_kwd_args/alpha were always still
#   present in the final dict forwarded to Model(**model_kwargs), no
#   matter what was passed in -- there's no "clear these keys" option in
#   run_colocation()'s own API. Actually fixed below by subclassing
#   ArchetypalAnalysis to absorb and discard those three kwargs
#   specifically, and passing the subclass itself (not the string
#   'ArchetypalAnalysis') as model_name -- run_colocation() accepts
#   either (`Model = getattr(models, model_name) if type(model_name) is
#   str else model_name`), so this bypasses the string lookup entirely
#   without touching the installed library.
# - py_pcha (ArchetypalAnalysis.fit()'s lazily-imported dependency,
#   "please first run `pip install py_pcha`" per its own source) was
#   missing from envs/cell2location.yml entirely -- added there.
#   REAL FAILURE after the _ArchetypalAnalysisCompat fix above got past
#   model creation: ModuleNotFoundError: No module named 'py_pcha', on
#   the actual cluster. This is NOT a gap in envs/cell2location.yml --
#   py_pcha==0.1.3 is already pinned there (confirmed by reading the
#   committed file directly) -- it means the conda env actually
#   installed at /projects/b1169/boles/als_cns_visium/envs/cell2location
#   predates that pin and was never rebuilt from the updated yml. Fix is
#   operational, not a code change: with that env active,
#   `pip install py_pcha==0.1.3` installs just the missing package
#   without a full env rebuild.
# - mod.plot_cell_type_loadings(**export_args["plot_cell_type_loadings_
#   kwargs"]) -- called unconditionally by run_colocation() (NOT wrapped
#   in a try/except, unlike its mod.plot_posterior_mu_vs_data() and
#   spatial-plotting calls) right after mod.print_gene_loadings(). This
#   method is NOT defined on ArchetypalAnalysis or its BaseModel parent
#   at all -- confirmed by grepping the entire installed cell2location
#   package -- it only exists on CoLocatedGroupsSklearnNMF, the model
#   run_colocation() was originally written around. Would have raised
#   AttributeError: 'ArchetypalAnalysis' object has no attribute
#   'plot_cell_type_loadings', likely after a long, expensive run
#   through fit()/evaluate_stability()/sample_posterior() for every
#   n_fact value in train_args['n_fact'] (5 through 19). Fixed by giving
#   _ArchetypalAnalysisCompat the same method CoLocatedGroupsSklearnNMF
#   defines (confirmed by reading its implementation directly) -- it's a
#   thin wrapper around self.plot_gene_loadings() (inherited from
#   BaseModel, which ArchetypalAnalysis also inherits) over
#   self.var_names_read/self.fact_filt/self.cell_type_fractions, all of
#   which ArchetypalAnalysis instances already have correctly populated
#   by the time run_colocation() reaches this call (self.cell_type_
#   fractions specifically is set by mod.sample2df(), called just
#   before) -- so the exact same implementation works unchanged.
# - Read path fixed to match where 07b_c2l.py actually saves
#   adata_vis_after.h5ad (results/07_c2l/<tissue>/, no adata_objects/
#   subfolder) -- the draft read from a .../adata_objects/
#   adata_vis_after.h5ad path that 07b's own save call never wrote to,
#   confirmed by comparing the two scripts directly.
#
# Dropped the commented-out CoLocatedGroupsSklearnNMF alternative (dead
# code -- ArchetypalAnalysis is the one actually invoked, per the user)
# and the draft's unused flax/squidpy/anndata-adjacent imports this
# script never calls directly.
#
# LABEL_SET: 07a/07b now each run per (tissue, label set) combo (two
# scRNAseq annotation columns, "discrete" and "microglia_subtypes" --
# see 07a_c2l.py's header), so results/07_c2l/<tissue>/ no longer
# exists as a path at all -- it's results/07_c2l/<tissue>_<label_set>/.
# This script was originally only asked to split 4 ways by (tissue,
# region), now 6 with the whole-tissue combos above -- either way it
# needs ONE label set's cell-type abundances to run NMF on. Originally
# run against "microglia_subtypes"; now switched to "discrete", per
# explicit user request.
#
# REWORKED, per explicit user request, so switching LABEL_SET doesn't
# silently overwrite a previous run's output: data_dir/results_folder
# below are now namespaced by LABEL_SET (data/08_nmf/<label_set>/,
# results/08_nmf/<label_set>/<combo>/) -- previously neither path
# depended on LABEL_SET at all, even though the input file read just
# above always has, so flipping this constant and rerunning would have
# landed "discrete"'s entire output (CSVs, pickled models, every
# run_colocation()-generated plot) directly on top of the already-
# completed "microglia_subtypes" run at the exact same paths. The
# existing "microglia_subtypes" results on disk are left completely
# untouched by this change -- they simply live one directory level up
# from where they used to (confirmed nothing else in this repo reads
# data/08_nmf/ or results/08_nmf/ by a hardcoded, label-set-unaware
# path -- 08_nmf_model_selection.py is the only such reader, and it's
# reworked the same way, with the same LABEL_SET constant, in lockstep
# with this one).
#
# Directory rework, per explicit user request ("I hate the way Thomas
# saved data... I don't want many nested folders"): 07b_c2l.py's
# adata_vis_after.h5ad now lives under data/07_c2l/ (combo-prefixed),
# not results/07_c2l/<combo>/ -- see that script's header. This
# script's own data objects (AfterNMF_<combo>.h5ad, nmf_res_<combo>.pkl)
# move the same way, to data/08_nmf/. The results/08_nmf/<combo>/ folder
# passed below as export_args={'path': ...} keeps whatever internal
# subfolder structure (stability_plots/, predictive_accuracy/,
# factor_markers/, etc.) cell2location's own run_colocation() builds --
# confirmed directly against cell2location/run_colocation.py that this
# nesting is baked into the library's own export logic, not something
# this script controls, so it's left alone rather than fought.
#
# Real crash found after a full production run completed all 15 n_fact
# values (5 through 19) -- training/stability-eval/posterior-sampling/
# saving/plotting all succeeded for every single one, confirming every
# fix above this holds -- then run_colocation() itself crashed on its
# very last line, after the whole per-n_fact loop had already finished:
# `TypeError: Scalar datasets don't support chunk/filter options`,
# writing key 'SSE' to /uns/mod_coloc_n_fact5/post_sample_means, from
# `sp_data.write(filename=f"{save_path}sp.h5ad", compression="gzip")`
# (confirmed the only `compression=` write call anywhere in
# cell2location/run_colocation.py). Root cause: ArchetypalAnalysis.fit()
# stores PCHA's "SSE" value as a 0-dimensional (scalar) numpy array in
# self.samples["post_sample_means"] -- h5py simply does not support
# chunking/compression on scalar datasets (a well-known h5py limitation,
# not a cell2location-specific bug), and run_colocation() unconditionally
# passes compression="gzip" to this one internal write with no way to
# turn it off from the caller's side. Since this happens on the very
# last line of the function (after every n_fact value's real work,
# including each one's own already-pickled model_n_fact<n>.p, is already
# safely on disk), the only thing actually lost by this crash is
# run_colocation()'s own redundant combined results/.../anndata/sp.h5ad
# summary AND, critically, this script's own two final save calls below
# (data/08_nmf/<combo>_AfterNMF.h5ad, <combo>_nmf_res.pkl) -- since the
# exception propagates out of run_colocation() before it can `return
# res_dict, sp_data`, this script's own save calls never run either.
# Fixed with a narrow monkeypatch on h5py.Group.create_dataset (not on
# anything inside cell2location or anndata, so it's agnostic to both
# libraries' own internals) that drops compression/chunking kwargs
# specifically when the data being written is scalar, and behaves
# identically otherwise -- this is the standard workaround for this
# exact, well-known h5py limitation.

import os
import sys
import pickle
import numpy as np
import scanpy as sc
import anndata as ad
import h5py
from cell2location import run_colocation
from cell2location.models.downstream import ArchetypalAnalysis as _ArchetypalAnalysis

sys.stdout.reconfigure(line_buffering=True)

os.chdir("/projects/b1169/boles/als_cns_visium")

# See header note above. Scalar (0-d) datasets can't be chunked/
# compressed in h5py -- strip those kwargs only when they'd actually
# trigger that error, otherwise defer to h5py's normal behavior.
_orig_create_dataset = h5py.Group.create_dataset


def _create_dataset_allow_scalars(self, name, shape=None, dtype=None, data=None, **kwds):
    is_scalar = shape == () or (data is not None and np.asarray(data).shape == ())
    if is_scalar:
        for key in ("compression", "compression_opts", "chunks", "shuffle", "fletcher32", "scaleoffset"):
            kwds.pop(key, None)
    return _orig_create_dataset(self, name, shape=shape, dtype=dtype, data=data, **kwds)


h5py.Group.create_dataset = _create_dataset_allow_scalars


# Absorbs and discards run_colocation()'s own hardcoded sklearn-NMF-shaped
# model_kwargs defaults (init, nmf_kwd_args, alpha) that
# ArchetypalAnalysis.__init__() doesn't accept -- see header note above
# for why model_kwargs={'random_state': 0} alone isn't enough to avoid
# them.
#
# This class's __name__/__qualname__ were originally overridden to
# "ArchetypalAnalysis" purely so run_colocation()'s own run_name/
# path_name construction (which embeds mod.__class__.__name__) wouldn't
# change the exported folder names. REAL BUG this caused, found on the
# actual cluster once training/stability-eval/posterior-sampling/
# plot_cell_type_loadings (the fix above) all succeeded:
# _pickle.PicklingError: Can't pickle <class '__main__.ArchetypalAnalysis'>:
# attribute lookup ArchetypalAnalysis on __main__ failed, at
# run_colocation()'s own `pickle.dump(res_dict_1, ...)` call (res_dict_1
# includes the trained `mod` object itself). Root cause: Python's pickle
# module identifies a class by (module, __qualname__) and reconstructs
# it on load via getattr(sys.modules[module], qualname) -- it does NOT
# store the class object itself. Overriding __qualname__ to
# "ArchetypalAnalysis" made pickle look for an attribute literally named
# "ArchetypalAnalysis" on the __main__ module, which doesn't exist (this
# class is bound to the name _ArchetypalAnalysisCompat in this script's
# own namespace) -- so EVERY save of a trained model (including this
# script's own final nmf_res_<combo>.pkl, not just run_colocation()'s
# internal model_n_fact*.p files) would have failed to pickle. Fixed by
# dropping the __name__/__qualname__ override entirely: pickling now
# correctly resolves __main__._ArchetypalAnalysisCompat, and the only
# cost is a purely cosmetic one -- exported folder/file names and the
# model_name field inside saved results now read
# "_ArchetypalAnalysisCompat_..." instead of "ArchetypalAnalysis_...".
# Correctness (pickling actually working at all) matters far more than
# that cosmetic naming, so this was not worth re-attempting cleverly.
#
# A further real bug found on the same cluster once the pickling fix
# above let a run actually get through one full n_fact iteration (model
# creation, 5x training restart, stability eval, posterior sampling,
# saving, and even plot_cell_type_loadings/the spatial plots once
# plotnine was installed -- confirming every fix above this one holds):
# run_colocation() itself crashed with KeyError: 'run_time', confirmed
# NOT caused by anything in this script -- see the verbose=False
# comment at the run_colocation() call below for the exact root cause
# (a genuine typo in run_colocation()'s own source, present for ANY
# model_name whenever verbose=True) and why verbose=False is the fix.

class _ArchetypalAnalysisCompat(_ArchetypalAnalysis):
    def __init__(self, *args, init=None, nmf_kwd_args=None, alpha=None, **kwargs):
        super().__init__(*args, **kwargs)

    # Copied verbatim from CoLocatedGroupsSklearnNMF.plot_cell_type_loadings()
    # (cell2location/models/downstream/CoLocatedGroupsSklearnNMF.py) --
    # ArchetypalAnalysis doesn't define this method itself, but has every
    # attribute this implementation needs already in the right state by
    # the time run_colocation() calls it. See header note above.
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


# Which 07a/07b label-set combo this reads cell-type abundances from,
# and which output paths below are namespaced by -- confirmed with the
# user, see header note above. Switching this back to
# "microglia_subtypes" (or any other label set 07a/07b produces) is
# safe to do later without touching anything on disk from this run.
LABEL_SET = "microglia_subtypes"

# (tissue, region) combos -- "mcx"/"sc" tissue codes match
# 04_spot_annotation.R's own tissue values. "whole" isn't a real
# `region` value -- it's this script's own label for "don't split
# GM/WM apart", handled specially in the filter step below. The 4
# per-compartment combos (mcx/sc x GM/WM) that used to sit alongside
# these 2 were dropped entirely per explicit user request -- see header
# note above.
COMBOS = [
    ("mcx", "whole"), ("sc", "whole"),
]

# n_fact sweep -- widened from 5-19 (15 values) to 5-25 (21 values) per
# explicit user request. See header note above: each value is now its
# own SLURM array task rather than one more iteration of an internal
# sequential loop.
N_FACT_VALUES = list(range(5, 26))

# One task per (combo, n_fact) pair -- combo-major ordering (all of one
# combo's n_fact values are contiguous array indices) purely for
# readable log/job-name grouping; has no effect on correctness, since
# every task is fully independent and reads/writes nothing any other
# task does.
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
# Both namespaced by LABEL_SET -- see header note above for why.
data_dir = f"data/08_nmf/{LABEL_SET}/"
results_folder = f"results/08_nmf/{LABEL_SET}/{combo}/"
os.makedirs(data_dir, exist_ok=True)
os.makedirs(results_folder, exist_ok=True)

adata_vis = sc.read_h5ad(f"{input_dir}{tissue}_{LABEL_SET}_adata_vis_after.h5ad")

if region == "whole":
    adata_vis = adata_vis[adata_vis.obs['region'].isin(["GM", "WM"])].copy()
else:
    adata_vis = adata_vis[adata_vis.obs['region'] == region].copy()

# adata_vis.layers carries one full (n_spots x n_genes) dense expected-
# expression matrix PER CELL TYPE -- 07b_c2l.py's own save step (see
# that script's header: `for i, n in enumerate(mod.factor_names_):
# adata_vis.layers[n] = expected_dict['mu'][i]`). This is the exact
# same per-cell-type dense-layer bloat 07c_c2l_spot_metadata.py already
# had to work around (via a careful partial h5py read) to avoid a real
# OOM -- confirmed nothing here reads it either: run_colocation()'s own
# archetype math only touches obsm['q05_cell_abundance_w_sf'], and
# nothing in this script or 08_nmf_model_selection.py ever looks at
# .layers. Dropped before run_colocation() is called at all, for two
# real, confirmed reasons, not just tidiness:
# 1. A real production crash, confirmed from actual cluster logs across
#    multiple (combo, n_fact) tasks: run_colocation()'s very last line,
#    sp_data.write(filename=f"{save_path}sp.h5ad", compression="gzip"),
#    raised KeyError: "Unable to synchronously open object (object
#    '<cell type>' doesn't exist)" while serializing .layers -- a
#    DIFFERENT cell type on every failing task (Endothelial cell,
#    Microglia, Oligodendrocyte, confirmed from 3 separate logs for the
#    sc_whole/discrete combo, which has 20 cell types here), not the
#    same one each time. That rules out a deterministic bug tied to one
#    specific layer or a stale leftover file from an earlier timed-out
#    attempt (either of those would fail consistently, not on an
#    essentially arbitrary key each run) -- this is far more consistent
#    with resource exhaustion partway through gzip-compressing and
#    flushing ~20 separate multi-GB dense arrays (181,989 spots x
#    n_genes each, for this combo) in one write call, non-
#    deterministically. Since the exception propagates out of
#    run_colocation() before it returns res_dict, this crash was ALSO
#    silently losing this script's own two CSV writes + pickle dump
#    below for every task that hit it, on top of the (already
#    documented as redundant/unread) sp*.h5ad file itself.
# 2. Even on tasks that didn't crash, writing ~20 full gene-expression-
#    sized dense matrices with gzip compression, for every single one
#    of the 42 (combo, n_fact) tasks, is pure wasted I/O/memory time on
#    data nothing downstream uses -- a likely real contributor to the
#    much-higher-than-estimated per-task wall-clock time (see
#    jobs/08_nmf.sh's own --time history), on top of the separate,
#    genuine n_fact-driven cost increase in run_colocation()'s own
#    archetype-fitting work (confirmed from sacct: elapsed time climbs
#    steeply and real-ly with n_fact, independent of this bug).
for _layer_key in list(adata_vis.layers.keys()):
    del adata_vis.layers[_layer_key]

# This combo's own spot metadata (code/sample/tissue/region/group/...,
# whatever 06a/06b carried through to this point, plus spatial
# coordinates if present) -- the per-spot context needed to make sense
# of the per-n_fact factor-loading CSVs below (e.g. joining them onto
# a Seurat object by barcode downstream). Written as ONE file per
# combo, not per (combo, n_fact) task, since this is identical across
# every n_fact value for a combo (it's computed entirely from the
# filter above, before run_colocation() or n_fact enters the picture
# at all) -- writing it from all 21 n_fact tasks would just reintroduce
# the same kind of redundant-write problem AfterNMF.h5ad had. Guarded
# by `n_fact == N_FACT_VALUES[0]` (a fixed, deterministic choice, not a
# `if not os.path.exists(...)` check) specifically so this is never a
# race: exactly one task per combo ever attempts this write, full
# stop, rather than relying on exist_ok-style idempotence the way the
# directory-creation fix below does (that approach doesn't extend
# cleanly to a plain CSV write, which has no equivalent safe-under-
# concurrency flag).
if n_fact == N_FACT_VALUES[0]:
    base_meta = adata_vis.obs.copy()
    if "spatial" in adata_vis.obsm:
        base_meta["spatial_x"] = adata_vis.obsm["spatial"][:, 0]
        base_meta["spatial_y"] = adata_vis.obsm["spatial"][:, 1]
    base_meta.to_csv(f"{results_folder}base_spot_metadata.csv", index=True)

# Pre-create run_colocation()'s own per-combo output directory tree
# before calling it -- see header note above (point 2) for why this is
# now a real race that needs handling, not present under the old
# one-task-per-combo design. path_name is reconstructed exactly as
# run_colocation() builds it internally (confirmed directly against
# cell2location/run_colocation.py): the model class name
# ("_ArchetypalAnalysisCompat", unchanged since the __name__/__qualname__
# override was deliberately dropped -- see the pickling bug note above
# the class definition) plus n_obs/n_var, both of which are plain data
# dimensions derivable straight from the already-filtered adata_vis
# without needing to instantiate a model -- confirmed against
# cell2location/models/base/base_model.py's BaseModel.__init__(), which
# sets self.n_obs/self.n_var from X_data.shape, and X_data itself is just
# sp_data.obsm[train_args['cell_abundance_obsm']].values, read verbatim
# (same default key, not overridden in this script's train_args below).
# Both n_obs and n_var are identical across every n_fact task for this
# same combo, so this path_name matches exactly what every other
# concurrent task for this combo will also compute and pre-create --
# os.makedirs(..., exist_ok=True) is safe under that concurrency (it's a
# try/except around the actual mkdir syscall, not a check-then-act
# race), so by the time run_colocation() reaches its own internal
# `if not os.path.exists(path): os.makedirs(...)` checks, they already
# exist and it skips straight past its own non-exist_ok creation calls.
cell_abundance_obsm = "q05_cell_abundance_w_sf"  # run_colocation()'s own train_args default -- not overridden below
n_obs_combo = adata_vis.obsm[cell_abundance_obsm].shape[0]
n_var_combo = adata_vis.obsm[cell_abundance_obsm].shape[1]
path_name = f"_ArchetypalAnalysisCompat_{n_obs_combo}locations_{n_var_combo}factors"
combo_run_path = f"{results_folder}{path_name}/"
# "spatial" RESTORED to this list -- previously dropped while spatial
# plotting was disabled (scanpy_coords_name=None meant run_colocation()
# never reached the code path that creates/writes into it, so there was
# nothing to race on). Now that spatial plotting is re-enabled (see the
# export_args comment at the run_colocation() call below), the original
# directory-creation race this whole pre-creation block exists to fix
# (point 2 in the header's "Three new correctness issues" writeup --
# run_colocation()'s own os.makedirs() calls for its per-combo
# subdirectory tree have no exist_ok=True) applies to this subfolder
# again too, same as the other 8.
for _sub in ("stability_plots", "predictive_accuracy", "factor_markers",
             "location_factors_mean", "cell_type_fractions_mean",
             "cell_type_fractions_heatmap", "models", "anndata", "spatial"):
    os.makedirs(f"{combo_run_path}{_sub}/", exist_ok=True)

# See header note above (point 3) -- a real production run hit this on
# EVERY task: run_colocation()'s own final sp_data.write(filename=
# f"{save_path}sp.h5ad", ...) call shares the exact same path across
# every n_fact task for this combo, which is a genuine HDF5 write-lock
# conflict under real concurrency, not a benign race. Redirect that one
# hardcoded filename to a per-n_fact-unique one instead -- this file is
# already documented as redundant (neither this script nor
# 08_nmf_model_selection.py reads it), so uniquifying rather than
# losing it is a free, conservative fix.
_orig_adata_write = ad.AnnData.write


def _write_unique_sp_h5ad(self, filename=None, *args, **kwargs):
    if filename is not None and str(filename).endswith("sp.h5ad"):
        filename = str(filename)[:-len("sp.h5ad")] + f"sp_n_fact{n_fact}.h5ad"
    return _orig_adata_write(self, filename, *args, **kwargs)


ad.AnnData.write = _write_unique_sp_h5ad

res_dict, adata_vis = run_colocation(
    adata_vis,
    model_name=_ArchetypalAnalysisCompat,
    # verbose=False, not True -- see header note above. This is a real,
    # confirmed bug in run_colocation() itself, unrelated to anything in
    # this script: with verbose=True, right after finishing each n_fact
    # value's full pipeline (training/stability-eval/posterior-sampling/
    # saving/plotting) it does `print("### Done ### - time " +
    # res_dict["run_time"])`, but res_dict (keyed by f"n_fact{n}") never
    # has a top-level "run_time" key at all -- only the per-n_fact
    # res_dict_1 dict stored at res_dict[f"n_fact{n}"] does. This raises
    # KeyError: 'run_time' unconditionally on the FIRST n_fact value
    # processed, for ANY model_name -- still relevant even though this
    # script now only ever passes a single-element n_fact list (below).
    verbose=False,
    train_args={
        'n_fact': [n_fact],          # single value -- this task's own n_fact; see header note above
        'sample_name_col': 'code',   # per-Visium-section id -- see header note above
        'n_iter': 5000,
        'random_state': 0
    },
    # ArchetypalAnalysis only accepts random_state/pcha_kwd_args (not
    # run_colocation()'s own sklearn-NMF-shaped defaults) -- see header
    # note above for why model_kwargs alone can't filter those out, and
    # why _ArchetypalAnalysisCompat (passed as model_name above) is the
    # actual fix.
    model_kwargs={'random_state': 0},
    # plot_extension: png, not run_colocation()'s own "pdf" default, per
    # explicit user request -- covers every plot this call still
    # produces (cell_type_factors/location_factors stability plots,
    # data_vs_posterior_mean, the cell_type_fractions_heatmap).
    # scanpy_coords_name LEFT AT run_colocation()'s own "spatial" default
    # (not overridden to None) -- RE-ENABLED, per explicit user request,
    # after the per-(combo, n_fact) task redesign's real elapsed times
    # (confirmed via sacct, see jobs/08_nmf.sh's own --time history)
    # showed this per-section spatial plotting wasn't actually the
    # driver of per-task wall-clock cost -- that cost tracks n_fact
    # itself, not this plotting step -- and the user wants the plots
    # back to help pick a final n_fact. See header note above for the
    # full history of this toggle (disabled once, now re-enabled).
    export_args={'path': results_folder, 'plot_extension': 'png'}
)

# adata_vis (the second item run_colocation() returns) is intentionally
# never saved -- see the REWORKED header note above. Everything this
# script or anything downstream actually needs comes straight off the
# trained model instead.
mod = res_dict[f"n_fact{n_fact}"]["mod"]

# Per-spot factor loadings -- already indexed by obs_names/barcode
# (confirmed via ArchetypalAnalysis.sample2df()), so this joins
# directly onto base_spot_metadata.csv above, or onto a Seurat
# object's @meta.data, by barcode with no reindexing. Column names are
# cleaned up the same way run_colocation() itself already cleans up
# cell_type_fractions' columns below (stripping the redundant
# "mean_<node_name>" prefix sample2df() leaves on this one but not on
# cell_type_fractions) -- confirmed cell_type_fractions' own renaming
# happens inside run_colocation() itself, before this point, but
# location_factors_df's never does.
location_factors = mod.location_factors_df.copy()
location_factors.columns = location_factors.columns.str.replace("mean_nUMI_factors", "", regex=False)
location_factors.to_csv(f"{results_folder}n_fact{n_fact}_location_factors.csv", index=True)

# Each factor's cell-type composition -- indexed by var_names (cell
# type), columns already cleaned up by run_colocation() itself (see
# above).
mod.cell_type_fractions.to_csv(f"{results_folder}n_fact{n_fact}_cell_type_fractions.csv", index=True)

# Filename keyed on n_fact as well as combo -- required now that many
# n_fact tasks share a combo; see header note above (point 1) for the
# output-collision bug this redesign would otherwise have introduced.
# Still needed alongside the two CSVs above: 08_nmf_model_selection.py
# (and any other downstream reanalysis needing the trained model
# itself -- restart-level results, SSE/varexpl, raw X_data, etc., none
# of which the two CSVs above carry) reads this, not them.
with open(f"{data_dir}{combo}_n_fact{n_fact}_nmf_res.pkl", "wb") as f:
    pickle.dump(res_dict, f)

print(f"INFO: Done ({combo}, n_fact={n_fact})")
