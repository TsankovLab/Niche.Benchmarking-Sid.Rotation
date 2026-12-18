""" -.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.-.

* File Name : nichecompass_niches.py

* Description : Find de-novo spatial niches with NicheCompass
                 (https://github.com/Lotfollahi-lab/nichecompass). Pure
                 python (graph attention VGAE), runs entirely in the `split`
                 conda env alongside cellcharter and the R side used by
                 banksy_niches.R.

                 Unlike CellCharter/BANKSY, which cluster a
                 (spatially-smoothed) gene expression / PCA embedding,
                 NicheCompass encodes each cell's expression + its spatial
                 neighbors' expression through a graph attention
                 variational autoencoder constrained to ligand-receptor
                 "gene programs" (from OmniPath), then clusters the
                 resulting interpretable latent space (Leiden) to get
                 niches. `--target-col` is, as in the other niche scripts,
                 only used after clustering to characterize niches by
                 celltype composition -- it is not an input to the model.

                 Cores are passed to squidpy as independent `library_key`
                 groups so the spatial graph never crosses physically
                 distinct sections. With >1 core remaining after filtering,
                 `core_id` is passed to the model as a categorical covariate
                 so the GNN encoder/decoder can integrate across cores.

                 NOTE: figures go to <ROOT>/figures (not the usual
                 results/figures FIG_DIR) and objects go to
                 /sc/arion/scratch/kimg20/working_directory/LUSC_xenium
                 (not the usual results/objects OBJ_DIR) -- deliberate
                 per-pipeline override, not the repo-wide convention.

                 NOTE: the `split` env's torch build (needed for the
                 torch_scatter/torch_sparse wheels torch-geometric/
                 nichecompass depend on) only supports compute capability
                 >=7.5 -- request a100/h100/b200 for GPU jobs, NOT v100
                 (unlike banksy/resolvi, which use a different torch build).

                 Usage:
                 python nichecompass_niches.py --merged-obj merged.h5ad \
                     --resolution 1.0 --n-epochs 100 --flag no_filter \
                     --target-col celltype_high

_._._._._._._._._._._._._._._._._._._._._. """

import sys
sys.path.append('../')      # niche_analysis/
sys.path.append('../../')   # xenium_processing/
sys.path.append('../../../')  # code/

# NOTE: deliberately NOT `from __imports__ import *` / `from utils import *`
# -- same reasoning as banksy_niches.py / cellcharter_niches.py.
from pathlib import Path
from argparse import ArgumentParser

import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import squidpy as sq
import matplotlib.pyplot as plt
import seaborn as sns

# raises the default for any savefig() call that doesn't pass its own dpi=
# (e.g. the library's own generate_enriched_gp_info_plots, which has no dpi
# param) -- explicit dpi= kwargs elsewhere in this script still take priority
plt.rcParams['savefig.dpi'] = 150

from nichecompass.models import NicheCompass
from nichecompass.utils import (extract_gp_dict_from_omnipath_lr_interactions,
                                 extract_gp_dict_from_collectri_tf_network,
                                 extract_gp_dict_from_nichenet_lrt_interactions,
                                 extract_gp_dict_from_mebocost_ms_interactions,
                                 filter_and_combine_gp_dict_gps,
                                 filter_and_combine_gp_dict_gps_v2,
                                 add_gps_from_gp_dict_to_adata,
                                 generate_enriched_gp_info_plots)

from __global_paths__ import *   # ROOT, CACHE_DIR, CELLTYPE_DIR, ...
from __paths__ import *          # MERGED_OBJ_DIR
from __config__ import *
from __custom_helper__ import *  # filter_mdata
from cnmf_gp_utils import load_cnmf_modules, extract_gp_dict_from_cnmf_modules

# per-pipeline override (not the repo-wide OBJ_DIR convention) -- objects go
# to scratch; figures use the standard FIG_DIR (results/figures) from
# __global_paths__
SCRATCH_ROOT = Path('/sc/arion/scratch/kimg20/working_directory/LUSC_xenium')
SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)

# =============================================================================
# CLI
# =============================================================================

parser = ArgumentParser()
parser.add_argument('--merged-obj', help='File name for merged anndata object to load', type=str, required=True)
parser.add_argument('--resolution', help='Leiden clustering resolution used to derive niches from the trained latent space', type=float, required=True)
parser.add_argument('--flag', help='Flag to choose filtering', type=str, required=True)
parser.add_argument('--target-col', help='Celltype column used to characterize niches after clustering '
                                          '(not an input to NicheCompass itself)', type=str, required=True)
parser.add_argument('--n-neighs', help='Number of spatial kNN neighbors for the cell graph', type=int, default=6)
parser.add_argument('--n-epochs', help='Training epochs', type=int, default=100)
parser.add_argument('--n-addon-gp', help='Number of de-novo (addon) gene programs learned alongside the prior '
                                          'OmniPath L-R gene programs', type=int, default=10)
parser.add_argument('--min-genes-per-gp', help='Drop OmniPath L-R gene programs with fewer TOTAL (source+target) genes than this present '
                                                'in the panel', type=int, default=2)
parser.add_argument('--min-source-genes-per-gp', help='Additionally require at least this many SOURCE (ligand) genes present in the panel '
                                                        '(library default is 0 -- a GP could otherwise clear --min-genes-per-gp with all its '
                                                        'genes on one side and none on the other)', type=int, default=0)
parser.add_argument('--min-target-genes-per-gp', help='Additionally require at least this many TARGET (receptor) genes present in the panel '
                                                        '(library default is 0, same reasoning as --min-source-genes-per-gp)', type=int, default=0)
parser.add_argument('--active-gp-thresh-ratio', help='Gene programs with aggregated decoder weight below this '
                                                       'fraction of the max are dropped from the latent space', type=float, default=0.01)
parser.add_argument('--species', help='Species for the OmniPath L-R gene program reference', type=str, default='human')
parser.add_argument('--gp-sources', help='Comma-separated prior gene program sources to combine: omnipath, collectri, '
                                          'nichenet, mebocost, cnmf. Default is omnipath only, matching every existing '
                                          'run in this project -- combining >1 source switches from filter_and_combine_'
                                          'gp_dict_gps to the library\'s multi-source filter_and_combine_gp_dict_gps_v2.',
                    type=str, default='omnipath')
parser.add_argument('--mebocost-dir', help='Directory containing human_metabolite_enzymes.tsv + human_metabolite_'
                                            'sensors.tsv (required if "mebocost" is in --gp-sources)', type=str,
                    default=None)
parser.add_argument('--cnmf-source', help='Path to a cNMF malignant module file (required if "cnmf" is in '
                                           '--gp-sources). Converted to autocrine-style GPs (sources==targets) so '
                                           'they survive filter_and_combine_gp_dict_gps_v2\'s redundancy-drop logic.',
                    type=str, default=None)
parser.add_argument('--cnmf-top-n', help='Max on-panel genes to keep per cNMF module.', type=int, default=50)
parser.add_argument('--cnmf-min-genes-on-panel', help='Drop a cNMF module if fewer than this many of its genes are '
                                                       'on the panel.', type=int, default=5)
parser.add_argument('--cnmf-name-prefix', help='Prefix applied to cNMF module names in the resulting GP names.',
                    type=str, default='cNMF_')
parser.add_argument('--seed', help='Random seed', type=int, default=0)
parser.add_argument('--min-cells-per-core', help='Cores with fewer cells than this are dropped', type=int, default=50)
parser.add_argument('--cat-covariates-embeds-nums', help='Embedding dimensionality for the core_id categorical '
                                                          'covariate. Default (None) lets NicheCompass use one dim '
                                                          'per core (one-hot-sized, e.g. 170) -- set this to learn a '
                                                          'compact continuous embedding of core identity instead.',
                    type=int, default=None)
parser.add_argument('--edge-batch-size', help='Edges per training step. The library default (256) is tuned for '
                                               'tutorial-sized data; bump this way up (e.g. 4096-16384) for '
                                               'full merged objects with millions of cells/edges or training will '
                                               'take forever', type=int, default=256)
parser.add_argument('--node-batch-size', help='Nodes per step for node-level losses. Defaults to None (library '
                                               'derives it from edge_batch_size)', type=int, default=None)
parser.add_argument('--resume-from', help='Path to a previously saved model dir (this script\'s own obj_path/model '
                                           'from a prior run) -- skips model construction + training entirely and '
                                           'loads the trained checkpoint instead. Data loading/filtering/spatial '
                                           'graph/gene programs are still rebuilt (cheap, a few minutes) since '
                                           'NicheCompass.load needs an adata structured identically to what the '
                                           'checkpoint was trained on. Use this to redo Leiden/figures without '
                                           'paying for GNN training again.', type=str, default=None)
parser.add_argument('--run-tag', help='Purely cosmetic suffix appended to obj_path/fig_path (e.g. "lowmem") -- '
                                       'does not affect computation. Use to give a duplicate run (same params, '
                                       'different job resources) its own output dir so it cannot collide with '
                                       'another in-flight run of the same params.', type=str, default='')

args = parser.parse_args()

file_name = args.merged_obj
resolution = args.resolution
flag = args.flag
target_col = args.target_col
n_neighs = args.n_neighs
n_epochs = args.n_epochs
n_addon_gp = args.n_addon_gp
min_genes_per_gp = args.min_genes_per_gp
min_source_genes_per_gp = args.min_source_genes_per_gp
min_target_genes_per_gp = args.min_target_genes_per_gp
active_gp_thresh_ratio = args.active_gp_thresh_ratio
species = args.species
gp_sources = [s.strip() for s in args.gp_sources.split(',') if s.strip()]
mebocost_dir = args.mebocost_dir
seed = args.seed
min_cells_per_core = args.min_cells_per_core
cat_covariates_embeds_nums = args.cat_covariates_embeds_nums
edge_batch_size = args.edge_batch_size
node_batch_size = args.node_batch_size
resume_from = args.resume_from
run_tag = args.run_tag

_gp_sources_suffix = '' if gp_sources == ['omnipath'] else '_' + '-'.join(sorted(gp_sources))
_ep_dir = f'ep{n_epochs}_addon{n_addon_gp}' + (f'_covembed{cat_covariates_embeds_nums}' if cat_covariates_embeds_nums else '') + _gp_sources_suffix
_res_dir = f'res{resolution}' + (f'_{run_tag}' if run_tag else '')
obj_path = SCRATCH_ROOT/'niche_analysis'/'nichecompass'/target_col/flag/f'knn{n_neighs}'/_ep_dir/_res_dir
fig_path = FIG_DIR/'niche_analysis'/'nichecompass'/target_col/flag/f'knn{n_neighs}'/_ep_dir/_res_dir

obj_path.mkdir(parents=True, exist_ok=True)
fig_path.mkdir(parents=True, exist_ok=True)

print(f'resolution: {resolution}, n_epochs: {n_epochs}, n_addon_gp: {n_addon_gp}, n_neighs: {n_neighs}, '
      f'cat_covariates_embeds_nums: {cat_covariates_embeds_nums}, flag: {flag}, target_col: {target_col}, '
      f'min_genes_per_gp: {min_genes_per_gp}, min_source_genes_per_gp: {min_source_genes_per_gp}, '
      f'min_target_genes_per_gp: {min_target_genes_per_gp}')

# =============================================================================
# load + filter
# =============================================================================

mdata = ad.read_h5ad(MERGED_OBJ_DIR/file_name)
mdata = filter_mdata(mdata, flag)

if target_col not in mdata.obs.columns:
    new_col = None
    for core in mdata.obs.core_id.unique():
        df = pd.read_csv(CELLTYPE_DIR/target_col/f'{core}.csv', index_col=0)
        if new_col is None:
            new_col = df.copy()
        else:
            new_col = pd.concat([new_col, df])
    mdata.obs[target_col] = new_col.copy()

core_counts = mdata.obs['core_id'].value_counts()
keep_cores = core_counts[core_counts >= min_cells_per_core].index
dropped = set(mdata.obs['core_id'].unique()) - set(keep_cores)
if dropped:
    print(f'Dropping {len(dropped)} core(s) with < {min_cells_per_core} cells: {sorted(dropped)}')
mdata = mdata[mdata.obs['core_id'].isin(keep_cores)].copy()
mdata.obs['core_id'] = mdata.obs['core_id'].astype(str).astype('category')
n_cores = mdata.obs.core_id.nunique()
print(f'Data loaded... {mdata.shape[0]} cells x {mdata.shape[1]} genes across {n_cores} cores')

# =============================================================================
# preprocessing -- raw counts layer + spatial neighbor graph
# =============================================================================

mdata.layers['counts'] = mdata.X.copy()
sc.pp.normalize_total(mdata)
sc.pp.log1p(mdata)

sq.gr.spatial_neighbors(mdata, library_key='core_id', coord_type='generic', n_neighs=n_neighs)
print('Spatial graph built...')

# =============================================================================
# prior gene programs, restricted to genes on the panel. Single source
# (default: omnipath, matching every existing run) keeps the original
# filter_and_combine_gp_dict_gps path unchanged; combining multiple sources
# switches to the library's own multi-source filter_and_combine_gp_dict_gps_v2
# =============================================================================

_gp_dicts = []
if 'omnipath' in gp_sources:
    omnipath_gp_dict = extract_gp_dict_from_omnipath_lr_interactions(
        species=species,
        plot_gp_gene_count_distributions=False)
    print(f'{len(omnipath_gp_dict)} gene programs retrieved from OmniPath ({species})...')
    _gp_dicts.append(omnipath_gp_dict)
if 'collectri' in gp_sources:
    collectri_gp_dict = extract_gp_dict_from_collectri_tf_network(
        species=species,
        plot_gp_gene_count_distributions=False)
    print(f'{len(collectri_gp_dict)} gene programs retrieved from CollecTRI ({species})...')
    _gp_dicts.append(collectri_gp_dict)
if 'nichenet' in gp_sources:
    nichenet_gp_dict = extract_gp_dict_from_nichenet_lrt_interactions(
        species=species,
        plot_gp_gene_count_distributions=False)
    print(f'{len(nichenet_gp_dict)} gene programs retrieved from NicheNet ({species})...')
    _gp_dicts.append(nichenet_gp_dict)
if 'mebocost' in gp_sources:
    if not mebocost_dir:
        raise ValueError('--mebocost-dir is required when "mebocost" is in --gp-sources')
    mebocost_gp_dict = extract_gp_dict_from_mebocost_ms_interactions(
        species=species,
        dir_path=mebocost_dir,
        plot_gp_gene_count_distributions=False)
    print(f'{len(mebocost_gp_dict)} gene programs retrieved from MEBOCOST ({species})...')
    _gp_dicts.append(mebocost_gp_dict)
if 'cnmf' in gp_sources:
    if not args.cnmf_source:
        raise ValueError('--cnmf-source is required when "cnmf" is in --gp-sources')
    cnmf_modules = load_cnmf_modules(
        source=args.cnmf_source, panel_genes=mdata.var_names,
        top_n=args.cnmf_top_n, min_genes_on_panel=args.cnmf_min_genes_on_panel,
        name_prefix=args.cnmf_name_prefix)
    cnmf_gp_dict = extract_gp_dict_from_cnmf_modules(cnmf_modules)
    print(f'{len(cnmf_gp_dict)} gene programs retrieved from cNMF ({args.cnmf_source})...')
    _gp_dicts.append(cnmf_gp_dict)

_all_gp_keys = [k for d in _gp_dicts for k in d]
_dupe_gp_keys = {k for k in _all_gp_keys if _all_gp_keys.count(k) > 1}
if _dupe_gp_keys:
    raise ValueError(f'Duplicate GP names across gp_sources {gp_sources}: {_dupe_gp_keys}')

if len(_gp_dicts) == 1:
    gp_dict = filter_and_combine_gp_dict_gps(_gp_dicts[0], verbose=False)
else:
    gp_dict = filter_and_combine_gp_dict_gps_v2(_gp_dicts, verbose=False)
print(f'{len(gp_dict)} gene programs after combining sources ({"+".join(gp_sources)}) and filtering overlaps...')

add_gps_from_gp_dict_to_adata(
    gp_dict=gp_dict,
    adata=mdata,
    min_genes_per_gp=min_genes_per_gp,
    min_source_genes_per_gp=min_source_genes_per_gp,
    min_target_genes_per_gp=min_target_genes_per_gp,
    plot_gp_gene_count_distributions=False)
print(f'{len(mdata.uns["nichecompass_gp_names"])} gene programs retained after filtering to panel genes...')

# =============================================================================
# train NicheCompass (graph attention VGAE constrained to L-R gene programs)
# =============================================================================

cat_covariates_keys = ['core_id'] if n_cores > 1 else None
# one embedding-dim entry per cat_covariates_keys entry -- we only ever have
# the single 'core_id' key, so wrap the scalar CLI value into a 1-list
cat_covariates_embeds_nums_arg = (
    [cat_covariates_embeds_nums] if (cat_covariates_embeds_nums and cat_covariates_keys) else None
)

if resume_from:
    model = NicheCompass.load(dir_path=resume_from, adata=mdata, use_cuda=True)
    print(f'Resumed trained model from {resume_from}, skipping training...')
else:
    model = NicheCompass(
        mdata,
        counts_key='counts',
        adj_key='spatial_connectivities',
        cat_covariates_keys=cat_covariates_keys,
        cat_covariates_embeds_nums=cat_covariates_embeds_nums_arg,
        n_addon_gp=n_addon_gp,
        active_gp_thresh_ratio=active_gp_thresh_ratio,
        seed=seed)

    model.train(n_epochs=n_epochs, edge_batch_size=edge_batch_size, node_batch_size=node_batch_size)
    print('Training done...')

    # save immediately after training -- everything below (latent extraction,
    # leiden, plotting) is comparatively cheap and non-essential to have
    # survived a crash; training on a full merged object is not
    model.save(dir_path=str(obj_path/'model'), overwrite=True, save_adata=False)
    print('Model saved...')

latent = model.get_latent_representation(cat_covariates_keys=cat_covariates_keys)
mdata.obsm['nichecompass_latent'] = latent
print(f'Latent representation: {latent.shape[1]} active gene programs')

# train() normally populates this uns key as a side effect during training,
# but NicheCompass.load() (--resume-from path) doesn't -- set it explicitly
# and unconditionally so run_differential_gp_tests works either way
mdata.uns[model.active_gp_names_key_] = model.get_active_gps()

# =============================================================================
# cluster latent space (Leiden) -> niches
# =============================================================================

sc.pp.neighbors(mdata, use_rep='nichecompass_latent', random_state=seed)
# flavor='igraph' is dramatically faster than the legacy leidenalg backend at
# million-cell scale (leidenalg was observed to take multiple hours on the
# full merged object here); igraph requires directed=False + n_iterations=2
# for equivalent behavior (this is also scanpy's own future default)
sc.tl.leiden(mdata, resolution=resolution, key_added='nichecompass_niche', random_state=seed,
             flavor='igraph', n_iterations=2, directed=False)
sc.tl.umap(mdata, random_state=seed)
print('Niches detected...')

mdata.obs[['nichecompass_niche', target_col, 'core_id']].to_csv(obj_path/'obs.csv')
np.save(obj_path/'latent.npy', latent)
# 2D UMAP coords (row-aligned to obs.csv), so downstream scripts (e.g.
# niche_report_card.py's latent-UMAP panel) can reuse this run's own official
# UMAP instead of independently recomputing a fresh one from latent.npy
np.save(obj_path/'umap_coords.npy', mdata.obsm['X_umap'])
print('Niche annotations saved...')

# =============================================================================
# which niche is enriched for which gene program -- official NicheCompass
# differential-testing workflow (log Bayes factor per niche x gene program,
# see model.run_differential_gp_tests docstring). This answers "which niche
# is which program" directly, as opposed to the celltype-composition
# heatmaps below which only characterize niches post-hoc by known celltypes.
# =============================================================================

model.add_active_gp_scores_to_obs()

enriched_gps = model.run_differential_gp_tests(
    cat_key='nichecompass_niche',
    comparison_cats='rest',
    n_sample=10000,
    key_added='nichecompass_differential_gp_test_results',
    seed=seed)
diff_gp_df = mdata.uns['nichecompass_differential_gp_test_results']
diff_gp_df.to_csv(obj_path/'differential_gp_test_results.csv', index=False)
print(f'{len(enriched_gps)} enriched gene programs across niches '
      f'(differential_gp_test_results.csv)...')

def gp_aggregate_sign(model, gp_name):
    # NicheCompass GP embeddings are sign-agnostic by construction (Birk et
    # al. 2025 Methods): a GP's raw latent z can point either way, so
    # "positive log_bayes_factor" doesn't reliably mean "this program's
    # genes are up" -- e.g. S100A9_ligand_receptor_GP has source weight
    # -1.16 (the GP's dominant gene), so niche 23's strongly NEGATIVE raw
    # log_bayes_factor there actually corresponds to S100A9 being ~10x
    # elevated, not depleted. The paper's fix: flip a GP's sign if the
    # aggregated weight of its source genes (or target genes, for GPs with
    # no source side, e.g. addon/de-novo GPs) is negative, so positive
    # always means "this program's defining genes are genuinely elevated".
    imp = model.compute_gp_gene_importances(selected_gp=gp_name)
    if gp_name.startswith('Add-on'):
        agg = imp['gene_weight'].sum()
    else:
        source = imp.loc[imp['gene_entity'] == 'source', 'gene_weight']
        agg = source.sum() if len(source) else imp.loc[imp['gene_entity'] == 'target', 'gene_weight'].sum()
    return 1.0 if agg >= 0 else -1.0

try:
    gp_sign = {gp: gp_aggregate_sign(model, gp) for gp in diff_gp_df['gene_program'].unique()}
    diff_gp_df['gp_sign'] = diff_gp_df['gene_program'].map(gp_sign)
    diff_gp_df['log_bayes_factor_signcorrected'] = diff_gp_df['log_bayes_factor'] * diff_gp_df['gp_sign']
    diff_gp_df['p_h0_signcorrected'] = np.where(diff_gp_df['gp_sign'] > 0, diff_gp_df['p_h0'], diff_gp_df['p_h1'])
    diff_gp_df.to_csv(obj_path/'differential_gp_test_results.csv', index=False)

    # compact niche x top-gene-program summary heatmap (sign-corrected log
    # Bayes factor -- |value| is identical to the raw log_bayes_factor
    # ranking below since sign-flipping doesn't change magnitude)
    top_gps = (diff_gp_df.reindex(diff_gp_df['log_bayes_factor'].abs().sort_values(ascending=False).index)
               ['gene_program'].unique()[:30])
    gp_niche = diff_gp_df[diff_gp_df['gene_program'].isin(top_gps)].pivot_table(
        index='category', columns='gene_program', values='log_bayes_factor_signcorrected', fill_value=0)
    fig = plt.figure(figsize=(max(14, 0.35 * gp_niche.shape[1]), max(6, 0.35 * gp_niche.shape[0])))
    # cmap='RdBu' (not '_r') to match NicheCompass's own generate_enriched_gp_info_plots
    # GP-score panels, which use unreversed RdBu (red = low/negative, blue = high/positive)
    ax = sns.heatmap(gp_niche, cmap='RdBu', center=0)
    ax.tick_params(axis='x', labelsize=6, rotation=90)
    plt.title('Sign-corrected log Bayes factor -- niche enrichment per gene program (top 30)')
    plt.savefig(fig_path/'niche_gene_program_enrichment.png', bbox_inches='tight', dpi=200)
    plt.close(fig)
    print('Niche x gene program heatmap (log Bayes factor) saved...')

    # same comparison on its natural 0-1 scale: p_h0_signcorrected is the
    # posterior probability that this niche's GP score genuinely beats the
    # rest of the tissue (0.5 = no evidence either way, 1 = maximal evidence
    # of enrichment, 0 = maximal evidence of depletion)
    gp_niche_prob = diff_gp_df[diff_gp_df['gene_program'].isin(top_gps)].pivot_table(
        index='category', columns='gene_program', values='p_h0_signcorrected', fill_value=0.5)
    fig = plt.figure(figsize=(max(14, 0.35 * gp_niche_prob.shape[1]), max(6, 0.35 * gp_niche_prob.shape[0])))
    ax = sns.heatmap(gp_niche_prob, cmap='RdBu', center=0.5, vmin=0, vmax=1)
    ax.tick_params(axis='x', labelsize=6, rotation=90)
    plt.title('Sign-corrected posterior probability -- niche enrichment per gene program (top 30)')
    plt.savefig(fig_path/'niche_gene_program_enrichment_probability.png', bbox_inches='tight', dpi=200)
    plt.close(fig)
    print('Niche x gene program heatmap (probability, 0-1 scale) saved...')

    # full-coverage companions to the two heatmaps above -- every gene program
    # and every niche that appears anywhere in diff_gp_df, not just the top 30
    # by |log_bayes_factor|. The top-30 view is a fast at-a-glance summary;
    # this is for when you need the complete picture (e.g. a niche whose only
    # significant program didn't make the top-30 cut is invisible above)
    all_gps = diff_gp_df['gene_program'].unique()
    gp_niche_full = diff_gp_df.pivot_table(
        index='category', columns='gene_program', values='log_bayes_factor_signcorrected', fill_value=0)
    fig = plt.figure(figsize=(max(14, 0.35 * gp_niche_full.shape[1]), max(6, 0.35 * gp_niche_full.shape[0])))
    ax = sns.heatmap(gp_niche_full, cmap='RdBu', center=0)
    ax.tick_params(axis='x', labelsize=5, rotation=90)
    ax.tick_params(axis='y', labelsize=6)
    plt.title(f'Sign-corrected log Bayes factor -- niche enrichment per gene program '
              f'(all {len(all_gps)} programs, all {gp_niche_full.shape[0]} niches)')
    plt.savefig(fig_path/'niche_gene_program_enrichment_full.png', bbox_inches='tight', dpi=200)
    plt.close(fig)
    print('Niche x gene program heatmap (log Bayes factor, full coverage) saved...')

    gp_niche_prob_full = diff_gp_df.pivot_table(
        index='category', columns='gene_program', values='p_h0_signcorrected', fill_value=0.5)
    fig = plt.figure(figsize=(max(14, 0.35 * gp_niche_prob_full.shape[1]), max(6, 0.35 * gp_niche_prob_full.shape[0])))
    ax = sns.heatmap(gp_niche_prob_full, cmap='RdBu', center=0.5, vmin=0, vmax=1)
    ax.tick_params(axis='x', labelsize=5, rotation=90)
    ax.tick_params(axis='y', labelsize=6)
    plt.title(f'Sign-corrected posterior probability -- niche enrichment per gene program '
              f'(all {len(all_gps)} programs, all {gp_niche_prob_full.shape[0]} niches)')
    plt.savefig(fig_path/'niche_gene_program_enrichment_probability_full.png', bbox_inches='tight', dpi=200)
    plt.close(fig)
    print('Niche x gene program heatmap (probability, full coverage) saved...')

    # library's own tutorial info plots: per top-enriched gene program, shows
    # activity across niches, top contributing genes, and spatial expression
    # on the largest core (physical feature space)
    niche_cats = sorted(mdata.obs['nichecompass_niche'].unique(), key=int)
    cat_palette = dict(zip(niche_cats, sns.color_palette('tab20', len(niche_cats)).as_hex()))
    largest_core = mdata.obs['core_id'].value_counts().idxmax()

    generate_enriched_gp_info_plots(
        plot_label='nichecompass_niche',
        model=model,
        sample_key='core_id',
        differential_gp_test_results_key='nichecompass_differential_gp_test_results',
        cat_key='nichecompass_niche',
        cat_palette=cat_palette,
        n_top_enriched_gp_start_idx=0,
        n_top_enriched_gp_end_idx=len(enriched_gps),  # all enriched GPs, not just the top 10
        feature_spaces=['latent', largest_core],
        n_top_genes_per_gp=3,
        save_figs=True,
        figure_folder_path=str(fig_path),
        file_format='png')
    print('Enriched gene program info plots saved...')
except Exception as e:
    # these are bonus/interpretability plots on top of the already-saved
    # model + niche annotations -- don't let a plotting edge case take down
    # a run that took hours of GPU training to reach this point
    print(f'WARNING: enriched gene program plots failed, skipping: {e}')

# =============================================================================
# celltype x niche and niche x sample proportion heatmaps
# (same style as niche_analysis.py / banksy_niches.py / cellcharter_niches.py)
# =============================================================================

col = 'nichecompass_niche'

ctype_niche = pd.crosstab(mdata.obs[target_col], mdata.obs[col])
fig = plt.figure(figsize=(max(10, 0.4 * ctype_niche.shape[1]), max(8, 0.35 * ctype_niche.shape[0])))
sns.heatmap(ctype_niche.div(ctype_niche.sum(axis=0), axis=1), cmap='BuGn')
plt.title(f'{col} ({flag}) -- celltype composition per niche')
plt.savefig(fig_path/f'{col}_celltype_proportion.png', bbox_inches='tight', dpi=200)
plt.close(fig)

niche_sample = pd.crosstab(mdata.obs['core_id'], mdata.obs[col])

fig = plt.figure(figsize=(10, 20))
ax = sns.heatmap(niche_sample.div(niche_sample.sum(axis=1), axis=0), cmap='BuGn')
plt.title(f'{col} normalized by sample ({flag})', fontsize=4)
ax.tick_params(axis='x', labelsize=4)
ax.tick_params(axis='y', labelsize=4)
plt.savefig(fig_path/f'{col}_sample_normed.png', bbox_inches='tight', dpi=200)
plt.close(fig)

fig = plt.figure(figsize=(10, 20))
ax = sns.heatmap(niche_sample.div(niche_sample.sum()), cmap='BuGn')
plt.title(f'{col} normalized by niche ({flag})', fontsize=4)
ax.tick_params(axis='x', labelsize=4)
ax.tick_params(axis='y', labelsize=4)
plt.savefig(fig_path/f'{col}_niche_normed.png', bbox_inches='tight', dpi=200)
plt.close(fig)

print('Heatmaps saved...')

# =============================================================================
# UMAP of the gene-program latent space (sanity check the embedding itself)
# =============================================================================

fig, axes = plt.subplots(1, 2, figsize=(16, 7))
sc.pl.umap(mdata, color=col, ax=axes[0], show=False, title=f'UMAP colored by {col}')
sc.pl.umap(mdata, color=target_col, ax=axes[1], show=False, title=f'UMAP colored by {target_col}')
plt.savefig(fig_path/'umap_latent.png', bbox_inches='tight', dpi=200)
plt.close(fig)

# =============================================================================
# per-core spatial scatter plots colored by niche, all on one grid figure
# (cores live on physically different sections, so each gets its own panel --
# same rationale as cellcharter_niches.py / banksy_niches.R -- but combined
# into a single image with one shared legend instead of 170 separate pngs)
# =============================================================================

niche_cats = sorted(mdata.obs[col].unique(), key=lambda x: int(x))
palette = dict(zip(niche_cats, sns.color_palette('tab20', len(niche_cats))))

cores = list(mdata.obs['core_id'].cat.categories)
ncols = 13
nrows = int(np.ceil(len(cores) / ncols))
fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 2.5, nrows * 2.5))
axes = axes.flatten()

for i, core in enumerate(cores):
    ax = axes[i]
    sub = mdata[mdata.obs['core_id'] == core]
    if sub.shape[0] == 0:
        ax.set_visible(False)
        continue
    coords = sub.obsm['spatial']
    colors = [palette[c] for c in sub.obs[col]]
    ax.scatter(coords[:, 0], coords[:, 1], c=colors, s=1, linewidths=0)
    ax.set_title(core, fontsize=6)
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])

for j in range(len(cores), len(axes)):
    axes[j].set_visible(False)

handles = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=palette[c], markersize=6, label=c)
           for c in niche_cats]
fig.legend(handles=handles, loc='center left', bbox_to_anchor=(1.0, 0.5), fontsize=8, title=col)
fig.suptitle(f'{col} per core ({flag})', fontsize=10)
plt.savefig(fig_path/'all_cores_clusters.png', bbox_inches='tight', dpi=150)
plt.close(fig)

print('Per-core spatial plots saved...')
print('DONE')
