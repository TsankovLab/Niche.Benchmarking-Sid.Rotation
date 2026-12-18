import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def _():
    # Imports
    import scripts.__paths__ as paths
    import os
    import numpy as np
    import pandas as pd
    from tqdm import tqdm
    # import altair as alt
    import anndata as ad
    import vima 
    import torch
    device = 'cuda' if torch.cuda.is_available() else 'mps' if torch.backends.mps.is_available() else 'cpu'
    torch.set_default_device(device)
    return ad, os, paths, pd, torch, tqdm, vima


@app.cell(hide_code=True)
def _(ad, load_all_transcript_locations, paths, separate_vima_inputs):
    # Input Data
    XENIUM_PARQUET_FILES = [
        "/sc/arion/projects/Tsankov_Normal_Lung/Niche.Benchmarking-Sid.Rotation/input_data/output-XETG00189__0033126__Region_1__20250226__190941/transcripts.parquet",
        "/sc/arion/projects/Tsankov_Normal_Lung/Niche.Benchmarking-Sid.Rotation/input_data/output-XETG00189__0033127__Region_1__20250226__190941/transcripts.parquet",
    ]
    root_out_dir = paths.NICHE_RESULTS_DIR / "VIMA"
    core_dir = root_out_dir / "per_core_objects"
    # load the locations of all invididual transcripts
    all_transcript_locations = load_all_transcript_locations(XENIUM_PARQUET_FILES)
    # separate them into files per core for vima input
    adata = ad.read_h5ad(paths.NORMAL_LUNG_AGING_XENIUM_H5AD_PATH)
    per_core_transcript_location_files = separate_vima_inputs(all_transcript_locations = all_transcript_locations, adata = adata, output_dir = core_dir, force_redo = False)
    return adata, per_core_transcript_location_files, root_out_dir


@app.cell
def _():
    # Hyper-params
    global_seed            = 20160617
    n_metamarkers          =  10 # default

    # n_VAE_models           =   3 # test
    # n_epochs               =   3 # test
    # n_dense_epochs         =   3 # test

    n_VAE_models           =  10 # default
    n_epochs               =  10 # default
    n_dense_epochs         =  20 # default

    pixel_size_in_microns  =   5 # suggested by Deqian
    # patch_size_in_pixels   =  10 # suggested by Deqian but vima fails
    patch_size_in_pixels   =  40 # suggested by Deqian
    patch_stride_in_pixels =   5 # suggested by Deqian
    patch_stride_in_pixels =  10 # suggested by Deqian
    n_top_genes_per_sample = 100 # default

    # alternative params since only patch size = 40 works,  # so use that and 
    # adjust stride and pixel size accordingly to get 50x50um patches with stride of 25um (or 50um)
    # pixel_size_in_microns  =   1.25 # so each patch is 50x50um (40 * 1.25 = 50)
    # patch_size_in_pixels   =  40    # only value that works, otherwise get incompatible dimensions? 
    # patch_stride_in_pixels =  20    # so stride is 25x25um (20 * 1.25 = 50)
    # n_top_genes_per_sample =  25    # since pixels are smaller, require fewer valid genes to pass QC

    # force_redo_pca = False
    force_redo_pca = True
    return (
        force_redo_pca,
        global_seed,
        n_VAE_models,
        n_dense_epochs,
        n_epochs,
        n_metamarkers,
        n_top_genes_per_sample,
        patch_size_in_pixels,
        patch_stride_in_pixels,
        pixel_size_in_microns,
    )


@app.cell
def _(
    n_metamarkers,
    n_top_genes_per_sample,
    patch_size_in_pixels,
    patch_stride_in_pixels,
    pixel_size_in_microns,
    root_out_dir,
):
    # Output Paths
    outdir = root_out_dir / f'n.top.genes_{n_top_genes_per_sample}'/ f'pixel.size_{pixel_size_in_microns}' / f'patch.size_{patch_size_in_pixels}' / f'patch.stride_{patch_stride_in_pixels}'
    repname           = f'metamarkers_{n_metamarkers}'
    weights_file      = outdir / 'weights.pt'
    normalization_dir = outdir / 'normalized'
    fingerprints_file = outdir / 'fingerprints.h5ad'
    patch_cell_mapping_tsv = outdir / 'cell_to_patch_mapping.tsv'
    return (
        fingerprints_file,
        normalization_dir,
        outdir,
        patch_cell_mapping_tsv,
        repname,
        weights_file,
    )


@app.cell(hide_code=True)
def _(
    force_redo_pca,
    load_sample,
    n_metamarkers,
    n_top_genes_per_sample,
    os,
    outdir,
    per_core_transcript_location_files,
    pixel_size_in_microns,
    repname,
    vima,
):
    # Pixelize + harmonize all samples
    # avoid redundant computations 
    unfinished_core_files = [x for x in per_core_transcript_location_files if not force_redo_pca or not os.path.isfile(outdir / repname / f'{os.path.basename(x)}'.replace('.parquet', '.nc'))]
    if  len(unfinished_core_files) > 0 or force_redo_pca:
        # load transcript files and rasterize into counts per pixel
        # for xenium use the prepare_xenium(...) function instead of prepare_merfish(...)
        vima.pp.st.prepare_xenium5k(load=load_sample,
                                    filepaths=unfinished_core_files,
                                    outdir=outdir,
                                    pixel_size=pixel_size_in_microns,
                                    n_top_genes_per_sample=n_top_genes_per_sample,
                                    x_col='x_location',
                                    y_col='y_location',
                                    gene_col='feature_name',
        )
        # convert markers to meta-markers
        allpixels_pca, pc_loadings = vima.pp.pca_pixels(outdir, 
                                                        repname,
                                                        nmetamarkers=n_metamarkers)
        # harmonize the meta-markers and write the results
        harmpixels = vima.pp.harmonize(allpixels_pca)
        vima.pp.write_harmonized(outdir, repname, harmpixels)


@app.cell(hide_code=True)
def _(
    global_seed,
    n_VAE_models,
    n_dense_epochs,
    n_epochs,
    outdir,
    patch_size_in_pixels,
    patch_stride_in_pixels,
    repname,
    torch,
    vima,
    weights_file,
):
    # Fit cVAE models from patches
    # read in samples
    vima_samples_pattern = f'{outdir}/{repname}/*.nc'
    print(vima_samples_pattern)
    samples = vima.read_samples(vima_samples_pattern)
    # subset samples for testing
    # samples = {k:v for k,v in samples.items() if k in list(samples.keys())[1:5]}
    # choose initial set patches to train on and a smaller set of denser patches to refine training on
    torch.manual_seed(global_seed)
    # P = vima.PatchCollection(samples)
    P = vima.PatchCollection(samples,
                             patchsize = patch_size_in_pixels,
                             patchstride = patch_stride_in_pixels)
    Pdense = P.refined(max_frac_empty=0.8)
    # initialize models
    models = vima.models.cVAE(P.nmarkers, 
                              P.covariate_sizes,
                              nreps=n_VAE_models)
    # fit models as specified
    # torch.multiprocessing.set_start_method('fork')
    log_all, log_dense = vima.fit(models,
                                  P,
                                  Pdense,
                                  n_epochs_all=n_epochs,
                                  n_epochs_dense=n_dense_epochs,
                                  seed=global_seed,
                                  # all default args
                                  checkpoint_dir=None,
                                  kl_weight=1e-5,
                                  kl_warmup=True,
                                  batch_size=512,
                                  # batch_size=128,
                                  lr=1e-3,
                                  gamma=0.9,
                                  plot_reconstructions=False,
                                  on_epoch_end=None,
                                  deterministic=False)
    torch.save(models.state_dict(), weights_file)
    return P, Pdense


@app.cell(hide_code=True)
def _(P, Pdense, n_VAE_models, vima, weights_file):
    # Compute Patch encodings and add annotations to cell-level data
    # read in model weights and create patch fingerprints
    trained_models = vima.models.cVAE(P.nmarkers,
                                      P.covariate_sizes,
                                      nreps=n_VAE_models,
                                      weights=weights_file)
    # compute latent representation of dense patches using trained cVAE models
    ds = vima.latentreps(trained_models, Pdense)
    # ds = vima.latentreps(trained_models, P)
    return (ds,)


@app.cell(hide_code=True)
def _(
    Pdense,
    adata,
    ds,
    fingerprints_file,
    match_cells_to_patches,
    normalization_dir,
    patch_cell_mapping_tsv,
    paths,
    pd,
    pixel_size_in_microns,
    vima,
):
    # add in patch-level metadata like cell type counts and avg expression, for downstream interpretation
    celltypes_df = pd.read_csv(paths.ALL_CELLTYPES_TSV_FILEPATH, sep='\t').select(['CellID', 'CellType'])
    cell_metadata_df = pd.merge(adata.obs, celltypes_df, left_on='cell_id', right_on='CellID', how='inner')
    ds.obsm['abundances'] = vima.cell_type_counts(cell_metadata_df,
                                                  ds.obs,
                                                  sid_col='core_id',
                                                  celltype_col='CellType',
                                                  x_col='x_centroid',
                                                  y_col='y_centroid',
                                                  pixel_size_microns=pixel_size_in_microns)
    ds.obsm['expr'] = vima.expression_profiles(normalization_dir,  ds.obs)
    # write fingerprints to file
    ds.write_h5ad(fingerprints_file)
    # wrie cell/patch mappings to file
    match_cells_to_patches(adata, Pdense).to_csv(patch_cell_mapping_tsv, sep='\t')


@app.cell
def _(adata, fingerprints_file, vima):
    # association results and average nn graph over all cVAE models
    fp = vima.Fingerprints.read_h5ad(fingerprints_file)
    # fp
    ys = adata.obs.drop_duplicates(subset="core_id").set_index("core_id")["age"]
    donors = adata.obs.drop_duplicates(subset="core_id").set_index("core_id")["donor_id"]
    # ys 
    p, D   = vima.association(fp, ys, 'sid', donorids=donors, return_full=True)  
    # p, D   = vima.association(fp, ys, 'sid', return_full=True)
    vima.v.plot_association(D)

    # fpad.obsm['per_channel_mse']
    # fpad.obsm['X_0'] # patches x 100 matrix, model embeddings of patches?
    # relative abundance of all celltypes per patch
    # fpad.obsm['expr'] # mean? expression of each gene per patch
    # fpad.obsp['connectivities_0'] # patch x patch nn graph
    # fpad.obsp['distances_0'] # patch x patch distances
    return (D,)


@app.cell
def _(D):
    D
    D.obs
    # D.uns
    # D.obsm['X_umap'] # UMAP of patches
    # D.obsm['permodel_mncorrs'] # patch x model matrix of scores?
    # D.obsp['connectivities']


@app.cell
def _(D, outdir):
    patch_metadata_filepath = outdir / 'patch_metadata.tsv'
    D.obs.to_csv(patch_metadata_filepath, sep='\t') 
    patch_abudances_filepath = outdir / 'patch_celltype_frequencies.tsv'
    D.obsm['abundances'].to_csv(patch_abudances_filepath, sep='\t') 
    # D.obsm['X_umap']


@app.cell(hide_code=True)
def _(os, pd, tqdm):
    # Helper Functions
    def read_vima_input(parquet_filepath):
        return pd.read_parquet(
            parquet_filepath,
            filters=[('cell_id', '!=', 'UNASSIGNED')]
        )


    def  load_all_transcript_locations(file_list):
        return pd.concat([read_vima_input(parquet_filepath) for parquet_filepath in file_list], ignore_index=True)


    def make_vima_input_per_core(core_id,
                                 adata,
                                 all_transcript_locations):
        core_cell_ids = adata.obs[adata.obs.core_id == core_id].index
        mask = all_transcript_locations['cell_id'].isin(core_cell_ids)
        core_transcripts = all_transcript_locations[mask]
        return core_transcripts


    def separate_vima_inputs(all_transcript_locations,
                             adata, 
                             output_dir,
                             force_redo = False):
        output_dir.mkdir(parents=True, exist_ok=True)
        core_ids = adata.obs['core_id'].dropna().unique()
        core_files = []
        # For each individual sample (core) 
        for i, core_id in enumerate(core_ids):
            path = output_dir / f"{core_id}.parquet"
            if not path.exists() or force_redo:
                # save core-specific data to its own file 
                make_vima_input_per_core(core_id, adata, all_transcript_locations).to_parquet(path)
            core_files.append(str(path))
        return core_files


    def load_sample(path):
        core_id = os.path.basename(path).replace('.parquet', '')
        result = pd.read_parquet(path)
        return core_id, result


    def match_cells_to_patches(adata, patch_collection, sid_column = 'core_id'):
        # ------------------------------------------------------------------
        # Prepare patch metadata and a fast lookup table
        meta = patch_collection.meta.reset_index(drop=True)   # linear index == patch_id
        # ------------------------------------------------------------------
        # Extract cell information (using the new column names)
        sub_adata  = adata.obs[adata.obs[sid_column].isin(meta.sid.values)]
        patch_sids = sub_adata[sid_column]
        cell_ids   = sub_adata.index.values
        xs         = sub_adata["x_centroid"].values
        ys         = sub_adata["y_centroid"].values

        #  Snap each centroid to the grid defined by `stride` and look it up
        matches = [] # list of rows that will become the output DataFrame
        for cid, sid, cx, cy in tqdm(zip(cell_ids, patch_sids, xs, ys),
                                     total=len(cell_ids),
                                     desc="assigning cells to patches"):
            # print(cid, sid, cx, cy)
            # find which row is a patch containing the cell
            patches_containing_cell = meta[
                (meta.sid == sid) &
                (meta.x_microns >= cx) &
                (meta.x_microns <= cx + meta.patchsize) &
                (meta.y_microns >= cy) &
                (meta.y_microns <= cy + meta.patchsize)
            ].assign(
                cell_id         = cid,
                cell_x_centroid = cx,
                cell_y_centroid = cy,
            )
            matches.append(patches_containing_cell)
        return pd.concat(matches)



    return (
        load_all_transcript_locations,
        load_sample,
        match_cells_to_patches,
        separate_vima_inputs,
    )


if __name__ == "__main__":
    app.run()
