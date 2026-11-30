import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", layout_file="layouts/umaps.grid.json")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _():
    # Import scripts into notebooks
    import scripts.utils as dut
    import scripts.__config__ as cfg
    import scripts.__paths__ as paths
    # Import everything else
    import anndata as ad
    import scanpy as sc
    import squidpy as sq
    import numpy as np
    import pandas as pd
    import polars as pl
    import dpyr as dp
    from dpyr import col, from_pandas, row_number
    import altair as alt
    # import importlib
    # importlib.reload(dut)
    return ad, alt, cfg, col, dp, dut, np, paths, pd, pl, sc, sq


@app.cell
def _(col, dp, paths, pl):
    banksy_plot_df = (
        dp.from_polars(
            pl.read_csv(paths.ALL_BANKSY_LABELS_TSV_FILEPATH, separator='\t')
            .with_columns(
                pl.concat_str(
                    [
                        pl.col("M").cast(pl.String),
                        pl.col("lambda").cast(pl.String),
                        pl.col("kN").cast(pl.String),
                        pl.col("resolution").cast(pl.String),
                    ],
                    separator=".",
                )
                .alias("param_set")
            )
            .with_columns(pl.col("NicheID").cast(pl.String))
        )
        .filter(col.param_set == 'M0.lam0.8.k50.res0.6')
    )
    return (banksy_plot_df,)


@app.cell
def _(ad, banksy_plot_df, col, dp, dut, paths):
    mdata = ad.read_h5ad(paths.NORMAL_LUNG_AGING_XENIUM_H5AD_PATH)
    cell_metadata = (
    # convert mdata per cell data to dpyr tibble
        dp.from_pandas(
            (
                mdata.obs
                .rename_axis("CellID")
                .reset_index()
                .astype({ col: "string" for col in  mdata.obs.select_dtypes(include="category").columns })
            )
        )
        .select(
            # donor info
            col.age,
            col.age_category,
            col.pmi,
            col.sex,
            col.tissue_annotation,
            col.tech,
            col.segmentation_method,
            col.celltype_final,
            # position info
            col.x_centroid,
            col.y_centroid,
            col.cell_area,
            col.nucleus_area,
            # stats
            col.n_counts,
            col.total_counts,
            col.log1p_total_counts,
            col.n_genes,
            col.n_genes_by_counts,
            col.log1p_n_genes_by_counts,
            # QC tats
            col.nucleus_count,
            col.transcript_counts,
            # col.control_probe_counts,
            # col.genomic_control_counts,
            # col.control_codeword_counts,
            # col.unassigned_codeword_counts,
            # col.deprecated_codeword_counts,
            # IDs
            col.CellID,
            col.donor_id,
            col.core_id,
            col.tma_id
        )
        .rename(
            DonorID=col.donor_id,
            CoreID=col.core_id,
            TMAID=col.tma_id,
            CellType_Original=col.celltype_final
        )
        # add banksy labels
        .left_join(
            banksy_plot_df.select(col.CellID, col.NicheID),
            on=[col.CellID]
            # on=[col.CellID, col.CoreID]
        )
        # add updated celltypes from vignesh
        .left_join(
            (
                dut.load_all_celltypes()
                .select(col.CellID, col.CellType)
            ),
            on=[col.CellID]
            # on=[col.CellID, col.CoreID]
        )
    )
    mdata.obs = (
        cell_metadata
        .to_pandas()
        .set_index("CellID", drop=False)
    )
    return (mdata,)


@app.cell
def _(alt, cfg, mdata, mo):
    alt.data_transformers.enable("vegafusion")
    color_variable_options = list(
        set(cfg.PALLETTES.keys()) &
        set(mdata.obs.columns.tolist())
    )
    cfg.PALLETTES['NicheID'] = None

    color_variable_picker = mo.ui.multiselect(
        options=color_variable_options,
        value=['CellType'],
        label="Color Variable",
        max_selections=1
    )
    # check if variable is categorical or continuous
    color_variable_picker
    return (color_variable_picker,)


@app.cell
def _(color_variable_picker, mdata, pd):
    dtype = mdata.obs[color_variable_picker.value].dtypes
    is_color_discrete = (
        isinstance(dtype, pd.CategoricalDtype)
        or pd.api.types.is_string_dtype(dtype)
        or pd.api.types.is_bool_dtype(dtype)
    )
    is_color_numeric = (
        pd.api.types.is_float_dtype(dtype)
        or pd.api.types.is_int64_dtype(dtype)
        or pd.api.types.is_object_dtype(dtype)
    )
    is_color_categorical = is_color_discrete and not is_color_numeric
    return (is_color_categorical,)


@app.cell
def _(cfg, color_variable_picker, is_color_categorical, mdata, sc):
    # if color variable (legend) is discrete, move to top
    if is_color_categorical:
        # make umap
        umap_fig = sc.pl.umap(
            mdata,
            color=color_variable_picker.value,
            size=1.5,
            palette=cfg.PALLETTES[color_variable_picker.value[0]],
            legend_loc='upper center',
            # legend_loc=None,
            return_fig=True
        )
        # Keep Scanpy's color/category handles and labels
        umap_ax = umap_fig.axes[0]
        umap_ax.legend(
            handles=umap_ax.get_legend().legend_handles,
            labels=[t.get_text() for t in umap_ax.get_legend().get_texts()],
            ncols=1, # choose the number that fits
            loc="lower center",
            bbox_to_anchor=(0.5, 1.04), # centered just above the plot
            frameon=False,
            # borderaxespad=0,
        )
        # Put legend above figure
        umap_fig.subplots_adjust(top=0.80)
        umap_fig.set_size_inches(6, 6, forward=True)
    # if legend is a continuous colorbar, plot normally
    else:
        umap_fig = sc.pl.umap(
            mdata,
            color=color_variable_picker.value,
            size=1.5,
            palette=cfg.PALLETTES[color_variable_picker.value[0]],
            # legend_loc='upper center',
            # legend_loc=None,
            return_fig=True
        )
        umap_fig.set_size_inches(6, 6, forward=True)
    umap_fig
    return


@app.cell
def _(color_variable_picker, mdata, np, sq):
    facet_names =  mdata.obs["TMAID"].dropna().unique().tolist()
    spatial_axes = sq.pl.spatial_scatter(
        mdata,
        color=color_variable_picker.value,
        library_key="TMAID",
        library_id=facet_names,
        title=facet_names,
        ncols=2,
        shape=None,
        img=False,
        wspace=-0.7,
        legend_loc=None,
        colorbar=False,
        return_ax=True,
    )
    spatial_fig = np.atleast_1d(spatial_axes).ravel()[0].figure
    spatial_fig.set_size_inches(14, 6, forward=True)
    spatial_fig
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
