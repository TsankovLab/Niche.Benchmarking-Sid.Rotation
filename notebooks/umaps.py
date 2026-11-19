import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium")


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
    import polars as pl
    import dpyr as dp
    from dpyr import col, from_pandas, row_number
    import altair as alt
    # import importlib
    # importlib.reload(dut)
    return ad, alt, cfg, col, dp, dut, paths, sc, sq


@app.cell
def _():
    # mdata.obs
    # mdata.obsp['distances'].shape # cell/cell distances
    # mdata.obsm.keys()
    # cell embedding/spatial coordinates
    # mdata.obsm['X_pca'].shape
    # mdata.obsm['X_umap'].shape
    # mdata.obsm['spatial'].shape.uns.keys()
    # mdata.uns['log1p']
    # mdata.uns['neighbors']
    ## dir(mdata)
    # Gene expression matrices, but what is the actual value?
    # mdata.to_df() # dataframe
    # mdata.X # sparsematrix len(mdata.uns['pca']['variance'])
    return


@app.cell
def _(ad, col, dp, dut, paths):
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
        ).
        # add updated celltypes from vignesh
        left_join(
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
def _(alt, cfg):
    import marimo as mo
    alt.data_transformers.enable("vegafusion")
    color_variable_picker = mo.ui.multiselect(
        options=list(cfg.PALLETTES.keys()),
        value=[list(cfg.PALLETTES.keys())[0]],
        label="Color Variable",
        max_selections=1
    )
    color_variable_picker
    return (color_variable_picker,)


@app.cell
def _(cfg, color_variable_picker, mdata, sc):
    import importlib
    importlib.reload(cfg)
    sc.pl.umap(
        mdata,
        color=color_variable_picker.value,
        size=1.5,
        palette=cfg.PALLETTES[color_variable_picker.value[0]],
        return_fig=True
    )
    return


@app.cell
def _(color_variable_picker, mdata, sq):
    import numpy as np

    facet_names =  mdata.obs["TMAID"].dropna().unique().tolist()
    axes = sq.pl.spatial_scatter(
        mdata,
        color=color_variable_picker.value,
        library_key="TMAID",
        library_id=facet_names,
        title=facet_names,
        ncols=2,
        shape=None,
        img=False,
        wspace=-0.4,
        return_ax=True,
    )

    axes = np.atleast_1d(axes).ravel()
    fig = axes[0].figure

    # get unique legend entries for each facet and combine
    unique_entries = {}
    # for ax in axes[:-1]:
    for ax in axes:
        handles, labels = ax.get_legend_handles_labels()
        for handle, label in zip(handles, labels):
            if label and not label.startswith("_"):
                unique_entries.setdefault(label, handle)
        # Remove indivudla panel legends 
        ax.get_legend().remove()

    # Create combined legend with everything
    fig.legend(
        handles=list(unique_entries.values()),
        labels=list(unique_entries.keys()),
        loc="center",
        # bbox_to_anchor=(1.0, 1.0),
        # bbox_to_anchor=(1.0, 1.0), # upper right
        bbox_to_anchor=(1.0, 0.5),
        ncol=min(len(labels), 2),
        # loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=4,
        # frameon=False,
    )
    fig.subplots_adjust(right=0.18)
    # fig.subplots_adjust(bottom=0.25)
    fig
    return


@app.cell
def _():
    # plot_df = (
    #     # pl.from_numpy(mdata.obsm['X_umap'])
    #     dp.from_polars(pl.from_numpy(mdata.obsm['X_umap']))
    #     .rename(UMAP1=col.column_0, UMAP2=col.column_1)
    #     # same as bind_cols
    #     .mutate(row_index=row_number())
    #     .left_join(
    #         cell_metadata.mutate(row_index=row_number()),
    #         on=col.row_index
    #     )
    #     .select(-col.row_index)
    #     .to_pandas()
    # )
    # plot_df
    return


@app.cell
def _():
    # umap_chart = (
    #     alt.Chart(plot_df)
    # # .transform_filter(
    # #     alt.FieldOneOfPredicate(
    # #         field="CellType",
    # #         oneOf=celltype_picker.value,
    # #     )
    # # )
    #     .mark_circle()
    #     .encode(
    #         x=alt.X("UMAP1:Q"),
    #         y=alt.Y("UMAP2:Q"),
    #         color=alt.Color(color_variable_picker.value[0])
    #     )
    # )
    # umap_chart
    return


if __name__ == "__main__":
    app.run()
