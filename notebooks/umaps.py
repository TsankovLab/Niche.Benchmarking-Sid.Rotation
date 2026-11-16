import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium")


@app.cell
def _():
    from pathlib import Path
    import polars as pl
    import dpyr as dp
    from dpyr import read, col, vectorize, across, starts_with

    return Path, across, col, dp, pl, read, starts_with, vectorize


@app.cell
def _():
    CELLTYPE_ANNOTATIONS_DIRPATH = '/sc/arion/projects/Tsankov_Normal_Lung/users/venkav09/normal_lung_aging_xenium/celltype_final_withneutrophil/'
    INPUT_DATA_DIR='./input_data'
    RESULTS_DIR='./results'
    return CELLTYPE_ANNOTATIONS_DIRPATH, INPUT_DATA_DIR


@app.cell
def _(
    CELLTYPE_ANNOTATIONS_DIRPATH,
    Path,
    across,
    col,
    dp,
    pl,
    read,
    starts_with,
    vectorize,
):
    def bind_rows(list_of_dfs, how='vertical'):
        return  dp.from_polars(pl.concat([df.to_polars() for df in list_of_dfs], how=how))
    
    def load_all_celltypes():
        # @vectorize(dtype=str)
        @vectorize
        def add_CoreID_column(text, constant: str) -> str:
            return constant
        def load_celltypes(fp):
            return read(fp).mutate(filename=add_CoreID_column(col.cell_id, constant=fp.stem))
        return (
            bind_rows([load_celltypes(fp) for fp in Path(CELLTYPE_ANNOTATIONS_DIRPATH).glob("*.csv")])
            .separate(
                col.filename,
                into=["CoreID", "Core_X", "Core_Y"],
                sep='_'
            )
            .mutate(across(starts_with('Core_'), lambda c: c.cast(dp.INT64)))
            .rename(CellID=col.cell_id, CellType=col.celltype_final_withneutrophil)
        )

    def load_or_generate(
        filepath,
        results_generating_fnc,
        force_generate=False,
        *args,
        **kwargs,
    ):
        path = Path(filepath)
        suffix = path.suffix.lower()

        if suffix not in {".csv", ".tsv"}:
            raise ValueError(f"Expected a .csv or .tsv file, got: {suffix}")

        if path.is_file() and not force_generate:
            separator = "\t" if suffix == ".tsv" else ","
            return pl.read_csv(path, separator=separator)

        return results_generating_fnc(*args, **kwargs)

    return load_all_celltypes, load_or_generate


@app.cell
def _(INPUT_DATA_DIR, col, load_all_celltypes, load_or_generate):
    all_celltypes_df = load_or_generate(
        filepath=f"{INPUT_DATA_DIR}/all_celltypes.tsv",
        force_generate=True,
        results_generating_fnc=load_all_celltypes
    )
    plot_df = (
        all_celltypes_df
        .count(col.CoreID, col.CellType)
        .group_by(col.CoreID)
        .mutate(pct=col.n / col.n.sum())
        .ungroup()
        .to_polars()
    )

    return (plot_df,)


@app.cell
def _():
    import altair as alt
    alt.data_transformers.enable("vegafusion")
    import marimo as mo
    # button to toggle the scale
    scale_button = mo.ui.button(
        value=False,
        on_click=lambda value: not value,
        label="Toggle % / Absolute Y Axis",
    )
    scale_button
    return alt, scale_button


@app.cell
def _(alt, plot_df, scale_button):
    core_celltypes_chart = (
        alt.Chart(plot_df)
        .mark_bar()
        .encode(
            x=alt.X(field='CoreID', type='nominal'),
            y=alt.Y(
                "pct:Q" if scale_button.value else "n:Q",
                title="Percent of observations" if scale_button.value else "Count",
                scale=alt.Scale(domain=[0, 1]) if scale_button.value else alt.Scale(zero=True),
                axis=alt.Axis(
                    format=".0%" if scale_button.value else ",.0f",
                    title="Percent of observations" if scale_button.value else "Count"
                )
            ),
            color=alt.Color(field='CellType', type='nominal'),
            order=alt.Order("CellType").sort("ascending"),
            tooltip=[
                alt.Tooltip(field='CoreID'),
                alt.Tooltip(field='CellType')
            ]
        )
        .properties(
            height=290,
            width='container',
            config={
                'axis': {
                    'grid': False
                }
            }
        )
    )
    core_celltypes_chart
    return


@app.cell
def _(alt, plot_df, scale_button):
    core_celltypes_heatmap = (
        alt.Chart(plot_df)
        .mark_rect()
        .encode(
            x=alt.X(field='CoreID', type='nominal'),
            y=alt.Y(field='CellType', type='nominal'),
            color=alt.Color(
                "pct:Q" if scale_button.value else "n:Q",
                title="% Per Core" if scale_button.value else "Count",
                legend=alt.Legend(format=".0%" if scale_button.value else ",.0f"),
                scale=alt.Scale(domainMin=0, nice=False)
            )
        )
        .properties(
            height=290,
            width='container',
            config={
                'axis': {
                    'grid': False
                }
            }
    )
    )
    core_celltypes_heatmap
    return


if __name__ == "__main__":
    app.run()
