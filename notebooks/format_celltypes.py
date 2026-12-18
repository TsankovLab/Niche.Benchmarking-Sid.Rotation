import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", layout_file="layouts/celltypes.grid.json")

with app.setup:
    # Import scripts into notebooks
    # from pathlib import Path
    # import sys
    # sys.path.insert(0, str(Path.cwd()))
    import scripts.utils as dut
    from scripts.__paths__ import ALL_CELLTYPES_TSV_FILEPATH, ALL_BANKSY_LABELS_TSV_FILEPATH
    # Import everything else
    import polars as pl
    import dpyr as dp
    from dpyr import col
    import altair as alt
    alt.data_transformers.enable("vegafusion")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _():
    all_celltypes_df = dut.load_or_generate(
        filepath=ALL_CELLTYPES_TSV_FILEPATH,
        force_generate=True,
        results_generating_fnc=dut.load_all_celltypes
    )
    plot_df = (
        all_celltypes_df
        .count(col.CoreID, col.CellType)
        .group_by(col.CoreID)
        .mutate(pct=col.n / col.n.sum())
        .ungroup()
        .to_polars()
    )
    return all_celltypes_df, plot_df


@app.cell
def _(mo):
    # button to toggle the scale
    scale_button = mo.ui.button(
        value=False,
        on_click=lambda value: not value,
        label="Toggle % / Absolute Y Axis",
    )
    scale_button
    return (scale_button,)


@app.cell
def _(mo, plot_df):
    celltypes = (
        plot_df.get_column("CellType")
        .drop_nulls()
        .unique()
        .sort()
        .to_list()
    )
    celltype_picker = mo.ui.multiselect(
        options=celltypes,
        value=celltypes,  # start with all selected
        label="CellTypes",
    )
    celltype_picker
    return (celltype_picker,)


@app.cell
def _(celltype_picker, plot_df, scale_button):
    core_celltypes_chart = (
        alt.Chart(plot_df)
        .transform_filter(
            alt.FieldOneOfPredicate(
                field="CellType",
                oneOf=celltype_picker.value,
            )
    )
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
def _(celltype_picker, plot_df, scale_button):
    core_celltypes_heatmap = (
        alt.Chart(plot_df)
        .transform_filter(
            alt.FieldOneOfPredicate(
                field="CellType",
                oneOf=celltype_picker.value,
            )
        )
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


@app.cell
def _(all_celltypes_df):
    banksy_plot_df = (
        dp.from_polars(
            pl.read_csv(ALL_BANKSY_LABELS_TSV_FILEPATH, separator='\t')
            .with_columns(
                pl.concat_str(
                    [
                        pl.col("M").cast(pl.String),
                        pl.col("lambda").cast(pl.String),
                        pl.col("kN").cast(pl.String),
                        pl.col("resolution").cast(pl.String),
                    ],
                    separator=".",
                ).alias("param_set")
            )
        )
        .inner_join(all_celltypes_df, on=col.CellID)
        .count(col.CoreID, col.param_set, col.CellType, col.NicheID)
        .ungroup()
        .group_by(col.param_set, col.NicheID)
        .mutate(pct=col.n / col.n.sum())
        .ungroup()
        .to_polars()
    )
    return (banksy_plot_df,)


@app.cell
def _(banksy_plot_df, celltype_picker, scale_button):
    banksy_celltype_chart = (
        alt.Chart(banksy_plot_df)
        .transform_filter(
            alt.FieldOneOfPredicate(
                field="CellType",
                oneOf=celltype_picker.value,
            )
        )
        .mark_rect()
        .encode(
            x=alt.X(field='NicheID', type='nominal'),
            y=alt.Y(field='CellType', type='nominal'),
            color=alt.Color(
                "pct:Q" if scale_button.value else "n:Q",
                title="% Per Niche" if scale_button.value else "Count",
                legend=alt.Legend(format=".0%" if scale_button.value else ",.0f"),
                scale=alt.Scale(domainMin=0, nice=False)
            ),
            row='param_set:N', 
            # row='CoreID:N',
        )
        .properties(
            height=290,
            width=700,
            # width='container',
            config={
                'axis': {
                    'grid': False
                }
            }
        )
    )
    banksy_celltype_chart
    return


if __name__ == "__main__":
    app.run()
