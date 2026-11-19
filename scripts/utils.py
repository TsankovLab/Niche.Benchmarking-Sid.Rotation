"""
Utility functions for saving/loading results
"""
from pathlib import Path
import polars as pl
from dpyr import read, col, vectorize, across, starts_with, from_polars, INT64
from .__paths__ import *

"""
General Data utilities
"""

def bind_rows(list_of_dfs, how='vertical'):
    return  from_polars(pl.concat([df.to_polars() for df in list_of_dfs], how=how))

def load_or_generate(
    filepath,
    results_generating_fnc,
    force_generate=False,
    return_data=True,
    *args, **kwargs,
):
    path = Path(filepath)
    is_compressed = path.suffix.lower() == '.gz'
    if is_compressed:
        raise ValueError("Does not support compressed files")
    suffix = path.suffixes[-1].lower()

    if suffix in {".csv", ".tsv"}:
        if path.is_file() and not force_generate:
            if return_data:
                return read(path)
            else:
                return None
        else:
            results_obj = results_generating_fnc(*args, **kwargs)
            path.parent.mkdir(parents=True, exist_ok=True)
            results_obj.write(path)
            if return_data:
                return results_obj
            else:
                return None
    else:
        raise ValueError(f"Expected a .csv or .tsv file, got: {suffix}")

"""
Load data for xenium samples/cells
"""

def load_all_celltypes():
    # @vectorize(dtype=str)
    @vectorize
    def add_column(text, constant: str) -> str:
        return constant
    def load_celltypes(fp):
        return read(fp).mutate(filename=add_column(col.cell_id, constant=fp.stem))
    return (
        bind_rows([load_celltypes(fp) for fp in Path(CELLTYPE_ANNOTATIONS_DIRPATH).glob("*.csv")])
        .separate(
            col.filename,
            into=["CoreID", "Core_X", "Core_Y"],
            sep='_'
        )
        .mutate(across(starts_with('Core_'), lambda c: c.cast(INT64)))
        .rename(CellID=col.cell_id, CellType=col.celltype_final_withneutrophil)
    )

def load_core_metadata():
    return read(CORE_METADATA_TSV_FILEPATH)

def load_gene_metadata():
    return read(GENE_METADATA_TSV_FILEPATH)
