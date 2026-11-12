# Niche.Benchmarking-Sid.Rotation

Rotation project, benchmarking various spatial niche detection/annotation tools

## Dependencies

Now install R dependencies, including SPLIT, Banksy and BayesSpace
```{bash}
# Install R dependencies with conda and renv
module load miniforge3
mamba env create -p ./r_deps -f ./r_deps.yml
mamba activate r_deps
R -q -e 'renv::init(bare=TRUE)'
R -q -e ' renv::restore()'
```
Python are installed separately
```{bash}
# mamba env create -p ./py_deps polars altair marimo scvi-tools
mamba env create -p ./py_deps -f py_deps.yml
```
Python dependencies managed by [uv](https://docs.astral.sh/uv/pip/environments/) 
```{bash}
uv add polars     # pandas alterantive
uv add altair     # plotting lib
uv add marimo     # notebook
uv add scvi-tools
```
I also create separate virtual envs for each niche tool, since some have mutually exclusive requirments, so
```{bash}
uv venv tool.envs/${TOOL_NAME}
source tool.envs/${TOOL_NAME}/bin/actvate
uv pip install ${TOOL_NAME} # or whatever the package is called on pip
```
So all the niche annotation tools are in `./tool.envs`

## Running Notebooks

I am using marimo, so notebooks can be run as follows
```{bash}
uvx marimo edit ${NOTEBOOK}
```

## Data Paths

```{bash}
# Uncled Xenium data object
/sc/arion/projects/Tsankov_Normal_Lung/users/venkav09/snc-atlas/data/LungData_newv_rscv2.h5ad
# celltype labels per core from Vignesh
/sc/arion/projects/Tsankov_Normal_Lung/users/venkav09/normal_lung_aging_xenium/celltype_final_withneutrophil/
/sc/arion/projects/Tsankov_Normal_Lung/data/xenium/adata_all_slides_merged.h5ad
```
