# Niche.Benchmarking-Sid.Rotation

Rotation project, benchmarking various spatial niche detection/annotation tools

## Dependencies

First install R with [rig](https://rig.r-lib.org/install.html) 
```{bash}
# Install R with rig
rig add 4.5.3
rig default 4.5.3
```
Now install R dependencies + track with renv
```{bash}
# Install R dependencies with conda
mamba create -p ./conda.envs/rmagick -c conda-forge r-magick
mamba activate conda.envs/rmagick
# Track dependencies with renv
renv::init()
install.packages("remotes")
remotes::install_github("bdsc-tds/SPLIT")
BiocManager::install("Banksy")
lapply(.packages(all.available = TRUE), function(xx) library(xx, character.only = TRUE))
# BiocManager::install("BayesSpace")
renv::snapsot()
# rv add here glue tidyverse dplyr purr furr ggplot2 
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
