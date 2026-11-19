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
Python dependencies are installed separately
```{bash}
module load cuda/13.2.0
uv venv pyenv
source ./pyenv/bin/activate
uv pip install --requirments ./envs/pyenv.requirments.txt
```
I also create separate virtual envs for the other niche tool, since some have mutually exclusive requirments, so
```{bash}
for tool in ./tool.envs/*.yml; do 
    mamba create -p "./tool.envs/${tool_env%%.yml}" --yes --file "${tool_env}" 
done
```

## Running Notebooks

I am using marimo, so notebooks can be run as follows
```{bash}
source ./pyenv/bin/activate
uvx marimo edit ${NOTEBOOK}
```


## Input Data Description

All the input data from the [clock paper](https://www.nature.com/articles/s41467-026-75427-5#Sec39) was downloaded [zenodo page](https://zenodo.org/records/20144720)

```{bash}
# Uncled Xenium data object
/sc/arion/projects/Tsankov_Normal_Lung/users/venkav09/snc-atlas/data/LungData_newv_rscv2.h5ad
# celltype labels per core from Vignesh
/sc/arion/projects/Tsankov_Normal_Lung/users/venkav09/normal_lung_aging_xenium/celltype_final_withneutrophil/
/sc/arion/projects/Tsankov_Normal_Lung/data/xenium/adata_all_slides_merged.h5ad
```
