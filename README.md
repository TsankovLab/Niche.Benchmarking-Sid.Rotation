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

## Input Data Description

All the input data from the [clock paper](https://www.nature.com/articles/s41467-026-75427-5#Sec39) was downloaded [zenodo page](https://zenodo.org/records/20144720)
The raw xenium data needed for VIMA for fingerprint generation was taken from the WD-2 hard-drive.

