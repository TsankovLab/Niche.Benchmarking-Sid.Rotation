# Niche.Benchmarking-Sid.Rotation

Rotation project, benchmarking various spatial niche detection/annotation tools

## Dependencies

R Dependencies are managed with renv, see the lock file.

We can run Banksy as follows

```{bash}
Rscript ./scripts/run_banksy.R
```

We can run VIMA as follows
```{bash}
conda activate ./tool.envs/VIMA
cd notebooks
python ./run_VIMA.py
```

All the input data from the [clock paper](https://www.nature.com/articles/s41467-026-75427-5#Sec39) was downloaded [zenodo page](https://zenodo.org/records/20144720)
The raw xenium data needed for VIMA for fingerprint generation was taken from the WD-2 hard-drive.

The static website can be compiled by running `quarto render`, which will generate the output in the `_site` directory.
