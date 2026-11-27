# Python export (run once in scanpy) to create XE_FILES_DIR for the "files" route:

import os, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, anndata as ad

import __paths__ as paths
adata = ad.read_h5ad(paths.NORMAL_LUNG_AGING_XENIUM_H5AD_PATH)

OUT, USE_RAW, COUNTS_LAYER =   paths.INPUT_DATA_DIR, True, None

os.makedirs(OUT, exist_ok=True)

if   USE_RAW:      M, genes = adata.raw.X, adata.raw.var_names
elif COUNTS_LAYER: M, genes = adata.layers[COUNTS_LAYER], adata.var_names
else:              M, genes = adata.X, adata.var_names

M = sp.csr_matrix(M); assert np.all(M.data == np.floor(M.data)), "non-integer -> use raw"

scipy.io.mmwrite(f"{OUT}/counts.mtx", M.T)

open(f"{OUT}/genes.txt","w").write("\n".join(map(str, genes)))

open(f"{OUT}/barcodes.txt","w").write("\n".join(map(str, adata.obs_names)))

adata.obs.to_csv(f"{OUT}/obs.csv")

pd.DataFrame(
    np.asarray(adata.obsm["spatial"])[:,:2],
    index=adata.obs_names,
    columns=["ST_1","ST_2"]).to_csv(f"{OUT}/coords.csv")

