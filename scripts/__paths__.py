"""
Reusable paths for cahcer/input results
"""
from pathlib import Path

# Any paths outside the project root
TSANKOV_ROOT_DIR = Path('/sc/arion/projects/Tsankov_Normal_Lung/')
CELLTYPE_ANNOTATIONS_DIRPATH = TSANKOV_ROOT_DIR / 'users/venkav09/normal_lung_aging_xenium/celltype_final_withneutrophil/'
# NORMAL_LUNG_AGING_XENIUM_H5AD_FILEPATH = TSANKOV_ROOT_DIR / users/venkav09/snc-atlas/data/LungData_newv_rscv2.h5ad'
# NORMAL_LUNG_AGING_XENIUM_H5AD_PATH = TSANKOV_ROOT_DIR / 'data/xenium/adata_all_slides_merged.h5ad'

# assume this file is ./scripts/__paths__.py relative to the project root
PROJECT_ROOT = Path(__file__).resolve().parents[1]

# Clean input data
INPUT_DATA_DIR                     = PROJECT_ROOT / "input_data"
# from vignesh
ALL_CELLTYPES_TSV_FILEPATH         = INPUT_DATA_DIR / "all_celltypes.tsv"
# From zenodo for clock paper
NORMAL_LUNG_AGING_XENIUM_H5AD_PATH = INPUT_DATA_DIR / 'xenium.h5ad'
# from supp. table 6 in clock paper
CORE_METADATA_TSV_FILEPATH         = INPUT_DATA_DIR / "core_metadata.tsv"
GENE_METADATA_TSV_FILEPATH         = INPUT_DATA_DIR / "gene_metadata.tsv"

# Generated results
RESULTS_DIR                    = PROJECT_ROOT / "results"
NICHE_RESULTS_DIR              = RESULTS_DIR / "niche_results"
ALL_BANKSY_LABELS_TSV_FILEPATH = RESULTS_DIR / "Banksy_niche.assignments.tsv"
