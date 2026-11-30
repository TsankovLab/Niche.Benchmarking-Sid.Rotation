#!/usr/bin/env Rscript
# =============================================================================
# run_split_stepwise.R
# -----------------------------------------------------------------------------
# Interactive companion to run_split_on_xenium.R.
# Run this ONE CHUNK AT A TIME (RStudio / R console / .Rmd) on a SINGLE SLIDE,
# inspecting the printed output at each checkpoint before continuing.
#
# STEP 0  Preflight: verify your inputs match what the code expects
# STEP 1  Load reference + one Xenium slide, build RCTD reference
# STEP 2  RCTD annotation (doublet mode)          -> inspect spot_class
# STEP 3  Mode A: default SPLIT purify            -> inspect count removal
# STEP 4  Mode B: spatially-aware SPLIT           -> inspect diffusion score
# STEP 5  Mode C: SPLIT-shift                     -> inspect label swaps
# STEP 6  (optional) score_threshold sweep for Modes B/C
# =============================================================================

## ---- config decides whether zellkonverter is needed at all -----------------
XE_READER  <- "files"          # "files" (Python export, no basilisk) or "zellkonverter"
REF_SOURCE <- "rda"            # "rda" (recommended) or "h5ad"

suppressPackageStartupMessages({
  library(spacexr); library(SPLIT); library(Seurat); library(dplyr)
  library(Matrix); library(SingleCellExperiment); library(ggplot2)
  if (XE_READER == "zellkonverter" || REF_SOURCE == "h5ad") library(zellkonverter)
})

## ---- minimal config (keep in sync with run_split_on_xenium.R) --------------
## XE_READER and REF_SOURCE are set above (they gate package loading).
# --- Xenium: file route (XE_READER == "files") ---
XE_FILES_DIR     <- "/sc/arion/projects/Tsankov_Normal_Lung/users/nguyet50/Projects/Workspace/Processed/xenium_luad_subtype/merged_object/for_split_rctd_sinai"    # folder written by the Python export (see below)
# --- Xenium: zellkonverter route (XE_READER == "zellkonverter") ---
#XE_H5AD          <- "/path/to/your_xenium.h5ad"
#XE_USE_RAW       <- FALSE          # TRUE -> adata.raw.X (altExp "raw")
#XE_COUNTS_ASSAY  <- "X"            # used only when XE_USE_RAW == FALSE
#XE_SPATIAL_KEY   <- "spatial"      # reducedDim name from obsm; try "spatial"/"X_spatial"
# --- common ---
SAMPLE_KEY       <- "slide_id"      # obs column with slide IDs
SLIDE_ID         <- "60634ATMA"  # <- pick ONE value from that column

REF_RDA          <- '/sc/arion/projects/Tsankov_Normal_Lung/users/nguyet50/Projects/Workspace/Processed/p53_paper_github/object_clean/all.merge.Rda'
#REF_H5AD         <- "/path/to/reference.h5ad"
REF_OBJECT_NAME  <- NULL          # object name inside .Rda; NULL = first loaded
REF_LABEL_COL    <- "celltype"    # FINE label column
REF_COUNTS_ASSAY <- "RNA"         # raw-counts assay in the reference

# Python export (run once in scanpy) to create XE_FILES_DIR for the "files" route:
#   import os, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
#   OUT, USE_RAW, COUNTS_LAYER = "for_rctd", False, None
#   os.makedirs(OUT, exist_ok=True)
#   if   USE_RAW:      M, genes = adata.raw.X, adata.raw.var_names
#   elif COUNTS_LAYER: M, genes = adata.layers[COUNTS_LAYER], adata.var_names
#   else:              M, genes = adata.X, adata.var_names
#   M = sp.csr_matrix(M); assert np.all(M.data == np.floor(M.data)), "non-integer -> use raw"
#   scipy.io.mmwrite(f"{OUT}/counts.mtx", M.T)
#   open(f"{OUT}/genes.txt","w").write("\n".join(map(str, genes)))
#   open(f"{OUT}/barcodes.txt","w").write("\n".join(map(str, adata.obs_names)))
#   adata.obs.to_csv(f"{OUT}/obs.csv")
#   pd.DataFrame(np.asarray(adata.obsm["spatial"])[:,:2], index=adata.obs_names,
#                columns=["ST_1","ST_2"]).to_csv(f"{OUT}/coords.csv")

CLASS_MAP        <- NULL          # named vector fine->broad (see main script)

# RCTD / SPLIT params
CELL_MIN_INSTANCE <- 25
UMI_MIN           <- 10
UMI_MIN_SIGMA     <- 100
MAX_CORES         <- 2 ## max(1, parallel::detectCores() - 1)
RAD_PRUNING       <- 15
K_KNN_SPAT        <- 20
K_KNN_TRANS       <- 100
SCORE_THRESHOLD   <- 0.05
MIN_COUNT_RAW     <- 10

OUTPUT_OBJ_DIR = paste0('/sc/arion/projects/Tsankov_Normal_Lung/users/nguyet50/Projects/Workspace/Processed/xenium_luad_subtype/results/objects/split/sinai_', SLIDE_ID, '_run1/')
OUTPUT_FIG_DIR = paste0('/sc/arion/projects/Tsankov_Normal_Lung/users/nguyet50/Projects/Workspace/Processed/xenium_luad_subtype/results/figures/split/sinai_', SLIDE_ID, '_run1/')

dir.create(OUTPUT_OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUTPUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# STEP 0 -- PREFLIGHT.  Run this first. It checks every input assumption and
#           prints exactly what you need to set the config fields above.
# =============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

message("== Xenium object ==")
if (XE_READER == "files") {
  # File route: inspect the Python export (no zellkonverter/basilisk).
  req <- file.path(XE_FILES_DIR, c("counts.mtx","genes.txt","barcodes.txt","obs.csv","coords.csv"))
  stopifnot(all(file.exists(req)))
  .cnt   <- as(Matrix::readMM(req[1]), "CsparseMatrix")
  .genes <- readLines(req[2]); .bc <- readLines(req[3])
  .obs   <- read.csv(req[4], row.names = 1, check.names = FALSE)
  .samp  <- head(.cnt@x, 1e4)
  cat("counts:", length(.genes), "genes x", length(.bc), "cells | integer? ",
      all(.samp == floor(.samp)), " | range: ", paste(round(range(.samp),3), collapse=" - "), "\n")
  cat("\nobs columns (SAMPLE_KEY must be one of these):\n"); print(colnames(.obs))
  if (SAMPLE_KEY %in% colnames(.obs)) { cat("\nCells per slide:\n"); print(table(.obs[[SAMPLE_KEY]])) }
} else {
  # zellkonverter route: read the .h5ad directly.
  sce_xe <- zellkonverter::readH5AD(XE_H5AD, use_hdf5 = TRUE, raw = XE_USE_RAW)
  cat("assayNames (pick XE_COUNTS_ASSAY):\n"); print(assayNames(sce_xe))
  cat("altExpNames ('raw' if XE_USE_RAW=TRUE):\n"); print(altExpNames(sce_xe))
  cat("\nreducedDimNames (pick XE_SPATIAL_KEY):\n"); print(reducedDimNames(sce_xe))
  cat("\nobs columns (SAMPLE_KEY must be one):\n"); print(colnames(colData(sce_xe)))
  if (isTRUE(XE_USE_RAW)) {
    if (!("raw" %in% altExpNames(sce_xe))) stop("XE_USE_RAW=TRUE but no adata.raw found.")
    .a <- assay(altExp(sce_xe, "raw")); src <- "adata.raw.X"
  } else { .a <- assay(sce_xe, XE_COUNTS_ASSAY); src <- paste0("assay '", XE_COUNTS_ASSAY, "'") }
  .samp <- if (inherits(.a, "sparseMatrix")) head(.a@x, 1e4) else head(as.numeric(.a), 1e4)
  cat("\ncounts source = ", src, " (", nrow(.a), " genes) | integer? ",
      all(.samp == floor(.samp)), " | range: ", paste(round(range(.samp),3), collapse=" - "), "\n", sep="")
  if (SAMPLE_KEY %in% colnames(colData(sce_xe))) { cat("\nCells per slide:\n"); print(table(colData(sce_xe)[[SAMPLE_KEY]])) }
}

message("\n== Reference object ==")
if (REF_SOURCE == "rda") {
  e <- new.env(); loaded <- load(REF_RDA, envir = e)
  cat("Objects in .Rda:\n"); print(loaded)
  ref_obj <- get(REF_OBJECT_NAME %||% loaded[1], envir = e)
  cat("Class:", class(ref_obj)[1], "\n")
  ref_meta <- if (inherits(ref_obj, "Seurat")) ref_obj@meta.data else as.data.frame(colData(ref_obj))
} else {
  sce_ref <- zellkonverter::readH5AD(REF_H5AD, use_hdf5 = TRUE)
  ref_meta <- as.data.frame(colData(sce_ref))
}
cat("\nReference metadata columns (REF_LABEL_COL must be one):\n"); print(colnames(ref_meta))
if (REF_LABEL_COL %in% colnames(ref_meta)) {
  cat("\nLabel counts for '", REF_LABEL_COL, "':\n", sep = ""); print(sort(table(ref_meta[[REF_LABEL_COL]])))
}
# class_map name check
if (!is.null(CLASS_MAP)) {
  miss <- setdiff(unique(as.character(ref_meta[[REF_LABEL_COL]])), names(CLASS_MAP))
  if (length(miss)) cat("\n!! CLASS_MAP is missing these fine labels:\n", paste(miss, collapse = ", "), "\n")
  else cat("\nCLASS_MAP covers all fine labels. OK.\n")
}

# --- STOP. Fix any mismatch above before continuing. ---


# =============================================================================
# STEP 1 -- LOAD one slide + build the RCTD reference
# =============================================================================
# Xenium -> Seurat. Both readers produce the same counts / coords / meta.
if (XE_READER == "files") {
  d <- XE_FILES_DIR
  counts <- as(Matrix::readMM(file.path(d, "counts.mtx")), "CsparseMatrix")   # genes x cells
  rownames(counts) <- readLines(file.path(d, "genes.txt"))
  colnames(counts) <- readLines(file.path(d, "barcodes.txt"))
  counts <- round(counts)
  meta   <- read.csv(file.path(d, "obs.csv"),    row.names = 1, check.names = FALSE)
  coords <- as.matrix(read.csv(file.path(d, "coords.csv"), row.names = 1))[, 1:2]
  colnames(coords) <- c("ST_1","ST_2")
  stopifnot(identical(colnames(counts), rownames(meta)),
            identical(colnames(counts), rownames(coords)))
} else {
  # coords come from the MAIN object (raw altExp has no reducedDims).
  counts <- if (isTRUE(XE_USE_RAW)) assay(altExp(sce_xe, "raw")) else assay(sce_xe, XE_COUNTS_ASSAY)
  counts <- as(round(counts), "CsparseMatrix")
  key    <- if (XE_SPATIAL_KEY %in% reducedDimNames(sce_xe)) XE_SPATIAL_KEY else "X_spatial"
  coords <- as.matrix(reducedDim(sce_xe, key))[, 1:2]; colnames(coords) <- c("ST_1","ST_2")
  rownames(coords) <- colnames(counts)
  meta   <- as.data.frame(colData(sce_xe))
}

xe_all <- CreateSeuratObject(counts, assay = "Xenium", meta.data = meta)
xe_all[["spatial"]] <- CreateDimReducObject(coords, assay = "Xenium", key = "ST_")

xe <- subset(xe_all, cells = colnames(xe_all)[xe_all@meta.data[[SAMPLE_KEY]] == SLIDE_ID])
cat("Slide", SLIDE_ID, ":", ncol(xe), "cells\n")

# Reference -> counts + labels
if (REF_SOURCE == "rda") {
  ref_counts <- if (inherits(ref_obj, "Seurat")) GetAssayData(ref_obj, REF_COUNTS_ASSAY, "counts") else assay(ref_obj, REF_COUNTS_ASSAY)
  ref_labels <- factor(ref_meta[[REF_LABEL_COL]])
} else {
  ref_counts <- assay(sce_ref, if (REF_COUNTS_ASSAY %in% assayNames(sce_ref)) REF_COUNTS_ASSAY else "X")
  ref_labels <- factor(ref_meta[[REF_LABEL_COL]])
}
ref_counts <- as(round(ref_counts), "CsparseMatrix"); names(ref_labels) <- colnames(ref_counts)

common_genes <- intersect(rownames(xe), rownames(ref_counts))
cat("Common genes:", length(common_genes), "of", nrow(xe), "panel genes\n")
# !! If this is near 0, your gene IDs disagree (symbols vs Ensembl). Fix before RCTD.

class_df <- if (!is.null(CLASS_MAP)) data.frame(class = CLASS_MAP) else NULL
ref.obj  <- spacexr::Reference(ref_counts[common_genes, ], ref_labels,
                               min_UMI = UMI_MIN, require_int = TRUE)


# =============================================================================
# STEP 2 -- RCTD annotation (DOUBLET MODE) + attach to Seurat
# =============================================================================
test.obj <- spacexr::SpatialRNA(
  coords = as.data.frame(xe@reductions$spatial@cell.embeddings),
  counts = GetAssayData(xe, "Xenium", "counts")[common_genes, ], require_int = TRUE)

RCTD <- spacexr::create.RCTD(test.obj, ref.obj,
  UMI_min = UMI_MIN, counts_MIN = 10, UMI_min_sigma = UMI_MIN_SIGMA,
  max_cores = MAX_CORES, CELL_MIN_INSTANCE = CELL_MIN_INSTANCE, class_df = class_df)
RCTD <- spacexr::run.RCTD(RCTD, doublet_mode = "doublet")   # <- required by SPLIT
RCTD <- SPLIT::run_post_process_RCTD(RCTD)

xe <- AddMetaData(xe, RCTD@results$results_df)
xe <- subset(xe, subset = nCount_Xenium >= MIN_COUNT_RAW)

## >>> CHECKPOINT 2 <<<  reject should be LOW (single digits %). High reject =
## weak class_df or gene mismatch. singlet is usually ~70-85%.
cat("spot_class distribution (%):\n"); print(round(table(xe$spot_class)/ncol(xe)*100, 2))
cat("\ntop assigned primary types:\n"); print(head(sort(table(xe$first_type), decreasing = TRUE), 15))


# =============================================================================
# STEP 3 -- Mode A: default SPLIT purify
# =============================================================================
# SPLIT >= 0.2.0 interface: convert RCTD to explicit inputs, then purify.
# (The old purify(rctd=, DO_purify_singlets=) still works but is deprecated;
#  DO_purify_singlets is ignored - every cell is now purified by its weights,
#  which is a near-no-op for singlets since their weight sits on one type.)
inp <- SPLIT::convert_rctd_result_to_purify_input(rctd = RCTD)
res_split <- SPLIT::purify(
  counts                = GetAssayData(xe, "Xenium", "counts"),
  primary_cell_type     = inp$primary_cell_type,
  deconvolution_weights = inp$deconvolution_weights,
  reference             = Matrix::t(inp$reference),   # converter gives genes x types; purify wants types x genes
  DO_remove_residual_contamination = TRUE)
# The "weights do not sum to 1" warning is expected: SPLIT rescales per cell.
 
xe_purified <- CreateSeuratObject(res_split$purified_counts, meta.data = res_split$cell_meta, assay = "Xenium")
xe_purified <- AddMetaData(xe_purified, xe@meta.data["spot_class"])
 
## >>> CHECKPOINT 3 <<<  purification removes counts; median nCount should drop.
## If almost nothing is removed, few cells were flagged contaminated (or threshold
## is generous). If too much is removed, reference may be over-splitting.
## purification_status is "purified" (>1 nonzero weight) or "raw" (singlet).
cat("nCount  raw   : "); print(summary(xe$nCount_Xenium))
cat("nCount purified: "); print(summary(xe_purified$nCount_Xenium))
frac <- 1 - sum(xe_purified$nCount_Xenium) / sum(xe$nCount_Xenium[colnames(xe_purified)])
cat(sprintf("Total counts removed: %.1f%%\n", 100*frac))
if ("purification_status" %in% colnames(xe_purified@meta.data))
  { cat("\npurification_status:\n"); print(table(xe_purified$purification_status)) }

common <- intersect(colnames(xe_purified), colnames(xe))
rf <- 1 - xe_purified$nCount_Xenium[common] / xe$nCount_Xenium[common]
sc <- xe$spot_class[common]

cat(sprintf("cells: xe=%d, purified=%d, shared=%d (%d dropped by purify)\n",
            ncol(xe), ncol(xe_purified), length(common), ncol(xe) - length(common)))
tapply(rf, sc, summary)      # removal fraction by spot_class

xe$removed_frac <- NA_real_
xe$removed_frac[common] <- rf


sing    <- common[sc == "singlet"]
rf_sing <- 1 - xe_purified$nCount_Xenium[sing] / xe$nCount_Xenium[sing]
sort(tapply(rf_sing, xe$first_type[sing], median), decreasing = TRUE)[1:15]



# =============================================================================
# STEP 4 -- Mode B: spatially-aware SPLIT  (needs coordinates -> one slide)
# =============================================================================
sp_nw <- SPLIT::build_spatial_network(xe, reduction = "spatial", dims = 1:2,
           DO_prune = TRUE, rad_pruning = RAD_PRUNING, k_knn = K_KNN_SPAT)
sp_nw <- SPLIT::add_spatial_metric(spatial_neighborhood = sp_nw, rctd = RCTD)
xe    <- AddMetaData(xe, SPLIT::neighborhood_analysis_to_metadata(sp_nw))

## >>> CHECKPOINT 4 <<<  inspect the local-diffusion score BEFORE choosing a
## threshold. The bulk of cells should sit near 0; a right tail = contaminated
## neighborhoods. Your SCORE_THRESHOLD cuts this distribution.
cat("neighborhood_weights_second_type:\n"); print(summary(xe$neighborhood_weights_second_type))

# --- base-R histogram -> PDF (draw everything between pdf() and dev.off()) ---
pdf(file.path(OUTPUT_FIG_DIR, paste0("diffusion_hist_", SLIDE_ID, ".pdf")), width = 7, height = 5)
hist(xe$neighborhood_weights_second_type, breaks = 50,
     main = "Local diffusion score", xlab = "neighborhood_weights_second_type")
abline(v = SCORE_THRESHOLD, col = "red")
dev.off()                                    # <- MANDATORY: flushes & closes the file

# --- ggplot boxplot -> PDF (ggsave opens its own device; no X11 needed) ------
p <- xe@meta.data %>% filter(!is.na(spot_class)) %>%
  ggplot(aes(spot_class, neighborhood_weights_second_type, color = spot_class)) +
  geom_boxplot() + theme_minimal() + labs(title = "Diffusion score by spot class")
ggsave(file.path(OUTPUT_FIG_DIR, paste0("diffusion_by_spotclass_", SLIDE_ID, ".pdf")),
       p, width = 7, height = 5)




xe_spatial <- SPLIT::balance_raw_and_purified_data_by_score(
  xe_raw = xe, xe_purified = xe_purified, default_assay = "Xenium",
  spot_class_key = "spot_class", threshold = SCORE_THRESHOLD,
  score_name = "neighborhood_weights_second_type")
cat("\ncells purified at threshold", SCORE_THRESHOLD, ":\n")
if ("purification_status" %in% colnames(xe_spatial@meta.data)) print(table(xe_spatial$purification_status))


# =============================================================================
# STEP 5 -- Mode C: SPLIT-shift  (transcriptomic neighborhood; can swap labels)
# =============================================================================
xe <- NormalizeData(xe)
xe <- FindVariableFeatures(xe)          
xe <- ScaleData(xe)
xe <- RunPCA(xe, npcs = 30, verbose = FALSE)

options(future.globals.maxSize = 8 * 1024^3)
tr_nw <- SPLIT::build_transcriptomics_network(xe, dims = 1:30, DO_prune = FALSE, k_knn = K_KNN_TRANS)
tr_nw <- SPLIT::add_transcriptomics_metric(transcriptomics_neighborhood = tr_nw, rctd = RCTD)
xe    <- AddMetaData(xe, SPLIT::neighborhood_analysis_to_metadata(tr_nw))

xe_shift <- SPLIT::balance_raw_and_purified_data_by_score(
  xe_raw = xe, xe_purified = xe_purified, default_assay = "Xenium",
  spot_class_key = "spot_class", threshold = SCORE_THRESHOLD,
  score_name = "neighborhood_weights_second_type", DO_swap_lables = TRUE)

## >>> CHECKPOINT 5 <<<  how many cells had primary/secondary swapped, and where.
if ("swap" %in% colnames(xe_shift@meta.data)) {
  cat("swap counts:\n"); print(table(xe_shift$swap))
  cat("\nfirst_type among swapped cells:\n")
  print(sort(table(xe_shift$first_type[xe_shift$swap %in% c(TRUE, "TRUE")]), decreasing = TRUE))
}


# =============================================================================
# STEP 6 -- (optional) SCORE_THRESHOLD sweep for Modes B/C
#           Pick the knee where purified-cell count stabilises without erasing
#           low-abundance programs you care about (e.g. malignant MP subsets).
# =============================================================================
sweep <- sapply(c(0.02, 0.05, 0.10, 0.20, 0.30), function(th) {
  x <- SPLIT::balance_raw_and_purified_data_by_score(
    xe_raw = xe, xe_purified = xe_purified, default_assay = "Xenium",
    spot_class_key = "spot_class", threshold = th,
    score_name = "neighborhood_weights_second_type")
  c(purified = sum(x$purification_status == "purified", na.rm = TRUE),
    raw      = sum(x$purification_status == "raw",      na.rm = TRUE))
})
colnames(sweep) <- c(0.02, 0.05, 0.10, 0.20, 0.30)
print(sweep)

for (th in c(0.02, 0.30)) {
  x <- SPLIT::balance_raw_and_purified_data_by_score(
    xe_raw = xe, xe_purified = xe_purified, default_assay = "Xenium",
    spot_class_key = "spot_class", threshold = th,
    score_name = "neighborhood_weights_second_type")
  cat("threshold", th, ":\n"); print(table(x$purification_status, useNA = "always"))
}


# =============================================================================
# SAVE OBJs 


saveRDS(RCTD, paste0(OUTPUT_OBJ_DIR, "rctd_sinai_", SLIDE_ID, ".rds"))
saveRDS(xe, paste0(OUTPUT_OBJ_DIR, "xe_sinai_", SLIDE_ID, ".rds"))           # after Step 5, fully decorated
saveRDS(xe_purified, paste0(OUTPUT_OBJ_DIR, "xe_purified_sinai_", SLIDE_ID, ".rds"))
saveRDS(xe_spatial, paste0(OUTPUT_OBJ_DIR, "xe_spatial_sinai_", SLIDE_ID, ".rds"))
saveRDS(xe_shift, paste0(OUTPUT_OBJ_DIR, "xe_shift_sinai_", SLIDE_ID, ".rds"))



# LOAD OBJs
RCTD = readRDS(paste0(OUTPUT_OBJ_DIR, "rctd_sinai_", SLIDE_ID, ".rds"))
xe = readRDS(paste0(OUTPUT_OBJ_DIR, "xe_sinai_", SLIDE_ID, ".rds"))
xe_purified = readRDS(paste0(OUTPUT_OBJ_DIR, "xe_purified_sinai_", SLIDE_ID, ".rds"))
xe_spatial = readRDS(paste0(OUTPUT_OBJ_DIR, "xe_spatial_sinai_", SLIDE_ID, ".rds"))
xe_shift = readRDS(paste0(OUTPUT_OBJ_DIR, "xe_shift_sinai_", SLIDE_ID, ".rds"))





# =============================================================================
# STEP 7 -- UMAPs (headless -> PDF): tutorial-style raw vs purified comparison
# =============================================================================
# Purification should TIGHTEN cell-type structure: raw data has "bridges" of
# contaminated cells stretching between clusters; after purification clusters
# separate more cleanly. Compare the raw PDF against each purified PDF.
options(future.globals.maxSize = 8 * 1024^3)   # large slides export big globals
UMAP_MAX_CELLS <- 100000                         # subsample for speed/PDF size; NA = all cells
PCA_DIMS       <- 1:30                           # PCs for the UMAP (targeted panel -> ~15-30)
 
# standard Seurat embedding on the WHOLE panel (not variable-feature subset)
embed <- function(obj, dims = PCA_DIMS) {
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = rownames(obj), npcs = max(dims), verbose = FALSE)
  RunUMAP(obj, dims = dims, verbose = FALSE)
}
 
# embed (optionally subsampled) and write one PDF page per coloring
umap_pdf <- function(obj, color_by, file, title) {
  if (!is.na(UMAP_MAX_CELLS) && ncol(obj) > UMAP_MAX_CELLS)
    obj <- subset(obj, cells = sample(colnames(obj), UMAP_MAX_CELLS))
  obj <- embed(obj)
  color_by <- color_by[color_by %in% colnames(obj@meta.data)]
  pdf(file, width = 9, height = 7)
  for (cc in color_by)
    print(Seurat::DimPlot(obj, group.by = cc, reduction = "umap", raster = TRUE) +
            ggplot2::ggtitle(paste0(title, "  |  ", cc)))
  dev.off()
  message("wrote ", file)
  invisible(obj)
}
 
# raw (contaminated) vs the three purified modes
umap_pdf(xe,          c("first_type","spot_class"),
         file.path(OUTPUT_FIG_DIR, paste0("umap_raw_",      SLIDE_ID, ".pdf")), "raw")
umap_pdf(xe_purified, c("first_type","purification_status"),
         file.path(OUTPUT_FIG_DIR, paste0("umap_purified_", SLIDE_ID, ".pdf")), "purified (default)")
if (exists("xe_spatial")) umap_pdf(xe_spatial, c("first_type","purification_status"),
         file.path(OUTPUT_FIG_DIR, paste0("umap_spatial_",  SLIDE_ID, ".pdf")), "spatial-aware")
if (exists("xe_shift"))   umap_pdf(xe_shift,   c("first_type","purification_status","swap"),
         file.path(OUTPUT_FIG_DIR, paste0("umap_shift_",    SLIDE_ID, ".pdf")), "SPLIT-shift")



# =============================================================================
# STEP 8 -- Extract the cell IDs SPLIT touched (everything that is NOT clean raw)
#           One row per cell, one status column per run, joinable onto adata.obs.
# =============================================================================
# Cell IDs here == adata.obs_names for this slide (the file export used obs_names
# and the per-slide subset added no prefix). If you made barcodes slide-unique
# with a prefix in Python, apply the SAME prefix before joining. Sanity check:
#   head(colnames(xe))   # should look like your adata.obs_names
 
ids <- colnames(xe)                                  # universe = all cells that entered purify
fill <- function(vals_named) { v <- setNames(rep(NA_character_, length(ids)), ids)
                               v[names(vals_named)] <- as.character(vals_named); v[ids] }
 
flags <- data.frame(
  cell_id    = ids,
  spot_class = fill(setNames(xe$spot_class, colnames(xe))),   # singlet/doublet_*/reject (RCTD)
  first_type = fill(setNames(xe$first_type, colnames(xe))),
  second_type= fill(setNames(xe$second_type, colnames(xe))),
  stringsAsFactors = FALSE, row.names = NULL
)
 
# default purify: "purified"/"raw"; cells dropped by purify (rejects) -> "removed"
sd <- setNames(rep("removed", length(ids)), ids)
sd[colnames(xe_purified)] <- as.character(xe_purified$purification_status)
flags$status_default <- sd[ids]
 
# spatial-aware & shift: "purified"/"raw"; NA = not present (reject, dropped upstream)
if (exists("xe_spatial"))
  flags$status_spatial <- fill(setNames(xe_spatial$purification_status, colnames(xe_spatial)))
if (exists("xe_shift")) {
  flags$status_shift <- fill(setNames(xe_shift$purification_status, colnames(xe_shift)))
  flags$swapped      <- fill(setNames(xe_shift$swap,               colnames(xe_shift)))
    # effective identities AFTER accounting for the swap:
  sw <- flags$swapped %in% c(TRUE, "TRUE")
  flags$eff_first_shift  <- ifelse(sw, flags$second_type, flags$first_type)
  flags$eff_second_shift <- ifelse(sw, flags$first_type,  flags$second_type)
}
 
# convenience flags (TRUE = SPLIT did something to this cell)
flags$is_doublet   <- flags$spot_class %in% c("doublet_certain","doublet_uncertain")
flags$is_reject    <- flags$spot_class == "reject"
flags$notraw_default <- flags$status_default != "raw"                 # purified OR removed
if (exists("xe_spatial")) flags$notraw_spatial <- flags$status_spatial == "purified"
if (exists("xe_shift"))   flags$notraw_shift   <- flags$status_shift  == "purified"
# touched in ANY run (rejects, any-mode purified, or swapped)
touched_cols <- intersect(c("notraw_default","notraw_spatial","notraw_shift"), colnames(flags))
flags$affected_any <- flags$is_reject |
  Reduce(`|`, lapply(touched_cols, function(c) flags[[c]] %in% TRUE))
 
## >>> CHECKPOINT 8 <<<
cat("spot_class:\n");            print(table(flags$spot_class, useNA = "ifany"))
cat("\nstatus_default:\n");      print(table(flags$status_default, useNA = "ifany"))
cat("\naffected in any run:\n"); print(table(flags$affected_any))
 
out_csv <- file.path(OUTPUT_OBJ_DIR, paste0("split_cell_flags_", SLIDE_ID, ".csv"))
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(flags, out_csv, row.names = FALSE)
message("wrote ", out_csv, "  (", nrow(flags), " cells)")
 

# Optionally, plain ID lists per category:
# writeLines(flags$cell_id[flags$is_reject],        "results/split/ids_reject.txt")
# writeLines(flags$cell_id[flags$is_doublet],       "results/split/ids_doublet.txt")
# writeLines(flags$cell_id[flags$affected_any],     "results/split/ids_affected_any.txt")
 
# ---- join onto adata in Python -----------------------------------------------
#   import pandas as pd
#   f = pd.read_csv("results/split/split_cell_flags_<slide>.csv").set_index("cell_id")
#   adata.obs = adata.obs.join(f)                       # aligns on obs_names
#   affected  = adata[adata.obs["affected_any"] == True]
#   rejects   = adata[adata.obs["spot_class"] == "reject"]




# =============================================================================
# STEP 9 -- EXPORT COUNTS
library(Matrix)

export_seurat <- function(obj, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  cnts <- GetAssayData(obj, assay = "Xenium", layer = "counts")   # genes x cells
  Matrix::writeMM(cnts,            file.path(dir, "counts.mtx"))
  writeLines(rownames(cnts),       file.path(dir, "genes.txt"))
  writeLines(colnames(cnts),       file.path(dir, "barcodes.txt"))
  write.csv(obj@meta.data,         file.path(dir, "obs.csv"))
  message("wrote ", ncol(obj), " cells x ", nrow(obj), " genes -> ", dir)
}

# if you're resuming from a saved .rds, load it first:
# xe_shift <- readRDS("results/split/xe_shift_slideA.rds")

#export_seurat(xe_shift, "results/split/split_v1/purified_split_shift")
export_seurat(xe_shift, paste0(OUTPUT_OBJ_DIR, "mtx_shift/"))
# and the others if you want them:
# export_seurat(xe_purified, "results/split/split_v1/purified_default")
# export_seurat(xe_spatial,  "results/split/split_v1/purified_spatial")


OUTPUT_OBJ_DIR
