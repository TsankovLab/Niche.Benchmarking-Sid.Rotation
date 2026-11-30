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
suppressPackageStartupMessages({
    library(here)
    library(magrittr)
    library(spacexr)
    library(SPLIT)
    library(Seurat)
    library(dplyr)
    library(Matrix)
    library(SingleCellExperiment)
    library(ggplot2)
    library(zellkonverter)
})

# --- Xenium: files route
{
    XE_FILES_DIR     <- here('input_data')
    XE_READER        <- "files"          # "files" (Python export, no basilisk) or "zellkonverter"
    REF_SOURCE       <- "rda"            # "rda" (recommended) or "h5ad"
    # REF_RDA          <- here('input_data', 'cellprop_corrected.rds')
    REF_RDA          <- here('input_data', 'cellprop.rds')
    REF_OBJECT_NAME  <- NULL          # object name inside .Rda; NULL = first loaded
    REF_LABEL_COL    <- "celltype"    # FINE label column
    REF_COUNTS_ASSAY <- "RNA"         # raw-counts assay in the reference
    CLASS_MAP        <- NULL          # named vector fine->broad (see main script)
    SAMPLE_KEY       <- 'core_id'
}
# RCTD / SPLIT params
{
    CELL_MIN_INSTANCE <- 25
    UMI_MIN           <- 10
    UMI_MIN_SIGMA     <- 100
    MAX_CORES         <- 2 ## max(1, parallel::detectCores() - 1)
    RAD_PRUNING       <- 15
    K_KNN_SPAT        <- 20
    K_KNN_TRANS       <- 100
    SCORE_THRESHOLD   <- 0.05
    MIN_COUNT_RAW     <- 10
}
# Make output Dirs
{
    OUTPUT_OBJ_DIR <- 
        here('results', 'SPLIT', 'objects') %T>%
        dir.create(recursive = TRUE, showWarnings = FALSE)
    OUTPUT_FIG_DIR <- 
        here('results', 'SPLIT', 'figures') %T>%
        dir.create(recursive = TRUE, showWarnings = FALSE)
}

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
    cat(
        "counts:", length(.genes),
        "genes x", length(.bc),
        "cells | integer? ", all(.samp == floor(.samp)),
        " | range: ", paste(round(range(.samp),3), collapse=" - "), 
        "\n"
    )
    cat("\nobs columns (SAMPLE_KEY must be one of these):\n"); print(colnames(.obs))
    if (SAMPLE_KEY %in% colnames(.obs)) { 
        cat("\nCells per slide:\n"); print(table(.obs[[SAMPLE_KEY]])) 
    }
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
    } else { 
        .a <- assay(sce_xe, XE_COUNTS_ASSAY); src <- paste0("assay '", XE_COUNTS_ASSAY, "'") 
    }
    .samp <- if (inherits(.a, "sparseMatrix")) head(.a@x, 1e4) else head(as.numeric(.a), 1e4)
    cat(
        "\ncounts source = ", src,
        " (", nrow(.a), " genes) | integer? ", all(.samp == floor(.samp)),
        " | range: ", paste(round(range(.samp),3), collapse=" - "), 
        "\n", sep=""
    )
    if (SAMPLE_KEY %in% colnames(colData(sce_xe))) { 
        cat("\nCells per slide:\n"); print(table(colData(sce_xe)[[SAMPLE_KEY]])) 
    }
}

message("\n== Reference object ==")
if (REF_SOURCE == "rda") {
    # e <- new.env(); loaded <- load(REF_RDA, envir = e)
    loaded <- load(REF_RDA)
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

