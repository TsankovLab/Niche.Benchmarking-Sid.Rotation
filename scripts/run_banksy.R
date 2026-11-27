suppressPackageStartupMessages({
    library(here)
    library(magrittr)
    library(tidyverse)
    library(Seurat)
    library(Banksy)
    library(SummarizedExperiment)
    library(SpatialExperiment)
    library(furrr)
    library(scuttle)
    library(scater)
    library(cowplot)
    library(ggplot2)
})
plan(multisession, workers=availableCores())
# Input files
# COORDS_FILEPATH <- here('input_data', 'coords.csv')
RAW_COUNTS_FILEPATH <- here('input_data', 'counts.mtx')
FEATURES_FILEPATH <- here('input_data', 'genes.txt')
BARCODES_FILEPATH <- here('input_data', 'barcodes.txt')
CELL_METADATA_FILEPATH <- here('input_data', 'obs.csv')
# Make SE object
se <- 
    SpatialExperiment(
        assay = 
            list(
                counts = 
                    ReadMtx(
                        mtx = RAW_COUNTS_FILEPATH,
                        features = FEATURES_FILEPATH,
                        cells = BARCODES_FILEPATH,
                        feature.column = 1
                    )
            ),
        sample_id='core_id',
        spatialCoordsNames = c('x_centroid', 'y_centroid'),
        colData = read_csv(CELL_METADATA_FILEPATH, show_col_types=FALSE)
    )
# QC based on total counts
qcstats <- perCellQCMetrics(se)
thres <- quantile(qcstats$total, c(0.05, 0.98))
keep <- (qcstats$total > thres[1]) & (qcstats$total < thres[2])
se <- se[, keep]
# Normalization to mean library size
se <- computeLibraryFactors(se)
aname <- "normcounts"
assay(se, aname) <- normalizeCounts(se, log = FALSE)
# compute banksy clustering
run_Banksy_pipeline <- function(
    se,
    assay_name = 'normcounts',
    param.k_geom,
    param.k_neighbors,
    param.use_agf,
    param.lambda,
    param.npcs,
    param.resolution,
    param.seed,
    ...){
    # Run Banksy on dat
    set.seed(param.seed)
    se %>% 
    Banksy::computeBanksy(
        assay_name = aname,
        compute_agf = param.use_agf,
        k_geom = param.k_geom,
        seed = param.seed
    ) %>% 
    # Compute PCs from Banksy matrix
    Banksy::runBanksyPCA(
        assay_name = aname,
        lambda = param.lambda,
        npcs = param.npcs,
        seed = param.seed
    ) %>% 
    # Run celltype+spatial clustering
    Banksy::clusterBanksy(
        lambda = param.lambda,
        k_geom = param.k_geom,
        k_neighbors = param.k_neighbors,
        resolution = param.resolution,
        seed = param.seed
    )
}
# banksy params to run on
banksy.params <- 
    tribble(
        ~param.resolution, ~param.k_neighbors, ~param.npcs, ~param.seed, ~param.k_geom, ~param.use_agf, ~param.lambda,
        0.6,               50,                 50,          20220716,    30,            TRUE,           0.8,
        0.6,               50,                 50,          20220716,    15,            FALSE,          0,
        0.6,               50,                 50,          20220716,    30,            TRUE,           0.2,
    )
# run banksy with each param set
banksy.objs <- 
    banksy.params %>%
    # tail(2) %>% head(1) %>% 
    # tail(3) %>% head(1) %>% 
    future_pmap(
        .l = .,
        .f = run_Banksy_pipeline,
        se = se,
        .progress = TRUE
    )
# Save cell-cluster assignments as tsv
future_pmap(
    .l = list(banksy.objs),
    .f = 
        function(banksy.obj, ...){
            banksy.obj %>% 
            colData() %>%
            as.data.frame() %>% 
            rownames_to_column('CellID') %>% 
            as_tibble() %>% 
            select(CellID, starts_with('clust_')) %>% 
            pivot_longer(
                -c(CellID),
                names_to='clustering.params',
                values_to='NicheID'
            ) %>% 
            separate_wider_delim(
                clustering.params, 
                delim='_', 
                names=c(NA, 'M', 'lambda', 'kN', 'resolution')
            )
        },
    .progress = TRUE
) %>% 
bind_rows() %>% 
write_tsv(here('results', 'Banksy_niche.assignments.tsv'))

