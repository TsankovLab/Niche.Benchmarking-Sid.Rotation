############################################################
# Dependencies
############################################################
suppressPackageStartupMessages({
    library(tidyverse)
    library(magrittr)
    library(tictoc)
    library(glue)
    library(forcats)
    # library(lubridate)
    library(vegan)
    library(entropy)
    library(lme4)
    # library(broom.mixed)
})

############################################################
# Utilities
############################################################
`%notin%` <- Negate(`%in%`)

check_cached_results <- function(
    results_file,
    force_redo=FALSE,
    return_data=TRUE,
    silence=FALSE,
    p=NULL,
    results_fnc,
    ...){
    # Now check if the results file exists and load it
    tic()
    if (is.null(results_file)) {
        if (silence) { 
            results <- invisible(results_fnc(...))
        } else {
            message("No results file, will just return data") 
            results <- results_fnc(...)
        }
        return_data <- TRUE
    } else {
        output.filetype <- results_file %>% str_extract('\\.[^\\.]*$') 
        if (!silence) { message(output.filetype) }
        if (output.filetype == '.rds') {
            load_fnc <- readRDS
            save_fnc <- saveRDS
        } else if (output.filetype %in% c('.tsv')) {
            load_fnc <- partial(read_tsv, show_col_types=FALSE)
            save_fnc <- write_tsv
        } else if (output.filetype %in% c('.csv')) {
            load_fnc <- partial(read_csv, show_col_types=FALSE)
            save_fnc <- write_csv
        } else {
            stop(glue('Invalid file extesion: {output.filetype}'))
        }
        # silence functions is specified
        if (silence) {
            load_fnc <- quietly(load_fnc)
            save_fnc <- quietly(save_fnc)
        }
        if (file.exists(results_file) & !force_redo) {
            if (!silence) { message(glue('{results_file} exists, not recomputing results')) }
            if (return_data) {
                if (!silence) { message('Loading cached results...') }
                results <- load_fnc(results_file)
            }
        # or force recompute+cache the data and return it
        } else {
            if (file.exists(results_file) & force_redo) {
                if (!silence) { message(glue('{results_file} exists, recomputing results anyways')) }
            } else {
                if (!silence) { message(glue('No cached results, generating: {results_file}')) }
            }
            dir.create(dirname(results_file), recursive=TRUE, showWarnings=FALSE)
            if (silence) { 
                # results <- invisible(results_fnc(...))
                results <- invisible(results_fnc(...)) %T>% save_fnc(results_file)
            } else {
                results <- results_fnc(...) %T>% save_fnc(results_file)
            }
            # If results dont exist or force_redo is TRUE compute + cache results
            # Assumes save_fnc is of fomr save_fnc(result_object, filename)
        }
    }
    if (!is.null(p)) { p() } # update progress bar if specified
    # Or dont save the results, just return the results
    if (!silence) { toc() }
    if (return_data) {
        return(results)
    } else { 
        return(invisible(NULL))
    }
}

nest_and_compute_results <- function(
    input_df,
    summary_fnc,
    grouping_cols,
    ...){
    input_df %>% 
    nest(subset_df = -all_of(grouping_cols)) %>%
    mutate(
        results = 
            future_pmap(
                .l = .,
                .f = summary_fnc,
                ...,
                .progress = TRUE
            )
    ) %>%
    select(-c(subset_df)) %>%
    unnest(results)
}

parse_results_filelist <- function(
    input_dir,
    suffix,
    pattern=NA,
    param_delim='_',
    filename.column.name='filename',
    parse_filepath_to_columns=TRUE,
    ...){
    # !!NOTICE!!
    # This will break if any parameter_dir name has a param_delim character in the name or value, 
    # This shouldnt  break if the filename has a single param_delim character in it 
    # i.e. min_resolution-0.45 is fine when param_delim='-'
    #      min_resolution_0.45 is will break with any value for param_delim not '_'
    suffix_pattern <- glue('*{suffix}$')
    # List all results files that exist
    input_dir %>% 
    list.files(
        pattern=suffix_pattern,
        recursive=TRUE,
        full.names=FALSE
    ) %>% 
    tibble(fileinfo=.) %>%
    mutate(filepath=file.path(input_dir, fileinfo)) %>% 
    {
        if (is.na(pattern)) {
            .
        } else {
            filter(., grepl(pattern, filepath))
        }
    } %>% 
    # Extract param info from directory names into structured columns
    {
        if (parse_filepath_to_columns) {
            mutate(., !!filename.column.name := basename(str_remove(fileinfo, suffix))) %>% 
            mutate(fileinfo=dirname(fileinfo)) %>% 
            separate_longer_delim(
                .,
                fileinfo,
                delim='/'
            ) %>%
            separate_wider_delim(
                fileinfo,
                delim=param_delim,
                too_many="merge",  # in case filenames have delim inside
                too_few="align_start",
                names=
                    c(
                        'Parameter',
                        'Value'
                    )
            ) %>%
            pivot_wider(
                names_from=Parameter,
                values_from=Value
            )
        } else {
            .
        }
    } %>% 
    # Fix column types based on content
    readr::type_convert()
}

############################################################
# Load core and patient level data
############################################################
load_core_metadata <- function() {
    ALL_CELL_METADATA %>% 
    read_csv(show_col_types=FALSE) %>% 
    select(
        tma_id,
        donor_id,
        core_id,
        sex,
        tissue_annotation,
        pmi,
        age, age_category,
    ) %>%
    dplyr::rename(
        'PMI'=pmi,
        'tissue'=tissue_annotation
    ) %>% 
    distinct() %>% 
    mutate(
        tma_id = factor(tma_id), 
        sex = 
            fct_relabel(
                factor(sex),
                ~ case_when(
                    .x == 'M' ~ 'Male',
                    .x == 'F' ~ 'Female',
                    .default=NA
                )
            ),
        tissue =
            fct_relabel(
                factor(tissue),
                ~ case_when(
                    .x == 'V'    ~ 'Vascular',
                    .x == 'A'    ~ 'Alveolar',
                    .x == 'B'    ~ 'Bronchial',
                    .x == 'None' ~ 'None',
                    .default=NA
                )
            )
    )
}

pivot_assignments_for_plotting <- function(all_cell_assignments_df){
    all_cell_assignments_df %>%
    pivot_wider(
        names_from=c(Niche.Method, Niche.Params),
        names_prefix='Niche_',
        names_sep='|||',
        values_from=Niche
    ) %>% 
    pivot_longer(
        c(CellType, starts_with('Niche_')),
        # c(CellType, Niche),
        names_to='annotation',
        names_prefix='Niche_',
        values_to='annotation.group'
    ) %>% 
    separate_wider_delim(
        annotation,
        delim='|||',
        names=c('annotation', 'annotation.params'),
        too_few='align_start'
    )
}

############################################################
# Load all cell-level annotation data
############################################################
load_all_cell_metadata <- function(){
    ALL_CELL_METADATA %>% 
    read_csv(show_col_types=FALSE) %>% 
    dplyr::rename('CellID'=cell_id) %>%
    select(
        c(
            core_id,
            CellID,
            x_centroid,
            y_centroid,
            cell_area,
            nucleus_area,
            nucleus_count,
            log1p_n_genes_by_counts,
            log1p_total_counts,
            n_genes
        )
    )
}

load_all_celltype_annotations <- function(){
    ALL_CELLTYPES_FILEPATH %>% 
    read_tsv(show_col_types=FALSE) %>% 
    select(-c(CoreID, Core_X, Core_Y))
}

load_vima_niches <- function(){
    here('results/niche_results/VIMA/n.top.genes_100/pixel.size_5/patch.size_40/patch.stride_10/patch_metadata.tsv') %>% 
    read_tsv(
        show_col_types = FALSE,
        skip = 1, 
        col_names = 
            c(
                'PatchID',
                'core_id', 
                'patch_x', 'patch_y',
                'patch_x_microns', 'patch_y_microns', 'patch_size',
                'reconstruction_MSE',
                'microniche_age_coeff', 'microniche_age_fdr'
            )
    ) %>%
    select(
        PatchID,
        core_id,
        patch_x_microns, patch_y_microns, patch_size,
        microniche_age_coeff, microniche_age_fdr
    ) %>% 
    mutate(
        patch_x_end_microns = patch_x_microns + patch_size,
        patch_y_end_microns = patch_y_microns + patch_size
    ) %>%
    # map patches to niches 
    mutate(
        Niche = 
            cut(
                microniche_age_coeff,
                breaks = 20, # ehh same as banksy idk
                # ordered_result = TRUE
                labels = FALSE
            )
    ) %>% 
    mutate(Niche = glue('Niche_{Niche}'), Niche) %>% 
    # mapp cells to patches their centroids are within 
    inner_join(
        load_all_cell_metadata() %>% select(CellID, core_id, x_centroid, y_centroid),
        by = 
            join_by(
                core_id, 
                between(y$x_centroid, x$patch_x_microns, x$patch_x_end_microns), 
                between(y$y_centroid, x$patch_y_microns, x$patch_y_end_microns)
            )
    ) %>%
    select(
        CellID,
        Niche
    ) %>% 
    add_column(Niche.Params = 'genes>100, patch.size=40px, pixel.size=5um') %>% 
    add_column(Niche.Method = 'VIMA')
}

combine_all_cell_assignments <- function(){
    # VIMA Niches
    load_vima_niches() %>% 
    # SOAPY niches
    bind_rows(
        SOAPY_NICHES_FILEPATH %>% 
        read_csv(show_col_types=FALSE) %>% 
        dplyr::rename('CellID' = cell_id, 'Niche' = C_niche) %>% 
        mutate(Niche = glue('Niche_{Niche}')) %>% 
        add_column(
            Niche.Params = 'from paper',
            Niche.Method='SOAPy'
        )
    ) %>%
    bind_rows(
        BANKSY_NICHES_FILEPATH %>% 
        read_tsv(show_col_types=FALSE) %>% 
        filter(lambda == 'lam0.8') %>% 
        mutate(Niche.Params=glue('{M}, {lambda}, {kN}, {resolution}')) %>%
        select(-c(M, lambda, kN, resolution)) %>%
        dplyr::rename('Niche' = NicheID) %>% 
        mutate(Niche = glue('Niche_{Niche}')) %>% 
        add_column(Niche.Method='Banksy')
    ) %>% 
    # general per-cell metadata
    inner_join(load_all_cell_metadata(), by='CellID') %>% 
    # Vignesh celltypes
    inner_join(load_all_celltype_annotations(), by='CellID')
}

load_all_cell_assigments <- function(force_redo=FALSE, ...){
    check_cached_results(
        results_file=ALL_CELL_ANNOTATIONS_FILEPATH,
        results_fnc=combine_all_cell_assignments,
        force_redo=force_redo,
        ...
    )
}

############################################################
# Compute all frequency vectors
############################################################
compute_proportions <- function(
    subset_df,
    colname,
    group_col='core_id',
    suffix='',
    ...){
    grouped_props <- 
        subset_df %>% 
        dplyr::rename('annotation.group' = colname) %>% 
        group_by(!!sym(group_col), annotation.group) %>% 
        summarize(n_cells = n(), .groups = 'drop_last') %>% 
        mutate(freq = n_cells / sum(n_cells)) %>%
        ungroup() %>%
        mutate(annotation.group = glue('{annotation.group}{suffix}'))
    global_props <- 
        grouped_props %>%
        group_by(annotation.group) %>%
        summarize(n_cells = sum(n_cells)) %>% 
        mutate(freq = n_cells / sum(n_cells)) %>%
        add_column(!!sym(group_col) := 'global')
    bind_rows(
        grouped_props,
        global_props
    ) %>%
    add_column(annotation = colname)
}

compute_cell_frequencies <- function(subset_df, ...){
    celltype_core_freqs <- 
        subset_df %>% 
        compute_proportions('CellType', ...)
    niche_core_freqs <- 
        subset_df %>% 
        compute_proportions('Niche', ...)
    joint_core_freqs <- 
        subset_df %>% 
        mutate(Joint = glue('{Niche} + {CellType}')) %>% 
        compute_proportions('Joint', ...)
    bind_rows(
        celltype_core_freqs,
        niche_core_freqs,
        joint_core_freqs
    )
}

compute_all_cell_frequencies <- function(all_cell_assignments_df, ...){
    all_cell_assignments_df %>%
    nest_and_compute_results(
        summary_fnc = compute_cell_frequencies,
        group_col = 'core_id',
        grouping_cols = 
            c(
                'Niche.Method',
                'Niche.Params'
            )
    )
}

load_all_cell_frequencies <- function(force_redo=FALSE, ...){
    check_cached_results(
        results_file=ALL_CELL_FREQUENCIES_FILEPATH,
        force_redo=force_redo,
        results_fnc=compute_all_cell_frequencies,
        ...
    )
}

############################################################
# Summarize Frequency Vectors
############################################################
compute_frequency_summaries <- function(subset_df, ...){
    subset_df %>%
    left_join(
        # global frequencies for chiq test
        subset_df %>% 
        filter(core_id == 'global') %>%
        dplyr::rename('global.expectation' = freq) %>%
        select(annotation, annotation.group, global.expectation),
        by = c('annotation.group', 'annotation')
    ) %>% 
    group_by(
        annotation,
        core_id # include the "global" group for all cores together
    ) %>%
    add_count() %>% 
    filter(n > 1) %>% 
    summarize(
        n_groups          = n_distinct(annotation.group),
        entropy_mm        = entropy.MillerMadow(freq),
        diversity.shannon = vegan::diversity(freq, index = 'shannon'),
        diversity.simpson = vegan::diversity(freq, index = 'simpson'),
        chisq.p           = chisq.test(freq, global.expectation)$p.value,
        .groups = 'drop'
    ) %>%
    pivot_longer(
        -c(core_id, annotation),
        names_to = 'summary_stat',
        values_to = 'stat_value'
    )
}

compute_all_frequency_summaries <- function(all_cell_frequencies_df, ...){
    all_cell_frequencies_df %>%
    nest_and_compute_results(
        summary_fnc = compute_frequency_summaries,
        group_col = 'core_id',
        grouping_cols = 
            c(
                'Niche.Method',
                'Niche.Params'
            )
    )
}

load_all_frequency_summaries <- function(force_redo=FALSE, ...){
    check_cached_results(
        results_file=ALL_CELL_FREQUENCY_SUMMARIES_FILEPATH,
        force_redo=force_redo,
        results_fnc=compute_all_frequency_summaries,
        ...
    )
}

############################################################
# Build models to predict compositional features from core demographics
############################################################
build_all_models <- function(
    all_cell_frequencies_df,
    all_summaries_df,
    core_metadata,
    ...){
    all_cell_frequencies_df %>% 
    dplyr::rename('y' = freq) %>% 
    filter(y > 0) %>%
    nest(ys = -c(Niche.Method, annotation, annotation.group)) %>% 
    bind_rows(
        all_summaries_df %>% 
        dplyr::rename('annotation.group' = summary_stat, 'y' = stat_value) %>% 
        nest(ys = c(core_id, y))
    ) %>% 
    mutate(nrows=pmap_int(.l=list(ys), .f=~ nrow(.x))) %>% 
    filter(nrows > 20) %>% 
    select(-c(Niche.Params)) %>% 
    mutate(
        modelling = 
            future_pmap(
                .l=.,
                .progress = TRUE,
                .f=
                    function(ys, core_metadata, ...){
                        inner_join(ys, core_metadata, by = 'core_id') %>% 
                        lmer(y ~ age + sex + tissue + PMI + (1 | donor_id), data=.) %>% 
                        summary() %>%
                        coef() %>%
                        as.data.frame() %>% 
                        rownames_to_column('variable') %>%
                        tibble()
                    },
                core_metadata = core_metadata
        )
    ) %>%
    unnest(modelling)
}
