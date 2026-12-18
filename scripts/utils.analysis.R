############################################################
# Dependencies
############################################################
suppressPackageStartupMessages({
    library(vegan)
    library(entropy)
    library(lme4)
    library(lmerTest)
    library(broom.mixed)
})

############################################################
# Summarize Frequency Vectors
############################################################
compute_frequency_summaries <- function(subset_df, ...){
    n_total_groups <- length(unique(subset_df$annotation.group))
    subset_df %>%
    left_join(
        # global frequencies for chiq test
        subset_df %>% 
        filter(core_id == 'global') %>%
        dplyr::rename('global.expectation' = freq) %>%
        select(annotation.group, global.expectation),
        by = c('annotation.group')
    ) %>% 
    group_by(core_id) %>% # includes the "global" group for all cores together
    add_count() %>% 
    filter(n > 1) %>% 
    summarize(
        frac.groups.detected = n_distinct(annotation.group) / n_total_groups,
        entropy.mm           = entropy.MillerMadow(freq),
        diversity.shannon    = vegan::diversity(freq, index = 'shannon'),
        diversity.simpson    = vegan::diversity(freq, index = 'simpson'),
        total.difference     = sum(abs(freq - global.expectation)),
        log10.chisq.p        = -log10(chisq.test(freq, global.expectation)$p.value),
        jensen.vs.global     = sqrt(philentropy::JSD(rbind(freq, global.expectation), unit = "log2")),
        .groups = 'drop'
    )
}

compute_all_frequency_summaries <- function(all_cell_frequencies_df, ...){
    all_cell_frequencies_df %>%
    nest_and_compute_results(
        summary_fnc = compute_frequency_summaries,
        grouping_cols = 
            c(
                'annotation',
                'annotation.method',
                'annotation.params'
            ),
        ...
    )
}

load_all_frequency_summaries <- function(force_redo=FALSE, ...){
    check_cached_results(
        results_file=ALL_CELL_FREQUENCY_SUMMARIES_FILEPATH,
        force_redo=force_redo,
        results_fnc=compute_all_frequency_summaries,
        ...
    ) %>%
    pivot_longer(
        where(is.numeric),
        names_to='feature',
        values_to='value'
    )
}

############################################################
# Compare Frequency Vectors
############################################################
compare_core_frequencies <- function(subset_df, ...){
    subset_df %>%
    complete(core_id, annotation.group, fill = list(freq = 0)) %>% 
    arrange(core_id, annotation.group) %>% 
    nest(freqs = -c(core_id)) %>% 
    cross_join(., ., suffix=c('.x', '.y')) %>% 
    mutate(
        pair_idx = 
            pmap_chr(
                .l=list(core_id.x, core_id.y), 
                .f=
                    function(core_id.x, core_id.y, ...) {
                        paste0(sort(c(core_id.x, core_id.y)), collapse='_')
                    }
            )
    ) %>%
    distinct(pair_idx, .keep_all=TRUE) %>% 
    mutate(
        similarities = 
            pmap(
                .l=.,
                .f= 
                    function(freqs.y, freqs.x, ...) {
                        inner_join(
                            freqs.x,
                            freqs.y,
                            by='annotation.group',
                            suffix=c('.x', '.y')
                        ) %>%
                        summarize(
                            n.groups          = sum(freq.x == 0) - sum(freq.y == 0),
                            total.difference  = sum(abs(freq.x - freq.y)),
                            log10.chisq.p     = -log10(chisq.test(freq.x, freq.y)$p.value),
                            jensen.shannen    = sqrt(philentropy::JSD(rbind(freq.x, freq.y), unit = "log2"))
                        ) %>% 
                        pivot_longer(
                            where(is.numeric),
                            names_to='similarity.metric',
                            values_to='value'
                        )
                    }
            )
    ) %>% 
    unnest(similarities) %>% 
    select(-c(pair_idx, freqs.x, freqs.y))
}

compare_all_core_frequencies <- function(all_cell_frequencies_df, ...){
    all_cell_frequencies_df %>%
    select(-c(cell_scale, n_cells)) %>%
    nest_and_compute_results(
        summary_fnc = compare_core_frequencies,
        grouping_cols = 
            c(
                'annotation',
                'annotation.method',
                'annotation.params'
            ),
        ...
    )
}

load_all_frequency_comparisons <- function(force_redo=FALSE, ...){
    check_cached_results(
        results_file=ALL_CELL_FREQUENCY_COMPARISONS_FILEPATH,
        force_redo=force_redo,
        results_fnc=compare_all_core_frequencies,
        ...
    )
}

compute_all_clustering_similarities <- function(all_cell_assignments_df, ...){
    all_cell_assignments_df %>% 
    bind_rows(all_cell_assignments_df %>% mutate(core_id = 'global')) %>% 
    select(CellID, core_id, annotation, annotation.params, annotation.group) %>%
    nest(assignments = c(CellID, core_id, annotation.group)) %>% 
    cross_join(
        .,
        .,
        suffix=c('.x', '.y')
    ) %>% 
    filter(annotation.x != annotation.y) %>% 
    mutate(
        similarities =
            future_pmap(
                .l=.,
                .f=
                    function(assignments.x, assignments.y, ...) {
                        inner_join(
                            assignments.x,
                            assignments.y,
                            by = join_by(CellID, core_id),
                            suffix = c('.x', '.y')
                        ) %>%
                        filter(!is.na(annotation.group.x) & !is.na(annotation.group.y)) %>% 
                        group_by(core_id) %>% 
                        summarize(
                            # normalizedMutulaInfo = 
                            #     aricode::NMI(annotation.group.x, annotation.group.y),
                            adjRandIndex = 
                                mclust::adjustedRandIndex(annotation.group.x, annotation.group.y)
                        ) %>% 
                        pivot_longer(
                            where(is.numeric),
                            names_to='similarity.metric',
                            values_to='value'
                        )
                     }
            )
    ) %>%
    select(-c(assignments.x, assignments.y)) %>%
    unnest(similarities)
}

load_all_clustering_similarities <- function(force_redo=FALSE, ...){
    check_cached_results(
        results_file=ALL_CLUSTERING_SIMILARITIES_FILEPATH,
        force_redo=force_redo,
        results_fnc=compute_all_clustering_similarities,
        ...
    )
}

############################################################
# Build models to predict compositional features from core demographics
############################################################
build_all_models <- function(
    all_cell_frequencies_df,
    all_summaries_df,
    core_metadata_df,
    ...){
    all_cell_frequencies_df %>% 
    dplyr::rename('y' = freq) %>% 
    filter(y > 0) %>%
    bind_rows(
        all_summaries_df %>% 
        dplyr::rename('y' = value, 'annotation.group' = feature)
    ) %>% 
    nest(ys = -c(annotation, annotation.method, annotation.params, annotation.group)) %>% 
    mutate(
        is_worth_modelling = 
            pmap_lgl(
                .l=list(ys),
                .f=
                    function(ys, ...) {
                        to_keep <- TRUE 
                        if (nrow(ys) < 20) { to_keep <- FALSE } 
                        if ((sum(ys$y == 0) / length(ys)) > 0.4) { to_keep <- FALSE } 
                        # if ((var(ys) / range(ys)) < 0 ) { to_keep <- FALSE } 
                        return(to_keep)
                    }
            )
    ) %>% 
    filter(is_worth_modelling) %>% 
    mutate(
        modelling = 
            future_pmap(
                .progress = TRUE,
                core_metadata_df = core_metadata_df,
                .l=.,
                .f=
                    function(ys, core_metadata_df, ...){
                        inner_join(ys, core_metadata_df, by = 'core_id') %>% 
                        lmer(y ~ age + PMI + sex + tissue + (1 | donor_id), data=.) %>% 
                        broom.mixed::tidy(effects = 'fixed') %>%
                        tibble()
                    }
        )
    ) %>%
    unnest(modelling) %>% 
    group_by(annotation, annotation.method, annotation.params) %>% 
    mutate(log.p.adjust = -log10(p.adjust(p.value, method='BH'))) %>% 
    ungroup() %>% 
    dplyr::rename('model_outcome' = annotation.group) %>% 
    select(-c(is_worth_modelling, effect, ys))
}

