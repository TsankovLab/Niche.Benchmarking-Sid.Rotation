############################################################
# Dependencies
############################################################
suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
    library(ggh4x)
    library(GGally)
    library(patchwork)
    # library(ggfx)
    library(shadowtext)
    library(viridis)
    # library(variancePartition) # for canCorPairs() 
})

############################################################
# Formatting utilities
############################################################
make_ggtheme <- function(...){
    theme(
        panel.grid.major=element_blank(), 
        panel.grid.minor=element_blank(), 
        panel.background=element_blank(),
        axis.line=
            element_line(
                color="black",
                linewidth=1/2.13
            ),
        axis.ticks=
            element_line(
                color="black",
                linewidth=1/2.13
            ),
        axis.ticks.length=unit(3, "pt"),
        axis.title=
            element_text(
                family="sans",
                face="bold",
                color="black",
                size=10
            ),
        axis.text=
            element_text(
                family="sans",
                face="bold",
                color="black",
                size=8
            ),
        ...
    )
}

###################################################
# Modified quartabs render_tabset() function
###################################################
make_tabset_div <- function(
    level,
    pills=FALSE,
    tabset_width="default") {
    stopifnot(
    "`pills` must be a single logical value." =
        is.logical(pills) &&
            length(pills) == 1L &&
            !is.na(pills),
    "`tabset_width` must be one of 'default', 'fill', or 'justified'." =
        is.character(tabset_width) &&
            length(tabset_width) == 1L &&
            !is.na(tabset_width) &&
            tabset_width %in% c("default", "fill", "justified")
    )
    classes <- ".panel-tabset"
    if (isTRUE(pills)) {
    classes <- c(classes, ".panel-tabset-pills")
    }
    if (identical(tabset_width, "fill")) {
    classes <- c(classes, ".panel-fill")
    }
    if (identical(tabset_width, "justified")) {
    classes <- c(classes, ".panel-tabset-justified")
    }
    fence <- rep(':', level) %>% paste0(collapse='')
    paste0(fence, " {", paste(classes, collapse = " "), "}")
    # paste0("::: {", paste(classes, collapse = " "), "}")
}

make_fence <- function(level, bottom=FALSE){
    fence <- strrep(":", level)
    if (bottom) {
        cat(fence, "\n\n", sep="")
    } else {
        cat(fence, " {.panel-tabset}\n\n", sep="")
    }
}

make_heading <- function(label, level){
    stopifnot(
        "`level` must be an integer from 1 through 7." =
            length(level) == 1L &&
            !is.na(level) &&
            level == as.integer(level) &&
            level >= 1L &&
            level <= 7L
    )
    header <- 
        paste0(
            strrep("#", as.integer(level)),
            " ",
            as.character(label)
        )
    cat(header, '\n\n', sep="")
}

render_tabsets_recursively <- function(
    data,
    tabset_vars,
    output_var,
    hlevel,
    flevel,
    ...){
    current.variable <- tabset_vars[1]
    # recursive case, keep descending + printing titles until the bottom is reached
    if (length(tabset_vars) == 1) {
        make_fence(flevel)
        data[[current.variable]] %>%
        { if (is.factor(.)) { levels(.) } else { unique(.) } } %>% 
        list() %>% 
        pmap(
            .l=.,
            .f=
                function(current.value, current.variable, hlevel) {
                    # print(glue('{current.variable}, {current.value}, {hlevel}'))
                    make_heading(current.value, hlevel)
                    data %>% 
                    filter(!!sym(current.variable) == current.value) %>% 
                    pull(output_var) %>%
                    {.[[1]]} %>% 
                    print()
                    cat('\n\n')
                },
            current.variable=current.variable,
            hlevel=hlevel
        )
        make_fence(flevel, bottom=TRUE)
    } else {
        make_fence(flevel)
        # pmap(
        #     .l=list(current.value=unique(data[[current.variable]])),
        data[[current.variable]] %>%
        { if (is.factor(.)) { levels(.) } else { unique(.) } } %>% 
        list() %>% 
        pmap(
            .l=.,
            .f=
                function(current.value, data, current.variable, hlevel, ...){
                    # print(glue('{current.variable}, {current.value}, {hlevel}'))
                    make_heading(current.value, hlevel)
                    data %>% 
                    filter(!!sym(current.variable) == current.value) %>% 
                    render_tabsets_recursively(
                        hlevel=hlevel+1,
                        ...
                    )
                },
            current.variable=current.variable,
            data=data,
            tabset_vars=tabset_vars[2:length(tabset_vars)],
            output_var=output_var,
            flevel=flevel-1,
            hlevel=hlevel,
            ...
        )
        make_fence(flevel, bottom=TRUE)
    }
}

custom_render_tabset <- function(
    data,
    tabset_vars,
    output_var='figures',
    starting.hlevel=2,
    ...){
    # get nesting info
    current.variable <- tabset_vars[1]
    starting.fence.level <- length(tabset_vars) - 1 + 3
    # print quarto section headers 
    cat('\n\n')
    make_fence(starting.fence.level)
    if (length(tabset_vars) == 1) {
        data[[current.variable]] %>%
        { if (is.factor(.)) { levels(.) } else { unique(.) } } %>% 
        list() %>% 
        pmap(
            .progress=TRUE,
            .l=.,
            .f=
                function(current.value, data, current.variable, hlevel, ...){
                    make_heading(current.value, hlevel)
                    data %>% 
                    filter(!!sym(current.variable) == current.value) %>% 
                    pull(output_var) %>%
                    {.[[1]]} %>% 
                    print()
                    cat('\n\n')
                },
            data=data,
            current.variable=current.variable,
            hlevel=starting.hlevel,
            ...
        )
        make_fence(starting.fence.level, bottom=TRUE)
        cat('\n\n')
    } else {
        data[[current.variable]] %>%
        { if (is.factor(.)) { levels(.) } else { unique(.) } } %>% 
        list() %>% 
        pmap(
            # .progress=TRUE,
            .l=.,
            .f=
                function(current.value, data, current.variable, hlevel, ...){
                    # print(glue('{current.variable}, {current.value}, {hlevel}'))
                    make_heading(current.value, hlevel) 
                    data %>% 
                    filter(!!sym(current.variable) == current.value) %>% 
                    render_tabsets_recursively(
                        hlevel=hlevel+1,
                        ...
                    )
                },
            # ...,
            data=data,
            tabset_vars=tabset_vars[2:length(tabset_vars)],
            output_var=output_var,
            current.variable=current.variable,
            flevel=starting.fence.level-1,
            hlevel=starting.hlevel,
        )
        make_fence(starting.fence.level, bottom=TRUE)
        cat('\n\n')
    }
}

###################################################
# Make actualy plots
###################################################
make_barplot <- function(cell_annotations, ...){
    cell_annotations %>% 
    select(NicheID, core_id, CellType, sex, tissue_annotation) %>%
    pivot_longer(-c(NicheID), names_to='category', values_to='value') %>% 
    mutate(NicheID=glue('Niche_{NicheID}') %>% fct) %>% 
    count(NicheID, category, value) %>% 
    group_by(NicheID, category) %>% 
    mutate(pct=n / sum(n)) %>% 
    mutate(ypos=1 - (cumsum(pct) - pct/2)) %>%  # percentage label position on figure
    ungroup() %>% 
    {
        ggplot(
            data=.,
            aes(x=NicheID, y=pct, fill=value)
        ) + 
        geom_col(position='stack') +  # stacked bar plot
        facet_grid(rows=vars(category), scales = 'fixed') +
        geom_text(
            aes(
                label=scales::percent(pct, accuracy=0.1),
                y=ypos
            ),
            vjust=0.5,    # nudge above top of bar
            size = 2
        ) + 
        scale_y_continuous(labels=scales::percent) +
        guides(fill=guide_legend(ncol=3)) +
        make_ggtheme() +
        theme(
            axis.text.x=element_text(angle=45, vjust=1, hjust=1),
            axis.title.y=element_blank()
        )
    }
}

make_single_heatmap_row <- function(
    plot_idx,
    df,
    nesting_vars,
    feature_color_maps,
    label_column,
    ggh4x.facet.nestline = element_line(linwdith = 0.4, colour = "black", linetype = 'dashed'),
    palette_direction = 1,
    text_vjust = 0.5,
    text_size = 3,
    ...) {
    feature_variable <- names(feature_color_maps)[[plot_idx]]
    palette          <- feature_color_maps[[plot_idx]]
    include_facets   <- plot_idx == 1
    df %>% 
    add_column(feature = feature_variable) %>% 
    {
        ggplot(
            data = .,
            mapping = 
                aes(
                    x = .[[label_column]],
                    y = feature,
                    fill = .[[feature_variable]]
                )
        ) +
        geom_tile(colour = "white") +
        # geom_text(
        #     aes(label = .[[feature_variable]]),
        #     vjust    = text_vjust,
        #     size     = text_size,
        #     # make text legible across light/dark backgrounds
        #     colour   = "black", 
        #     fill     = 'white',
        #     # fontface = "bold",
        #     stroke   = 1.8
        # ) + 
        ## outline layer (larger size, opposite colour)
        # geom_text(
        #     aes(label = .[[feature_variable]]),
        #     fontface = "bold",
        #     colour   = "black",
        #     size     = text_size + 1
        # ) +
        # geom_text(
        #     aes(label = .[[feature_variable]]),
       #     fontface = "bold",
        #     colour   = "white",
        #     size     = text_size
        # ) +
        geom_shadowtext(
            mapping  = aes(label = .[[feature_variable]]),
            colour   = "white", # text colour (you could make this dynamic)
            bg.color = "black",
            fontface = "bold",
            bg.r     = 0.25,
            size     = text_size
        ) +
        # create nested facets for the hetmap to groups samples using categorical variables
        facet_nested(
            formula(sprintf('~ %s', paste0(nesting_vars, collapse=' + '))),
            scales = 'free_x',
            space = 'free_x'
        ) +
        scale_x_discrete(expand = c(0, 0)) +
        # color this heatmap with the specified heat palette 
        scale_fill_viridis_c(
            option = palette,
            direction = palette_direction
        ) +
        labs(fill = feature_variable) +
        make_ggtheme() +
        theme(
            axis.title = element_blank(),
            ...
        )
    } %>%
    # skip drawing facet strips for all plots after the top one
    {
        if (include_facets) {
            . + 
            theme(
                ggh4x.facet.nestline = ggh4x.facet.nestline
            )
        } else {
            . +
            theme(
                strip.background = element_blank(),
                strip.text = element_blank()
            )
        }
    }
}

make_full_heatmap <- function(
    df,
    nesting_vars,
    feature_color_maps,
    label_column,
    hspace,
    ...){
    df %>% 
    # sort x-axis by specified variables in specified order
    arrange(!!!syms(c(nesting_vars, names(feature_color_maps)))) %>% 
    # make x-axis ticks a factor in the same order as sorting y all the nesting + feture vars
    mutate(across(.cols=c(label_column), .fns=~ fct_reorder(., seq_along(.)))) %>% 
    # make one single-row heatmap per feature_variable
    pmap(
        .l = list(plot_idx = seq_along(names(feature_color_maps))),
        .f = make_single_heatmap_row,
        df = .,
        nesting_vars = nesting_vars,
        feature_color_maps = feature_color_maps,
        label_column = label_column,
        ...
    ) %>%
    # wrap all the hetamaps together so they look like a single cohesive plot
    wrap_plots(
        ncol = 1,
        hspace = hspace, 
        # guides = 'collect',
        guides = 'keep',
        axes = 'collect_x'
    )
}

plot_cell_feature_distributions <- function(
    plot_df,
    annotation,
    annotation.params,
    ...){
    plot_df %>%
    {
        ggplot(
            data = .,
            aes(
                x=annotation.group,
                y=value
            )
        ) +
        geom_boxplot() +
        facet_grid(
            rows=vars(feature),
            scales='free_y'
        ) +
        geom_hline(
            data = 
                . %>% 
                group_by(feature) %>% 
                summarize(mean=mean(value)),
            aes(yintercept=mean),
            linetype='dashed',
            linecolor='red',
            linewidth=0.5
        ) +
        labs(
            title = annotation,
            subtitle = annotation.params
        ) +
        make_ggtheme() +
        theme(
            axis.text.x = element_text(angle=45, hjust=1, vjust=1),
            axis.title = element_blank()
        )
    }
}

plot_cells_spatial <- function(
    plot_df,
    annotation,
    annotation.params,
    ...){
    group_names <- levels(factor(plot_df$annotation.group))
    cols <- Polychrome::palette36.colors(length(group_names))
    names(cols) <- group_names
    ggplot(
        data = plot_df,
        mapping = 
            aes(
                x = x_centroid,
                y = y_centroid
            )
    ) +
    geom_point(
        aes(
            color = annotation.group,
            size = cell_area,
            alpha = log1p_total_counts,
        )
    ) +
    scale_color_manual(values = cols) +
    scale_size_continuous(range = c(0.2, 2)) +
    scale_alpha_continuous(range = c(0.05, 0.95)) +
    facet_wrap(
        ~ core_id, 
        ncol = 10,
        # nrow = 7,
        scales = 'free'
    ) +
    labs(
        title = annotation,
        subtitle = annotation.params
    ) +
    make_ggtheme() +
    theme(
        legend.position = 'right',
        strip.text = element_text(size=10),
        legend.text = element_text(size=10),
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
    )
}

make_basic_heatmap <- function(
    df,
    x_var,
    y_var,
    fill_var,
    palette='magma',
    text_size=NULL,
    nest_formula=NULL, nrow=NULL, ncol=NULL, space='fixed', scales='fixed',
    ...){
    df %>% 
    {
        ggplot(
            data = ., 
            aes(x=.data[[x_var]], y=.data[[y_var]], fill=.data[[fill_var]])
        ) +
        # geom_tile(colour = "white") +
        geom_tile() +
        # create nested facets for the hetmap to groups samples using categorical variables
        scale_x_discrete(expand = c(0, 0, 0, 0)) +
        # color this heatmap with the specified heat palette 
        scale_fill_viridis_c(
            option = palette,
            direction = 1
        ) +
        labs(fill = fill_var) +
        make_ggtheme() +
        theme(
            axis.title = element_blank(),
            ...
        )
    } %>% 
    {
        if (!is.null(text_size)) {
            . +
            geom_shadowtext(
                mapping  = aes(label = .data[[fill_var]]),
                colour   = "white", # text colour (you could make this dynamic)
                bg.color = "black",
                fontface = "bold",
                bg.r     = 0.25,
                size     = text_size
            )
        } else {
            .
        }
    } %>% 
    {
        if (!is.null(nest_formula)) { 
            . + 
            facet_wrap(
                vars(!!sym(nest_formula)),
                nrow=nrow,
                ncol=ncol,
                scales = scales,
                space = space
            )
        } else {
            .
        }
    }
}

plot_relative_abundance_heatmaps <- function(
    plot_df,
    cell_scale,
    annotation,
    annotation.method,
    annotation.params,
    ...){
    if (annotation == 'Joint') {
        plot_df <- 
            plot_df %>% 
            separate_wider_delim(
                annotation.group,
                delim = ' + ',
                names=c('Niche', 'Celltype')
            )
        if (cell_scale == 'All Cores') {
            relative_abundance_heatmap <- 
                plot_df %>% 
                make_basic_heatmap(
                    x_var='Niche',
                    y_var='Celltype',
                    fill_var='value',
                    text_size=1,
                    axis.text.x=element_text(angle=45, hjust=1, vjust=1)
                )
        } else {
            relative_abundance_heatmap <- 
                plot_df %>% 
                make_basic_heatmap(
                    x_var='Niche',
                    y_var='Celltype',
                    fill_var='value',
                    text_size=1,
                    nest_formula='core_id', scales='fixed', nrow=10,
                    axis.text.x=element_text(angle=45, hjust=1, vjust=1)
                )
        }
    } else {
        relative_abundance_heatmap <- 
            plot_df %>% 
            make_basic_heatmap(
                x_var='annotation.group',
                y_var='core_id',
                fill_var='value',
                scales='free_x',
                axis.text.x=element_text(angle=45, hjust=1, vjust=1)
            )
    }
    relative_abundance_heatmap +
    labs(
        title = annotation.method,
        subtitle = annotation.params
    )
}

plot_frequency_summaries <- function(
    plot_df,
    annotation,
    annotation.method,
    annotation.params,
    ...){
    plot_df %>% 
    filter(core_id != 'global') %>% 
    {
        ggplot(
            data = .,
            aes(
                x='annotation',
                y=value,
                fill=annotation.method
            )
        ) +
        geom_boxplot() +
        geom_point(
            data = . %>% filter(core_id == 'global'),
            mapping = aes(x=core_id, color='red'),
            size = 2, 
            alpha = 0.7
        ) +
        # create nested facets for the hetmap to groups samples using categorical variables
        facet_nested(
            formula('feature ~ .'),
            scales = 'free_y'
            # space = 'free_y'
        ) +
        scale_x_discrete(expand = c(0, 0, 0, 0)) +
        labs(
            title = annotation.method,
            subtitle = annotation.params
        ) +
        # color this heatmap with the specified heat palette 
        make_ggtheme() +
        theme(
            axis.title = element_blank(),
            axis.text.x =  element_blank()
            # axis.text.x=element_text(angle=45, hjust=1, vjust=1)
        )
    }
}

plot_core_similarity <- function(plot_df, ...){
    ggplot(
        plot_df,
        aes(
            x = core_id.x,
            y = core_id.y,
            fill = value
        )
    ) +
    geom_tile() +
    facet_nested(
        formula('~ annotation.method + annotation.params'),
        nest_line = element_line(colour = "black")
    ) +
    make_ggtheme() +
    theme(
        axis.title = element_blank(), 
        axis.text.x = element_text(angle=45, hjust=1, vjust=1)
    )
}

plot_model_results <- function(
    plot_df,
    annotation,
    annotation.method,
    annotation.params,
    nrow=3,
    ...){
    ggplot(
        data = plot_df,
        aes(
            x=model_outcome,
            y=log.p.adjust,
            fill=term
        )
    ) +
    geom_col() +
    # geom_smooth(method='lm') +
    facet_grid(cols=vars(term)) +
    # geom_boxplot() +
    # facet_nested(Niche.method ~ variable) +
    labs(
        title = annotation.method,
        subtitle = annotation.params
    ) +
    make_ggtheme() +
    theme(axis.text.x=element_text(angle=45, hjust=1, vjust=1))
}

