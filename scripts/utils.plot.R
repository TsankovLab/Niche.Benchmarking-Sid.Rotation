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

build_axis_fnc <- function(
    figure,
    scale.mode,
    scale.axis,
    limits){
    # fetch axis data to check if data is discerete or not
    scale.data <- rlang::eval_tidy(rlang::quo_squash(figure@mapping[[scale.axis]]), figure@data)
    # Determine axis type
    axis.type <- 
        case_when(
            scale.mode == 'pct'      ~ 'continuous', # percentage
            scale.mode == 'm'        ~ 'continuous', # large numbers
            scale.mode == 'mb'       ~ 'continuous', # larger numbers in megabases
            scale.mode == 'log10'    ~ 'log10',
            is.character(scale.data) ~ 'discrete',
            is.factor(scale.data)    ~ 'discrete',
            scale.mode == 'discrete' ~ 'discrete',
            # scale.mode == 'binned'   ~ 'binned',
            scale.mode == ''         ~ 'continuous'
        )
    # build axis scaling functiona name for ggplot2 and eval to return function object
    glue('scale_{scale.axis}_{axis.type}') %>%
    as.symbol() %>%
    eval()

}

scale_axis <- function(
    figure,
    scale.axis='x',
    scale.mode='',
    log.base=10,
    axis.label.accuracy=0.1,
    n.breaks=NULL,
    limits=NULL,
    expand=c(0.00, 0.00, 0.00, 0.00),
    ...){
    # figure out which axis function to call
    axis_fnc <- 
        build_axis_fnc(
            figure=figure,
            scale.axis=scale.axis,
            scale.mode=scale.mode,
            limits=limits
        )
    # Set axis scaling/labeling based on scale.mode argument
    # Scaling for percentages
    if (scale.mode == 'pct') {
        figure +
        axis_fnc(
            expand=expand,
            n.breaks=n.breaks,
            limits=limits,
            labels=label_percent(),
            ...
        )
    # Human scaling for large numbers e.g. 1K, 1M, 1B
    } else if (scale.mode == 'm') {
        figure +
        axis_fnc(
            expand=expand,
            n.breaks=n.breaks,
            limits=limits,
            labels=
                label_number(
                    scale_cut=cut_short_scale(),
                    accuracy=axis.label.accuracy
                ),
            ...
        )
    # Human scaling in bytes e.g. 1Kb, 1Mb, 1Gb. 
    # Useful for genomic coordinates + sizes 
    } else if (scale.mode == 'mb') {
        figure +
        axis_fnc(
            expand=expand,
            n.breaks=n.breaks,
            limits=limits,
            labels=
                label_bytes(
                    units="auto_si",
                    accuracy=axis.label.accuracy
                ),
            ...
        )
    # log scale + include minor ticks, uses base 10 by default
    } else if (scale.mode == 'log') {
        figure +
        axis_fnc(
            expand=expand,
            limits=limits,
            guide='axis_logticks',
            labels=
                label_log(
                    base=log.base,
                    digits=max(1, -log10(axis.label.accuracy)),
                    signed=FALSE
                ),
            ...
        )
    # Discrete set of labeld i.e. DEL,WT
    } else if (scale.mode == 'discrete') {
        figure +
        axis_fnc(expand=expand)
    # No scaling, just set limits and label rounding
    } else if (scale.mode == '') {
        if (is.null(limits)) {
            figure + 
            axis_fnc(
                expand=expand,
                labels=
                    function(x) {
                        format(x, digits=max(1, -log10(axis.label.accuracy)))
                    }
            )
        } else {
            figure + 
            axis_fnc(
                limits=limits,
                expand=expand,
                ...
            )
        }
    }
}

make_facet_formula <- function(
    figure,
    facet.group=NULL,
    facet.col=NULL,
    facet.row=NULL,
    facet.nrow=NULL,
    facet.ncol=NULL,
    ...){
    if (!is.null(facet.col) & !is.null(facet.row)) {
        paste(
            paste(facet.row, collapse=' + '),
            paste(facet.col, collapse=' + '),
            sep=' ~ '
        ) %>%
        formula()
    } else if (!is.null(facet.row)) {
        formula(glue('{paste(facet.row, collapse=" + ")} ~ .'))
    } else if (!is.null(facet.col)) {
        formula(glue('~ {paste(facet.col, collapse=" + ")}'))
    } else if (!is.null(facet.group)) {
        formula(glue('~ {paste(facet.group, collapse=" + ")}'))
    } else {
        return(NULL)
        # stop(glue('Invalid faceting variable selection: {facet.group}. {facet.col}, {facet.row}'))
    }
}

add_faceting <- function(
    figure,
    scales='fixed',
    space='fixed',
    independent=FALSE,
    ragged='none',
    drop=TRUE,
    axes='margins',
    # margins='none',
    # solo_line=TRUE,
    # axes=FALSE,
    # trim_blank=TRUE,
    facet.group=NULL,
    facet.col=NULL,
    facet.row=NULL,
    facet.nrow=NULL,
    facet.ncol=NULL,
    ...){
    faceting.formula <- 
        make_facet_formula(
            facet.group=facet.group,
            facet.col=facet.col,
            facet.row=facet.row,
            facet.nrow=facet.nrow,
            facet.ncol=facet.ncol
        )
    # Facet as specified
    if (!is.null(facet.group)) {
        figure <- 
            figure +
            # facet_wrap(
            facet_wrap2(
                vars(!!sym(facet.group)),
                nrow=facet.nrow,
                ncol=facet.ncol,
                scales=scales, 
                axes=independent,
                # drop=drop,
                # space=space,
                ...
            )
    } else {
        if (ragged == 'r') {
            figure <- 
                figure +
                facet_ragged_rows(
                    cols=vars(!!sym(facet.col)),
                    rows=vars(!!sym(facet.row)),
                    scales=scales,
                    axes=axes,
                    ...
                )
        } else if  (ragged == 'c') {
            figure <- 
                figure +
                facet_ragged_cols(
                    cols=vars(!!sym(facet.col)),
                    rows=vars(!!sym(facet.row)),
                    scales=scales,
                    axes=axes,
                    ...
                )
        } else {
            figure <- 
                figure +
                facet_nested(
                    faceting.formula,
                    scales=scales, 
                    space=space,
                    independent=independent,
                    drop=drop,
                    # solo_line=solo_line,
                    # axes=axes,
                    # trim_blank=trim_blank,
                    ...
                )
        }
    }
    figure
}

post_process_plot <- function(
    figure,
    plot.elements=NULL,
    theme.obj=NULL,
    scales='fixed',
    space='fixed',
    facet.ragged='none',
    independent=FALSE,
    drop=TRUE,
    # axes='margins',
    margins=FALSE,
    facet.row=NULL,
    facet.nrow=NULL,
    facet.col=NULL,
    facet.ncol=NULL,
    facet.group=NULL,
    x.scale.mode='',
    x.log.base=10,
    x.axis.label.accuracy=0.1,
    x.n.breaks=NULL,
    x.limits=NULL,
    x.expand=c(0.00, 0.00, 0.00, 0.00),
    y.scale.mode='',
    y.log.base=10,
    y.axis.label.accuracy=0.01,
    y.n.breaks=NULL,
    y.limits=NULL,
    y.expand=c(0.00, 0.00, 0.00, 0.00),
    color.scale.mode='',
    color.log.base=10,
    color.axis.label.accuracy=0.1,
    color.n.breaks=NULL,
    color.limits=NULL,
    color.expand=c(0.00, 0.00, 0.00, 0.00),
    fill.scale.mode='',
    fill.log.base=10,
    fill.axis.label.accuracy=0.1,
    fill.n.breaks=NULL,
    fill.limits=NULL,
    fill.expand=c(0.00, 0.00, 0.00, 0.00),
    # linetype.scale.mode='',
    # linetype.log.base=10,
    # linetype.axis.label.accuracy=0.1,
    # linetype.n.breaks=NULL,
    # linetype.limits=NULL,
    # linetype.expand=c(0.00, 0.00, 0.00, 0.00),
    ...){
    figure %>% 
    add_faceting(
        scales=scales,
        space=space,
        independent=independent,
        ragged=facet.ragged,
        # axes=axes,
        drop=drop,
        # margins=margins,
        facet.row=facet.row,
        facet.col=facet.col,
        facet.group=facet.group,
        facet.nrow=facet.nrow,
        facet.ncol=facet.ncol
    ) %>% 
    # Set x-axis scaling (log, Mb, percent etc.)
    scale_axis(
        scale.axis='x',
        scale.mode=x.scale.mode,
        log.base=x.log.base,
        axis.label.accuracy=x.axis.label.accuracy,
        n.breaks=x.n.breaks,
        limits=x.limits,
        expand=x.expand
    ) %>%
    # Set y-axis scaling (log, Mb, percent etc.)
    scale_axis(
        scale.axis='y',
        scale.mode=y.scale.mode,
        log.base=y.log.base,
        axis.label.accuracy=y.axis.label.accuracy,
        n.breaks=y.n.breaks,
        limits=y.limits,
        expand=y.expand
    ) %>% 
    # Set color scaling (log, Mb, percent etc.)
    {
        if ('color' %in% names(figure@mapping)) {
            scale_axis(
                figure=.,
                scale.axis='color',
                scale.mode=color.scale.mode,
                log.base=color.log.base,
                axis.label.accuracy=color.axis.label.accuracy,
                n.breaks=color.n.breaks,
                limits=color.limits,
                expand=color.expand
            )
        } else {
            .
        }
    } %>% 
    # Set fill scaling (log, Mb, percent etc.)
    {
        if ('fill' %in% names(figure@mapping)) {
            scale_axis(
                figure=.,
                scale.axis='fill',
                scale.mode=fill.scale.mode,
                log.base=fill.log.base,
                axis.label.accuracy=fill.axis.label.accuracy,
                n.breaks=fill.n.breaks,
                limits=fill.limits,
                expand=fill.expand
            )
        } else {
            .
        }
    } %>% 
    # Add theme elements, as either an object or individual args
    {
        if (!is.null(theme.obj)) {
            . + theme.obj
        } else {
            . + make_ggtheme() + theme(...)
        } 
    } %>% 
    # Add extra elements
    {
        if (!is.null(plot.elements)) {
            purrr::reduce(
                .x=plot.elements,
                .f=function(x, y) { x + y },
                .init=.
            )
        } else {
            .
        }
    }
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

make_basic_heatmap <- function(
    df,
    x_var,
    y_var,
    fill_var,
    palette='magma',
    nest_formula=NULL,
    text_size=1,
    scales = 'free_x',
    ...){
    df %>% 
    {
        ggplot(
            data = ., 
            aes(x=.data[[x_var]], y=.data[[y_var]], fill=.data[[fill_var]])
        ) +
        geom_tile(colour = "white") +
        # create nested facets for the hetmap to groups samples using categorical variables
        scale_x_discrete(expand = c(0, 0)) +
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
    # geom_shadowtext(
    #     mapping  = aes(label = .data[[fill_var]]),
    #     colour   = "white", # text colour (you could make this dynamic)
    #     bg.color = "black",
    #     fontface = "bold",
    #     bg.r     = 0.25,
    #     size     = text_size
    # ) +
    {
        if (!is.null(nest_formula)) { 
            . + 
            facet_nested(
                nest_formula,
                scales = scales,
                space = 'free_x'
            )
        } else {
            .
        }
    }
}

