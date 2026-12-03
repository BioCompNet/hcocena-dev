#' Calculate Cutoff Statistics
#'
#' @param cutoff The minimum correlation fro which to filter the data.
#' @param corrdf_r Data frame holding the correlation coefficients.
#' @param print.all.plots Boolean. Whether or not to print the degree
#'   distribution plots for all cutoffs.
#' @param x An Integer. Gives the dataset that is currently processed.
#' @noRd
.hc_union_find_components <- function(from_idx, to_idx, n_vertices) {
    # Weighted union-find with in-place mutation. The `parent`/`rank` vectors
    # live in this frame and are updated via `<<-`, which R performs in place
    # because each vector is single-referenced. `find` only *reads* `parent`
    # (walking to the root), so no per-operation vector copies occur -- unlike
    # the previous implementation, which returned the whole `parent` vector from
    # every find and rebound it, making each edge O(n_vertices) instead of
    # O(alpha). Union by rank keeps trees shallow (O(log n) finds). This is the
    # large-graph fallback used when igraph construction would be too
    # memory-hungry.
    parent <- seq_len(n_vertices)
    rank <- integer(n_vertices)

    # `find` is inlined as a read-only while-loop (rather than a closure) so
    # that `parent` keeps a single reference and `parent[x] <- y` mutates it in
    # place.
    from_idx <- as.integer(from_idx)
    to_idx <- as.integer(to_idx)
    for (k in seq_along(from_idx)) {
        root_from <- from_idx[k]
        while (parent[root_from] != root_from) {
            root_from <- parent[root_from]
        }
        root_to <- to_idx[k]
        while (parent[root_to] != root_to) {
            root_to <- parent[root_to]
        }
        if (root_from == root_to) {
            next
        }
        if (rank[root_from] < rank[root_to]) {
            parent[root_from] <- root_to
        } else if (rank[root_from] > rank[root_to]) {
            parent[root_to] <- root_from
        } else {
            parent[root_to] <- root_from
            rank[root_from] <- rank[root_from] + 1L
        }
    }

    roots <- integer(n_vertices)
    for (i in seq_len(n_vertices)) {
        r <- i
        while (parent[r] != r) {
            r <- parent[r]
        }
        roots[i] <- r
    }
    comp_ids <- match(roots, unique(roots))
    list(
        membership = comp_ids,
        csize = tabulate(comp_ids, nbins = max(comp_ids))
    )
}

#' Deep copy of a plot object
#'
#' Copies `x` including the environments it refers to, so that later changes
#' to the variables of the function that built it do not change the stored
#' plot. Those environments include the frames of the running functions
#' (directly, or through arguments that were never evaluated). Their
#' `hcobject` (the analysis list) and `hc` (the `HCoCenaExperiment`) are taken
#' out for the copy and put back afterwards; otherwise every stored plot would
#' carry a copy of the analysis, including all plots stored before it.
#' @noRd
.hc_safe_deep_clone <- function(
    x,
    context = "object",
    max_bytes = NULL
) {
    if (base::is.null(x)) {
        return(NULL)
    }
    # Read all values first: an `hcobject` argument may still be a promise
    # that refers to the `hcobject` of a calling frame.
    held <- list()
    for (frame in base::sys.frames()) {
        for (nm in c("hcobject", "hc")) {
            if (!base::exists(nm, envir = frame, inherits = FALSE)) {
                next
            }
            # An argument `hc` of a calling function can be the promise that
            # is being evaluated right now, e.g. f(hc_plot_cluster_heatmap(hc))
            # with f <- function(hc); reading it fails, so leave it alone.
            value <- tryCatch(
                base::get(nm, envir = frame, inherits = FALSE),
                error = function(e) NULL
            )
            if (base::is.null(value)) {
                next
            }
            if (identical(nm, "hc") &&
                !methods::is(value, "HCoCenaExperiment")) {
                next
            }
            held[[base::length(held) + 1L]] <- list(
                frame = frame,
                name = nm,
                value = value
            )
        }
    }
    for (h in held) base::rm(list = h$name, envir = h$frame)
    on.exit(
        for (h in held) base::assign(h$name, h$value, envir = h$frame),
        add = TRUE
    )

    max_bytes_num <- if (base::is.null(
        max_bytes
    ) || base::length(max_bytes) == 0) {
        NA_real_
    } else {
        .hc_first_numeric_value(max_bytes[[1]])
    }
    if (base::length(max_bytes_num) == 1 &&
        base::is.finite(max_bytes_num) &&
        max_bytes_num > 0) {
        est_size <- tryCatch(
            as.numeric(utils::object.size(x)),
            error = function(e) NA_real_
        )
        if (base::is.finite(est_size) && est_size > max_bytes_num) {
            warning(
                "Skipping deep clone of ",
                context,
                "; estimated size exceeds the safe clone threshold. ",
                "Reusing the original object instead.",
                call. = FALSE
            )
            return(x)
        }
    }

    out <- tryCatch(
        base::unserialize(base::serialize(x, NULL)),
        error = function(e) e
    )

    if (inherits(out, "error")) {
        warning(
            "Could not deep-clone ",
            context,
            "; reusing the original object instead. ",
            "Reason: ", conditionMessage(out),
            call. = FALSE
        )
        return(x)
    }

    out
}

.hc_resolve_panel_storage_mode <- function(
    store_panel_objects = c(
        "auto",
        "always",
        "never"
    ),
    n_databases = NA_integer_
) {
    mode <- base::match.arg(store_panel_objects)
    if (!identical(mode, "auto")) {
        return(mode)
    }

    n_databases <- .hc_first_numeric_value(
        .hc_as_integer_safely(n_databases[[1]])
    )
    if (!base::is.finite(n_databases) || n_databases <= 0L) {
        return("never")
    }
    if (n_databases <= 1L) {
        return("always")
    }
    "never"
}

.hc_cutoff_component_summary <- function(graph_df, min_nodes) {
    v1 <- base::as.character(graph_df[["V1"]])
    v2 <- base::as.character(graph_df[["V2"]])
    vertices <- base::unique(base::c(v1, v2))
    .hc_cutoff_component_summary_idx(
        from_idx = match(v1, vertices),
        to_idx = match(v2, vertices),
        n_vertices = length(vertices),
        min_nodes = min_nodes
    )
}

# Integer-index core of the cutoff component summary. `from_idx`/`to_idx` must
# be 1-based vertex indices into a compact vertex set of size `n_vertices` (i.e.
# every vertex 1..n_vertices appears in at least one edge), so the `tabulate`
# degree count stays consistent. Splitting this out lets the fast cutoff loop
# map gene names to integers once and reuse them for every cutoff instead of
# re-deriving them from character vectors each time.
#
# Components come from the in-place weighted union-find
# (`.hc_union_find_components`), which is faster than building an igraph object
# per cutoff (the cutoff loop calls this once per cutoff, so the repeated graph
# construction dominated) and uses less memory. Its component partition is
# verified identical to `igraph::components()` in the tests.
.hc_cutoff_component_summary_idx <- function(
    from_idx,
    to_idx,
    n_vertices,
    min_nodes
) {
    components <- .hc_union_find_components(
        from_idx = from_idx,
        to_idx = to_idx,
        n_vertices = n_vertices
    )

    keep_components <- components[["csize"]] >= min_nodes
    keep_vertices <- keep_components[components[["membership"]]]
    degrees_all <- tabulate(base::c(from_idx, to_idx), nbins = n_vertices)
    keep_edges <- keep_vertices[from_idx] & keep_vertices[to_idx]

    list(
        keep_vertices = keep_vertices,
        degrees = degrees_all[keep_vertices],
        num_nodes = base::sum(keep_vertices),
        num_edges = base::sum(keep_edges),
        num_networks = base::sum(keep_components)
    )
}

cutoff_prep <- function(
    cutoff,
    corrdf_r,
    print.all.plots,
    x,
    min_nodes = hcobject[["global_settings"]][["min_nodes_number_for_network"]],
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    ### filter correlations above the cutoff
    filteredmatrix <- corrdf_r[corrdf_r[["rval"]] >= cutoff, ]

    ## create expected df with initial values
    output <- base::data.frame(
        R.squared = 0,
        degree = 0,
        Probs = 0,
        cutoff = cutoff,
        no_edges = 0,
        no_nodes = 0,
        no_of_networks = 0
    )


    rownums <- base::ifelse(
        base::nrow(filteredmatrix) == 0,
        "zero_rows",
        "gtzero"
    )

    base::switch(rownums,
        zero_rows = {
            output
        },
        gtzero = {
            rsquaredfun(
                graph_df = filteredmatrix,
                cutoff = cutoff,
                print.all.plots = print.all.plots,
                min_nodes = min_nodes,
                x = x,
                hcobject = hcobject
            )
        }
    )
}

#' Vectorised cutoff-statistics loop
#'
#' Result-identical, faster replacement for
#' `do.call(rbind, lapply(range_cutoff, cutoff_prep, corrdf_r = ...))`.
#'
#' The original loop re-derives the vertex set for every cutoff by converting
#' millions of gene-name strings with `as.character()` + `unique()` + `match()`
#' and by re-subsetting a multi-million-row data.frame. This version maps gene
#' names to integer vertex ids **once**, sorts the edges by correlation once,
#' and
#' for each cutoff processes the integer prefix of passing edges. Component
#' statistics are order- and label-invariant, so the output is identical to the
#' per-cutoff `cutoff_prep()` (verified in tests).
#' @noRd
.hc_cutoff_stats_fast <- function(
    correlation_df_filt,
    range_cutoff,
    print.all.plots = FALSE,
    x = NULL,
    min_nodes = hcobject[["global_settings"]][["min_nodes_number_for_network"]],
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    zero_row <- function(cutoff) {
        base::data.frame(
            R.squared = 0,
            degree = 0,
            Probs = 0,
            cutoff = cutoff,
            no_edges = 0,
            no_nodes = 0,
            no_of_networks = 0
        )
    }

    if (base::is.null(correlation_df_filt) ||
        base::nrow(correlation_df_filt) == 0) {
        return(base::do.call(base::rbind, base::lapply(range_cutoff, zero_row)))
    }

    valid_edges <- !base::is.na(correlation_df_filt[["V1"]]) &
        !base::is.na(correlation_df_filt[["V2"]]) &
        base::nzchar(base::as.character(correlation_df_filt[["V1"]])) &
        base::nzchar(base::as.character(correlation_df_filt[["V2"]])) &
        base::is.finite(base::as.numeric(correlation_df_filt[["rval"]]))
    correlation_df_filt <- correlation_df_filt[valid_edges, , drop = FALSE]
    if (base::nrow(correlation_df_filt) == 0L) {
        return(base::do.call(base::rbind, base::lapply(range_cutoff, zero_row)))
    }

    # Map gene names to integer vertex ids once, then sort edges by correlation
    # so the edges passing any cutoff are a prefix of the sorted arrays.
    v1 <- base::as.character(correlation_df_filt[["V1"]])
    v2 <- base::as.character(correlation_df_filt[["V2"]])
    vertices <- base::unique(base::c(v1, v2))
    from_all <- match(v1, vertices)
    to_all <- match(v2, vertices)
    rval <- base::as.numeric(correlation_df_filt[["rval"]])

    ord <- base::order(rval, decreasing = TRUE)
    from_all <- from_all[ord]
    to_all <- to_all[ord]
    rval_sorted <- rval[ord]

    # `-rval_sorted` is ascending, so findInterval gives all edge-prefix sizes
    # without rescanning every edge for every cutoff.
    cutoff_values <- base::as.numeric(range_cutoff)
    k_by_cutoff <- base::integer(base::length(cutoff_values))
    valid_cutoffs <- !base::is.na(cutoff_values)
    k_by_cutoff[valid_cutoffs] <- base::findInterval(
        -cutoff_values[valid_cutoffs],
        -rval_sorted
    )
    summary_cache <- base::new.env(parent = base::emptyenv(), hash = TRUE)

    base::do.call(base::rbind, base::lapply(base::seq_along(
        cutoff_values
    ), function(i) {
        cutoff <- cutoff_values[[i]]
        k <- k_by_cutoff[[i]]
        if (k == 0) {
            return(zero_row(cutoff))
        }
        cache_key <- base::as.character(k)
        if (base::exists(cache_key, envir = summary_cache, inherits = FALSE)) {
            stats_summary <- base::get(
                cache_key,
                envir = summary_cache,
                inherits = FALSE
            )
        } else {
            idx <- base::seq_len(k)
            from_k <- from_all[idx]
            to_k <- to_all[idx]
            # Compact the vertex ids to those present at this cutoff so the
            # degree tabulation remains consistent with cutoff_prep().
            present <- base::unique(base::c(from_k, to_k))
            stats_summary <- .hc_cutoff_component_summary_idx(
                from_idx = match(from_k, present),
                to_idx = match(to_k, present),
                n_vertices = base::length(present),
                min_nodes = min_nodes
            )
            base::assign(cache_key, stats_summary, envir = summary_cache)
        }
        .hc_rsquared_from_summary(
            stats_summary = stats_summary,
            cutoff = cutoff,
            print.all.plots = print.all.plots,
            x = x, hcobject = hcobject
        )
    }))
}

#' Function For Calculating Network Statistics
#'
#' @param graph_df Description of the network in matrix format with two columns
#'   giving edges between nodes and a third column giving edge weights.
#' @param cutoff The minimum correlation for which the edges are filtered.
#' @noRd
rsquaredfun <- function(
    graph_df,
    cutoff,
    print.all.plots,
    min_nodes = hcobject[["global_settings"]][["min_nodes_number_for_network"]],
    x = NULL,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    stats_summary <- .hc_cutoff_component_summary(
        graph_df = graph_df,
        min_nodes = min_nodes
    )
    .hc_rsquared_from_summary(
        stats_summary = stats_summary,
        cutoff = cutoff,
        print.all.plots = print.all.plots,
        x = x, hcobject = hcobject
    )
}

# Scale-free-fit statistics for one cutoff from a precomputed component summary
# (see `.hc_cutoff_component_summary`). Identical to the tail of the original
# `rsquaredfun`; factored out so the fast cutoff loop can reuse it.
.hc_rsquared_from_summary <- function(
    stats_summary,
    cutoff,
    print.all.plots,
    x = NULL,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    num_networks <- stats_summary[["num_networks"]]
    num_nodes <- stats_summary[["num_nodes"]]
    num_edges <- stats_summary[["num_edges"]]
    kept_degrees <- stats_summary[["degrees"]]


    ## calculate stats
    if (num_nodes == 0) {
        R.square <- NA
        degree <- NA
        probability <- NA
    } else {
        degree_counts <- tabulate(kept_degrees, nbins = base::max(kept_degrees))
        degree <- seq_len(base::length(degree_counts))
        probability <- degree_counts / base::sum(degree_counts)
        nonzero.position <- base::which(probability != 0)
        probability <- probability[nonzero.position]
        degree <- degree[nonzero.position]

        if (base::length(probability) == 0) {
            R.square <- 0
        } else {
            forplot <- base::data.frame(
                probability = probability,
                degree = degree
            )
            reg <- stats::lm(base::log(probability) ~ base::log(degree))
            cozf <- stats::coef(reg)
            power.law.fit <- function(x) {
                base::exp(
                    cozf[[1]] + cozf[[2]] * base::log(x)
                )
            }
            alpha <- -cozf[[2]]
            R.square <- base::summary(reg)$r.squared


            if (print.all.plots) {
                degree_distribution_wd <- base::paste0(
                    "dir_DegreeDistribution_",
                    hcobject[["layer_settings"]][[base::paste0(
                        "set",
                        x
                    )]][["top_var"]]
                )

                if (!degree_distribution_wd %in% base::list.dirs(base::paste0(hcobject[["working_directory"]][["dir_output"]], hcobject[["global_settings"]][["save_folder"]]))) {
                    base::dir.create(
                        base::paste0(
                            hcobject[["working_directory"]][["dir_output"]],
                            hcobject[["global_settings"]][["save_folder"]],
                            degree_distribution_wd
                        )
                    )
                }

                dd_plot <- ggplot2::ggplot(
                    forplot,
                    ggplot2::aes(
                        x = base::log(degree),
                        y = base::log(probability)
                    )
                ) +
                    ggplot2::geom_point() +
                    ggplot2::geom_smooth(method = "lm") +
                    ggplot2::theme_bw()

                .hc_export_ggplot_file(
                    file = .hc_output_file(
                        base::paste0(
                            "Degree_distribution_plot_",
                            cutoff,
                            "_set_",
                            x,
                            ".pdf"
                        ),
                        degree_distribution_wd,
                        hcobject = hcobject
                    ),
                    plot = dd_plot,
                    width = 7,
                    height = 7
                )
            }
        }
    }

    output <- base::data.frame(
        R.squared = R.square,
        degree = degree,
        Probs = probability,
        cutoff = cutoff,
        no_edges = num_edges,
        no_nodes = num_nodes,
        no_of_networks = num_networks
    )

    return(output)
}

####### ADD FUNCTIONS FROM optimal_cutoff_MultiOmics.R #######
#' Normalize criteria by column maxima
#'
#' Percentage-of-max normalization for criteria tables.
#' @param perf_tbl A numeric matrix/data.frame with criteria in columns.
#' @noRd
.normalize_by_max <- function(perf_tbl) {
    mat <- base::as.matrix(perf_tbl)
    mode(mat) <- "numeric"

    out <- base::apply(mat, 2, function(x) {
        if (base::all(base::is.na(x))) {
            return(base::rep(NA_real_, base::length(x)))
        }
        max_val <- base::max(x, na.rm = TRUE)
        if (!base::is.finite(max_val) || max_val == 0) {
            return(base::rep(0, base::length(x)))
        }
        x / max_val
    })

    if (base::is.null(base::dim(out))) {
        out <- base::matrix(out, ncol = 1)
        base::colnames(out) <- base::colnames(mat)
    }
    base::rownames(out) <- base::rownames(mat)
    base::as.data.frame(out, check.names = FALSE)
}

# Default GFC palette used across heatmaps.
# Matches the saved heatmap snapshot appearance.
.hc_default_gfc_colors <- function() {
    base::rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
}

#' Weighted sum over normalized criteria
#'
#' Weighted sum over normalized criteria.
#' @param perf_tbl A numeric matrix/data.frame with criteria in columns.
#' @param weights Named numeric vector with one weight per criterion.
#' @noRd
.weighted_sum <- function(perf_tbl, weights) {
    if (base::is.null(base::names(weights))) {
        stop("`weights` must be a named numeric vector.")
    }
    if (!base::all(base::names(weights) %in% base::colnames(perf_tbl))) {
        stop("`weights` names must be present in `perf_tbl` columns.")
    }

    mat <- base::as.matrix(perf_tbl[, base::names(weights), drop = FALSE])
    mode(mat) <- "numeric"
    ws <- mat %*% base::as.numeric(weights)
    ws <- base::as.vector(ws)
    base::names(ws) <- base::rownames(perf_tbl)
    ws
}

#' Choose the optimal correlation cutoff from the cutoff statistics
#'
#' Each cutoff is scored by a weighted sum of the max-normalised criteria
#' (R² 0.5, edges 0.1, nodes 0.5, number of networks -1). On its own this score
#' grows with the size of the network, so for dense data it always returned
#' the lowest cutoff of the grid, where the network is one large, unstructured
#' component. The score is therefore only compared between cutoffs whose
#' scale-free fit is close to the best one (R² at least the maximum minus
#' `r2_tolerance`). The maximum is taken over cutoffs that keep at least
#' `min_node_fraction` of the largest network, so that a handful of nodes with
#' a noisy R² cannot set it. A warning is given when the choice is still the
#' lowest cutoff tested.
#' @param cutoff_stats_concise Data frame with the columns `R.squared`,
#'   `no_edges`, `no_nodes` and `no_of_networks` and the cutoffs as row names.
#' @param r2_tolerance How far below the best R² a cutoff may lie.
#' @param min_node_fraction Minimum network size, relative to the largest
#'   network, for a cutoff to count towards the best R².
#' @return The chosen cutoff (numeric scalar).
#' @noRd
.hc_select_optimal_cutoff <- function(cutoff_stats_concise,
                                      r2_tolerance = 0.05,
                                      min_node_fraction = 0.1) {
    crit <- c("R.squared", "no_edges", "no_nodes", "no_of_networks")
    nPT <- .normalize_by_max(cutoff_stats_concise[, crit])
    w <- base::c(0.5, 0.1, 0.5, -1)
    base::names(w) <- crit
    ws <- .weighted_sum(nPT, w)

    cutoffs <- base::as.numeric(base::rownames(cutoff_stats_concise))
    r2 <- base::as.numeric(cutoff_stats_concise[["R.squared"]])
    nodes <- base::as.numeric(cutoff_stats_concise[["no_nodes"]])

    sized <- base::is.finite(r2) &
        nodes >= min_node_fraction * base::max(nodes, na.rm = TRUE)
    keep <- base::rep(TRUE, base::length(ws))
    if (base::any(sized)) {
        best_r2 <- base::max(r2[sized])
        keep <- base::is.finite(r2) & r2 >= best_r2 - r2_tolerance
    }
    keep <- keep & base::is.finite(ws)
    if (!base::any(keep)) {
        keep <- base::is.finite(ws)
    }

    chosen <- cutoffs[keep][base::which.max(ws[keep])]
    if (base::length(cutoffs) > 1 && chosen == base::min(cutoffs)) {
        warning(
            "The optimal cutoff (", chosen, ") is the lowest cutoff tested. ",
            "A lower `min_corr` in hc_set_layer_settings() may give a better ",
            "one; check hc_plot_cutoffs() before using it.",
            call. = FALSE
        )
    }
    chosen
}

#' Reshape Cutoff Statistics
#'
#' The function reshapes the cutoff statistics for downstream usage.
#' @param cutoff_stats The native representation of the cutoff statistics.
#' @noRd
reshape_cutoff_stats <- function(cutoff_stats) {
    output <- list()

    cutoff_stats_concise <- cutoff_stats %>%
        dplyr::select(R.squared, cutoff, no_edges, no_nodes, no_of_networks) %>%
        dplyr::distinct()

    cutoff_stats_concise <- cutoff_stats_concise %>% dplyr::filter(
        no_of_networks != 0
    )
    base::rownames(cutoff_stats_concise) <- cutoff_stats_concise[["cutoff"]]
    cutoff_stats_concise <- cutoff_stats_concise[, -2]

    if (base::nrow(cutoff_stats_concise) == 0) {
        warning("cutoff_stats_concise is empty", call. = FALSE)
        return(base::data.frame())
    }
    calculated_optimal_cutoff <- .hc_select_optimal_cutoff(cutoff_stats_concise)


    stats_calculated_optimal_cutoff <- cutoff_stats[cutoff_stats[["cutoff"]] == calculated_optimal_cutoff, c("degree", "Probs")]

    dd_plot_calculated_optimal <- ggplot2::ggplot(
        stats_calculated_optimal_cutoff,
        ggplot2::aes(x = base::log(degree), y = base::log(Probs))
    ) +
        ggplot2::geom_point() +
        ggplot2::geom_smooth(method = "lm") +
        ggplot2::theme_bw() +
        ggplot2::ggtitle(
            base::paste0(
                "Calculated optimal correlation cut-off [",
                calculated_optimal_cutoff,
                "]"
            )
        )


    output[["cutoff_stats_concise"]] <- cutoff_stats_concise
    output[["dd_plot_calculated_optimal"]] <- dd_plot_calculated_optimal
    output[["optimal_cutoff"]] <- calculated_optimal_cutoff
    return(output)
}
