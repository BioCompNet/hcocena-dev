#' Function To Provide Cluster Colours
#' @noRd
get_cluster_colours <- function() {
    # NOTE: colours must stay unique. Modules are coloured by index here, but
    # `merge_clusters()` rebuilds its module table keyed by colour, so a
    # repeated colour would silently collapse two distinct groups into one. The
    # second "slategray" (position 39) was replaced with "purple" to keep the
    # palette unique without shifting the indices of earlier colours. `unique()`
    # guards against accidental duplicates being reintroduced later.
    col_vec <- c(
        "coral",
        "gold",
        "steelblue",
        "lightgreen",
        "turquoise",
        "plum",
        "maroon",
        "seagreen",
        "wheat",
        "slategray",
        "lightblue",
        "orchid",
        "darkgreen",
        "darkorange",
        "darkgrey",
        "indianred",
        "pink",
        "sandybrown",
        "khaki",
        "darkblue",
        "cadetblue",
        "greenyellow",
        "cyan",
        "thistle",
        "darkmagenta",
        "red",
        "blue",
        "green",
        "yellow",
        "brown",
        "black",
        "darkgoldenrod",
        "cornsilk",
        "firebrick",
        "deeppink",
        "dodgerblue",
        "lightpink",
        "midnightblue",
        "purple",
        "aquamarine",
        "chocolate",
        "darkred", "navy", "olivedrab", "peachpuff", "tomato", "snow"
    )
    return(base::unique(col_vec))
}

.hc_match_axis_indices_with_duplicates <- function(axis_ids, requested_order) {
    axis_ids <- base::as.character(axis_ids)
    requested_order <- base::as.character(requested_order)
    if (base::length(axis_ids) == 0) {
        return(base::integer())
    }
    if (base::length(requested_order) == 0) {
        return(base::seq_along(axis_ids))
    }

    source_idx <- base::split(base::seq_along(axis_ids), axis_ids)
    used <- stats::setNames(
        base::integer(base::length(source_idx)),
        base::names(source_idx)
    )
    out_idx <- base::integer()

    for (val in requested_order) {
        idxs <- source_idx[[val]]
        if (base::is.null(idxs) || base::length(idxs) == 0) {
            next
        }
        next_pos <- used[[val]] + 1L
        if (next_pos <= base::length(idxs)) {
            out_idx <- base::c(out_idx, idxs[[next_pos]])
            used[[val]] <- next_pos
        }
    }

    remaining_idx <- base::seq_along(
        axis_ids
    )[!(base::seq_along(axis_ids) %in% out_idx)]
    base::c(out_idx, remaining_idx)
}

.hc_match_axis_order_with_duplicates <- function(axis_ids, requested_order) {
    axis_ids <- base::as.character(axis_ids)
    axis_ids[.hc_match_axis_indices_with_duplicates(axis_ids, requested_order)]
}

.hc_subset_matrix_cols_with_duplicates <- function(
    mat,
    requested_order = NULL
) {
    if (base::is.null(mat)) {
        return(mat)
    }
    if (base::is.null(base::colnames(mat)) || base::ncol(mat) == 0) {
        return(mat)
    }
    idx <- .hc_match_axis_indices_with_duplicates(
        base::colnames(mat),
        requested_order
    )
    mat[, idx, drop = FALSE]
}

.hc_resolve_heatmap_col_order <- function(
    mat_cols,
    requested_order = NULL,
    context = "heatmap",
    warn_on_missing = TRUE
) {
    mat_cols <- base::as.character(mat_cols)
    if (base::is.null(requested_order) || base::length(requested_order) == 0) {
        return(mat_cols)
    }

    requested_order <- base::as.character(requested_order)
    requested_order <- requested_order[!base::is.na(requested_order) & base::nzchar(base::trimws(requested_order))]
    if (base::length(requested_order) == 0) {
        return(mat_cols)
    }

    keep <- requested_order[requested_order %in% mat_cols]
    dropped <- base::setdiff(
        base::unique(requested_order),
        base::unique(mat_cols)
    )
    if (isTRUE(warn_on_missing) && base::length(dropped) > 0) {
        preview <- base::paste(utils::head(dropped, 8L), collapse = ", ")
        if (base::length(dropped) > 8L) {
            preview <- base::paste0(preview, ", ...")
        }
        warning(
            "Ignoring ", base::length(dropped),
            " `col_order` entries not present in the current ", context, ": ",
            preview,
            call. = FALSE
        )
    }

    if (base::length(keep) == 0) {
        return(mat_cols)
    }

    .hc_match_axis_order_with_duplicates(mat_cols, keep)
}

.hc_resolve_col_order_alias <- function(
    col_order = NULL,
    heatmap_col_order = NULL,
    col_order_missing = FALSE,
    heatmap_col_order_missing = TRUE,
    context = "heatmap plot"
) {
    if (!base::is.null(col_order)) {
        col_order <- base::as.character(col_order)
    }
    alias_provided <- !isTRUE(
        heatmap_col_order_missing
    ) && !base::is.null(heatmap_col_order)
    direct_provided <- !isTRUE(col_order_missing) && !base::is.null(col_order)

    if (!alias_provided) {
        return(col_order)
    }

    heatmap_col_order <- base::as.character(heatmap_col_order)
    if (direct_provided && !base::identical(col_order, heatmap_col_order)) {
        stop(
            "Use either `col_order` or legacy `heatmap_col_order` in ", context,
            ", not both with different values.",
            call. = FALSE
        )
    }

    if (direct_provided) {
        return(col_order)
    }
    heatmap_col_order
}

.hc_resolve_cluster_columns_alias <- function(
    cluster_columns = FALSE,
    heatmap_cluster_columns = NULL,
    cluster_columns_missing = FALSE,
    heatmap_cluster_columns_missing = TRUE,
    context = "heatmap plot"
) {
    alias_provided <- !isTRUE(heatmap_cluster_columns_missing) &&
        !base::is.null(heatmap_cluster_columns)
    direct_provided <- !isTRUE(cluster_columns_missing)

    if (!alias_provided) {
        return(cluster_columns)
    }

    if (direct_provided &&
        !base::identical(cluster_columns, heatmap_cluster_columns)) {
        stop(
            "Use either `cluster_columns` or legacy ",
            "`heatmap_cluster_columns` in ",
            context,
            ", not both with different values.",
            call. = FALSE
        )
    }

    if (direct_provided) {
        return(cluster_columns)
    }
    heatmap_cluster_columns
}
