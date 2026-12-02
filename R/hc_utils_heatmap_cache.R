#' Drop the calling environment ComplexHeatmap keeps in a heatmap
#'
#' `ComplexHeatmap::Heatmap()` stores `parent.frame()` in
#' `heatmap_param$calling_env`, to evaluate glue titles when the heatmap is
#' drawn. For a heatmap built inside an hcocena function this is a function
#' frame with all its local objects and promises. Stored in the analysis
#' object, it made `saveRDS()` fail with "evaluation nested too deeply" (seen
#' for the heatmap of part 2 on a network of 1,300 nodes): with
#' SummarizedExperiment attached, `saveRDS()` is the BiocGenerics generic,
#' which first walks the object, including the bindings of every environment
#' in it, looking for out-of-memory data. Any environment that leads back to
#' the object (a function frame, or the global environment that holds it)
#' sends this walk round in a loop. Stored heatmaps therefore get a new, empty
#' environment whose parent is the base environment.
#' @param ht A `Heatmap` or `HeatmapList`; anything else is returned as is.
#' @noRd
.hc_heatmap_release_env <- function(ht) {
    if (inherits(ht, "Heatmap")) {
        ht@heatmap_param$calling_env <- new.env(parent = baseenv())
    } else if (inherits(ht, "HeatmapList")) {
        for (i in seq_along(ht@ht_list)) {
            if (inherits(ht@ht_list[[i]], "Heatmap")) {
                ht@ht_list[[i]]@heatmap_param$calling_env <-
                    new.env(parent = baseenv())
            }
        }
    }
    ht
}

.hc_heatmap_extract_matrix <- function(heatmap_obj) {
    if (inherits(heatmap_obj, "Heatmap")) {
        return(tryCatch(heatmap_obj@matrix, error = function(e) NULL))
    }
    if (inherits(heatmap_obj, "HeatmapList")) {
        return(
            tryCatch(heatmap_obj@ht_list[[1]]@matrix, error = function(e) NULL)
        )
    }
    NULL
}

.hc_normalize_heatmap_axis_order <- function(order_value, axis_ids) {
    if (is.null(axis_ids) || length(axis_ids) == 0) {
        return(NULL)
    }
    if (is.list(order_value) && length(order_value) > 0) {
        order_value <- order_value[[1]]
    }

    ord <- NULL
    if (is.numeric(order_value) && length(order_value) == length(axis_ids)) {
        idx <- as.integer(order_value)
        idx <- idx[!is.na(idx) & idx >= 1L & idx <= length(axis_ids)]
        ord <- axis_ids[idx]
    } else if (is.character(order_value) && length(order_value) > 0) {
        ord <- as.character(order_value)
    }

    if (is.null(ord)) {
        return(as.character(axis_ids))
    }

    ord <- ord[!is.na(ord) & nzchar(ord) & ord %in% axis_ids]
    .hc_match_axis_order_with_duplicates(as.character(axis_ids), ord)
}

.hc_heatmap_cache_info <- function(cluster_calc) {
    stored_raw <- tryCatch(
        cluster_calc[["heatmap_cluster_raw"]],
        error = function(e) NULL
    )
    stored_hm <- tryCatch(
        cluster_calc[["heatmap_cluster"]],
        error = function(e) NULL
    )
    mat <- tryCatch(cluster_calc[["heatmap_matrix"]], error = function(e) NULL)

    if (is.data.frame(mat)) {
        mat <- as.matrix(mat)
    } else if (!is.null(mat) && !is.matrix(mat)) {
        mat <- tryCatch(as.matrix(mat), error = function(e) NULL)
    }

    if (is.null(mat)) {
        source_obj <- if (!is.null(stored_raw)) stored_raw else stored_hm
        mat <- .hc_heatmap_extract_matrix(source_obj)
    }

    row_ids <- if (!is.null(mat)) rownames(mat) else NULL
    col_ids <- if (!is.null(mat)) colnames(mat) else NULL

    row_order <- tryCatch(
        cluster_calc[["heatmap_row_order"]],
        error = function(e) NULL
    )
    col_order <- tryCatch(
        cluster_calc[["heatmap_column_order"]],
        error = function(e) NULL
    )

    if (is.null(row_order) && !is.null(stored_hm)) {
        row_order <- tryCatch(
            ComplexHeatmap::row_order(stored_hm),
            error = function(e) NULL
        )
    }
    if (is.null(col_order) && !is.null(stored_hm)) {
        col_order <- tryCatch(
            ComplexHeatmap::column_order(stored_hm),
            error = function(e) NULL
        )
    }

    list(
        matrix = mat,
        row_order = .hc_normalize_heatmap_axis_order(row_order, row_ids),
        col_order = .hc_normalize_heatmap_axis_order(col_order, col_ids),
        heatmap_obj = stored_hm,
        raw_heatmap_obj = stored_raw
    )
}

.hc_select_heatmap_col_order <- function(
    available_cols,
    plot_order = NULL,
    main_order = NULL,
    fallback_order = NULL,
    context = "heatmap"
) {
    available_cols <- as.character(available_cols)
    if (length(available_cols) == 0) {
        return(available_cols)
    }

    resolve_candidate <- function(candidate, warn = FALSE) {
        if (is.null(candidate) || length(candidate) == 0) {
            return(NULL)
        }
        candidate <- as.character(candidate)
        candidate <- candidate[!is.na(candidate) & nzchar(candidate)]
        if (length(candidate) == 0 || !any(candidate %in% available_cols)) {
            return(NULL)
        }
        if (isTRUE(warn)) {
            return(.hc_resolve_heatmap_col_order(
                mat_cols = available_cols,
                requested_order = candidate,
                context = context
            ))
        }
        .hc_resolve_heatmap_col_order(
            mat_cols = available_cols,
            requested_order = candidate,
            context = context,
            warn_on_missing = FALSE
        )
    }

    resolved <- resolve_candidate(plot_order, warn = TRUE)
    if (!is.null(resolved)) {
        return(resolved)
    }

    resolved <- resolve_candidate(main_order, warn = FALSE)
    if (!is.null(resolved)) {
        return(resolved)
    }

    resolved <- resolve_candidate(fallback_order, warn = FALSE)
    if (!is.null(resolved)) {
        return(resolved)
    }

    available_cols
}

.hc_prepare_plot_heatmap_columns <- function(
    mat,
    cluster_columns = FALSE,
    plot_order = NULL,
    main_order = NULL,
    fallback_order = NULL,
    context = "heatmap"
) {
    mat <- base::as.matrix(mat)
    if (base::is.null(base::colnames(mat)) || base::ncol(mat) == 0) {
        return(list(
            mat = mat,
            col_order = base::character(0),
            col_dend = NULL,
            clustered = FALSE
        ))
    }

    if (!isTRUE(cluster_columns) || base::ncol(mat) <= 1) {
        selected_col_order <- .hc_select_heatmap_col_order(
            available_cols = base::colnames(mat),
            plot_order = plot_order,
            main_order = main_order,
            fallback_order = fallback_order,
            context = context
        )
        if (base::length(selected_col_order) > 0) {
            mat <- .hc_subset_matrix_cols_with_duplicates(
                mat,
                selected_col_order
            )
        }
        return(list(
            mat = mat,
            col_order = base::colnames(mat),
            col_dend = NULL,
            clustered = FALSE
        ))
    }

    mat_num <- mat
    mode(mat_num) <- "numeric"
    mat_num[!base::is.finite(mat_num)] <- 0

    clustered <- tryCatch(
        {
            hc <- stats::hclust(
                stats::dist(base::t(mat_num)),
                method = "complete"
            )
            ord_idx <- hc$order
            ord <- base::colnames(mat_num)[ord_idx]
            list(
                mat = mat[, ord_idx, drop = FALSE],
                col_order = ord,
                col_dend = stats::as.dendrogram(hc),
                clustered = TRUE
            )
        },
        error = function(e) NULL
    )

    if (!base::is.null(clustered)) {
        return(clustered)
    }

    selected_col_order <- .hc_select_heatmap_col_order(
        available_cols = base::colnames(mat),
        plot_order = plot_order,
        main_order = main_order,
        fallback_order = fallback_order,
        context = context
    )
    if (base::length(selected_col_order) > 0) {
        mat <- .hc_subset_matrix_cols_with_duplicates(mat, selected_col_order)
    }
    warning(
        "Could not cluster heatmap columns for ",
        context,
        ". Falling back to explicit/stored order.",
        call. = FALSE
    )
    list(
        mat = mat,
        col_order = base::colnames(mat),
        col_dend = NULL,
        clustered = FALSE
    )
}
