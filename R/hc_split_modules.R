#' Split one or multiple modules into submodules
#'
#' Re-clusters genes inside selected modules and replaces each selected module
#' with module-specific submodules (color shades of the parent module).
#'
#' This is useful for very large modules that likely contain multiple
#' biological programs.
#'
#' Accepted values in `modules`:
#' - module labels from `module_label_map` (e.g. `"M3"`),
#' - module colors (e.g. `"#FFD700"`),
#' - numeric module indices (based on the current heatmap row order when
#'   available, otherwise the current included-module order).
#'
#' The function stores an undo snapshot in
#' `hcobject$satellite_outputs$module_split_history`.
#'
#' Outputs derived from the previous module set are invalidated, among them
#' `module_gfc_means` (mean GFC per module). `module_gene_list` is rebuilt
#' directly, but `module_gfc_means` comes from the heatmap matrix and is
#' therefore dropped -- re-run [hc_plot_cluster_heatmap()] to recreate it.
#'
#' @param modules Character/numeric vector of modules to split.
#' @param cluster_algo Clustering algorithm for within-module splitting.
#'  One of `"cluster_leiden"` (default), `"cluster_louvain"`,
#'  `"cluster_fast_greedy"`, `"cluster_infomap"`, `"cluster_walktrap"`,
#'  `"cluster_label_prop"` or `"auto"`.
#' @param no_of_iterations Number of Leiden iterations (used only for Leiden).
#' @param resolution Leiden resolution (used only for Leiden). Use either one
#'  positive value for all selected modules or one positive value per selected
#'  module in the same order as `modules`. Named vectors may use module labels
#'  or module colors.
#' @param resolution_grid Optional numeric vector of candidate resolutions to
#'  test before splitting. For each candidate, hCoCena reports how many
#'  submodules would be retained after size filtering.
#' @param resolution_test_only Logical; if `TRUE`, only run the resolution test
#'  (when `resolution_grid` is set) and do not apply any split.
#' @param partition_type Leiden partition type (used only for Leiden).
#' @param seed Random seed used for deterministic clustering.
#' @param drop_small_submodules Logical; if `TRUE` (default), submodules with
#'  fewer than `min_submodule_size` genes are dropped from the module
#'  annotation (their genes become unassigned/white in network visualizations).
#' @param min_submodule_size Optional minimum size for retained split
#'  submodules. If `NULL`, uses `global_settings$min_nodes_number_for_cluster`.
#' @param min_module_size Optional alias for `min_submodule_size`. If set, it
#'  takes precedence.
#' @param verbose Logical; print progress messages.
#' @noRd
.hc_split_modules_driver <- function(
    modules,
    cluster_algo = "cluster_leiden",
    no_of_iterations = 2,
    resolution = 0.1,
    resolution_grid = NULL,
    resolution_test_only = FALSE,
    partition_type = "RBConfigurationVertexPartition",
    seed = 168575,
    drop_small_submodules = TRUE,
    min_submodule_size = NULL,
    min_module_size = NULL,
    verbose = TRUE, hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (missing(modules) || is.null(modules) || length(modules) == 0) {
        stop("`modules` must contain at least one module identifier.")
    }
    part <- .hc_sm_check_args(
        cluster_algo,
        no_of_iterations,
        resolution,
        resolution_grid,
        resolution_test_only,
        partition_type,
        seed,
        drop_small_submodules,
        min_submodule_size,
        min_module_size,
        verbose,
        hcobject
    )
    merged_net <- part$merged_net
    part <- NULL
    if (is.null(merged_net) || !inherits(merged_net, "igraph")) {
        stop(
            "Integrated graph missing. Run ",
            "`hc_build_integrated_network()` first."
        )
    }

    cluster_calc <- hcobject[["integrated_output"]][["cluster_calc"]]
    cluster_info <- cluster_calc[["cluster_information"]]
    if (is.null(cluster_info) ||
        !is.data.frame(cluster_info) ||
        nrow(cluster_info) == 0) {
        stop(
            "No cluster information found. Run ",
            "`hc_cluster_calculation()` first."
        )
    }
    required_cols <- c("color", "gene_n")
    if (!all(required_cols %in% colnames(cluster_info))) {
        stop(
            "`cluster_information` is missing required columns: ",
            paste(required_cols, collapse = ", ")
        )
    }

    cluster_info <- as.data.frame(cluster_info, stringsAsFactors = FALSE)
    cluster_included <- if ("cluster_included" %in% colnames(cluster_info)) {
        as.character(cluster_info$cluster_included) == "yes"
    } else {
        rep(TRUE, nrow(cluster_info))
    }
    incl_info <- cluster_info[cluster_included, , drop = FALSE]
    if (nrow(incl_info) == 0) {
        stop("No included modules found in `cluster_information`.")
    }
    if (is.null(min_submodule_size)) {
        min_submodule_size <- .hc_first_numeric_value(
            hcobject[["global_settings"]][["min_nodes_number_for_cluster"]]
        )
    }
    if (!is.null(min_module_size)) {
        min_submodule_size <- min_module_size
    }
    if (!is.finite(min_submodule_size) || min_submodule_size < 1) {
        min_submodule_size <- 15
    }
    min_submodule_size <- as.integer(round(min_submodule_size))

    module_prefix <- if (!is.null(cluster_calc[["module_prefix"]]) &&
        length(cluster_calc[["module_prefix"]]) == 1) {
        as.character(cluster_calc[["module_prefix"]])
    } else {
        "M"
    }

    raw_module_label_map <- cluster_calc[["module_label_map"]]
    module_label_map <- raw_module_label_map
    module_label_map <- .hc_normalize_module_label_map_for_split(
        module_label_map = module_label_map,
        available_colors = as.character(incl_info$color),
        module_prefix = module_prefix
    )
    module_order <- .hc_split_module_order(
        cluster_calc = cluster_calc,
        available_colors = as.character(incl_info$color)
    )

    resolved <- .hc_resolve_modules_for_split(
        modules = modules,
        available_colors = as.character(incl_info$color),
        module_label_map = module_label_map,
        module_order = module_order
    )
    unresolved_tbl <- resolved$resolution_table[
        as.character(resolved$resolution_table$status) != "ok", ,
        drop = FALSE
    ]
    if (nrow(unresolved_tbl) > 0) {
        unresolved_inputs <- unique(as.character(unresolved_tbl$input))
        available_labels <- unique(as.character(module_label_map[module_order]))
        if (length(available_labels) > 0) {
            available_preview <- paste(
                utils::head(available_labels, 12L),
                collapse = ", "
            )
            if (length(available_labels) > 12L) {
                available_preview <- paste0(available_preview, ", ...")
            }
            stop(
                "Could not resolve the following module identifier(s): ",
                paste(unresolved_inputs, collapse = ", "),
                "\nUse exact current module labels (prefix-sensitive), ",
                "module colors, or numeric indices.",
                "\nAvailable module labels: ", available_preview
            )
        }
        stop(
            "Could not resolve the following module identifier(s): ",
            paste(unresolved_inputs, collapse = ", "),
            "\nUse exact current module labels (prefix-sensitive), ",
            "module colors, or numeric indices."
        )
    }
    target_colors <- resolved$target_colors
    if (length(target_colors) == 0) {
        stop(
            "Could not match any requested module in `modules`.\n",
            "Use module labels (e.g. M3), module colors, or module indices."
        )
    }
    resolution_by_module <- .hc_split_resolution_by_module(
        resolution = resolution,
        target_colors = target_colors,
        resolved_labels = resolved$resolved_labels,
        resolution_table = resolved$resolution_table
    )
    resolved$resolution_table$resolution <- NA_real_
    resolution_match <- match(
        as.character(resolved$resolution_table$resolved_color),
        names(resolution_by_module)
    )
    has_resolution_match <- !is.na(resolution_match)
    resolved$resolution_table$resolution[has_resolution_match] <- as.numeric(
        resolution_by_module[resolution_match[has_resolution_match]]
    )

    if (isTRUE(verbose)) {
        message(
            "hc_split_modules(): splitting ",
            paste(resolved$resolved_labels, collapse = ", "),
            " (", length(target_colors), " module(s))."
        )
        .hc_display_object(resolved$resolution_table, row.names = FALSE)
    }

    all_graph_nodes <- as.character(igraph::V(merged_net)$name)

    if (!is.null(resolution_grid)) {
        resolution_grid <- unique(as.numeric(resolution_grid))
        resolution_grid <- resolution_grid[is.finite(
            resolution_grid
        ) & resolution_grid > 0]

        preview <- .hc_preview_split_resolutions(
            merged_net = merged_net,
            cluster_info = cluster_info,
            target_colors = target_colors,
            module_label_map = module_label_map,
            cluster_algo = cluster_algo,
            no_of_iterations = as.integer(round(no_of_iterations)),
            partition_type = partition_type,
            seed = as.integer(round(seed)),
            resolution_grid = resolution_grid,
            drop_small_submodules = drop_small_submodules,
            min_submodule_size = min_submodule_size,
            all_graph_nodes = all_graph_nodes
        )

        sat <- hcobject[["satellite_outputs"]]
        if (is.null(sat) || !is.list(sat)) {
            sat <- list()
        }
        sat[["module_split_resolution_test_last"]] <- list(
            timestamp = as.character(Sys.time()),
            parameters = list(
                modules = as.character(modules),
                cluster_algo = cluster_algo,
                no_of_iterations = as.integer(round(no_of_iterations)),
                resolution = resolution,
                resolution_by_module = resolution_by_module,
                resolution_grid = resolution_grid,
                partition_type = partition_type,
                seed = as.integer(round(seed)),
                drop_small_submodules = drop_small_submodules,
                min_submodule_size = min_submodule_size
            ),
            resolved_modules = resolved$resolution_table,
            by_module = preview$by_module,
            by_resolution = preview$by_resolution
        )
        hcobject <- .hc_set_hcobject_slot(hcobject, "satellite_outputs", sat)

        if (isTRUE(verbose)) {
            message(
                "hc_split_modules(): tested ", length(resolution_grid),
                " resolution value(s); summary stored in ",
                "`hcobject$satellite_outputs$module_split_resolution_test_last`."
            )
            .hc_display_object(preview$by_resolution, row.names = FALSE)
        }

        if (isTRUE(resolution_test_only)) {
            if (isTRUE(verbose)) {
                message(
                    "hc_split_modules(): `resolution_test_only = TRUE`; no split ",
                    "applied."
                )
            }
            return(.hc_legacy_out(hcobject, invisible(NULL)))
        }
    }

    gfc_all <- hcobject[["integrated_output"]][["GFC_all_layers"]]
    part <- .hc_sm_split_each_module(
        gfc_all,
        cluster_info,
        raw_module_label_map,
        module_label_map,
        target_colors,
        all_graph_nodes,
        resolution_by_module,
        merged_net,
        cluster_algo,
        no_of_iterations,
        partition_type,
        seed,
        drop_small_submodules,
        min_submodule_size
    )
    before_cluster_info <- part$before_cluster_info
    before_module_label_map <- part$before_module_label_map
    new_rows <- part$new_rows
    row_ptr <- part$row_ptr
    split_summary_rows <- part$split_summary_rows
    total_created_submodules <- part$total_created_submodules
    total_removed_small_submodules <- part$total_removed_small_submodules
    total_removed_small_genes <- part$total_removed_small_genes
    total_removed_small_parent_modules <- part$total_removed_small_parent_modules
    module_label_map <- part$module_label_map
    part <- NULL

    part <- .hc_sm_store_split(
        row_ptr,
        new_rows,
        module_label_map,
        module_prefix,
        hcobject,
        split_summary_rows,
        modules,
        cluster_algo,
        no_of_iterations,
        resolution,
        resolution_by_module,
        partition_type,
        seed,
        drop_small_submodules,
        min_submodule_size,
        min_module_size,
        resolution_grid,
        resolution_test_only,
        resolved,
        before_cluster_info,
        before_module_label_map
    )
    new_cluster_info <- part$new_cluster_info
    hcobject <- part$hcobject
    split_summary <- part$split_summary
    hist <- part$hist
    part <- NULL

    .hc_legacy_out(hcobject, if (isTRUE(verbose)) {
        split_ok <- if (nrow(split_summary) > 0) {
            sum(split_summary$status == "split_ok")
        } else {
            0L
        }
        total_modules_after <- if ("cluster_included" %in% colnames(
            new_cluster_info
        )) {
            sum(as.character(new_cluster_info$cluster_included) == "yes")
        } else {
            nrow(new_cluster_info)
        }
        message(
            "hc_split_modules(): completed. ",
            split_ok, " parent module(s) split; ",
            total_created_submodules, " submodule(s) created; ",
            total_removed_small_submodules,
            " submodule(s) removed (< ",
            min_submodule_size,
            " genes); ",
            total_removed_small_parent_modules,
            " parent module(s) removed (< ",
            min_submodule_size,
            " genes); ",
            total_removed_small_genes, " gene(s) dropped by size filter; ",
            "resulting included modules = ", total_modules_after, "; ",
            "history depth = ", length(hist), "."
        )
    })
}

#' Check the arguments of hc_split_modules()
#' Part of .hc_split_modules_driver().
#' @noRd
.hc_sm_check_args <- function(
    cluster_algo,
    no_of_iterations,
    resolution,
    resolution_grid,
    resolution_test_only,
    partition_type,
    seed,
    drop_small_submodules,
    min_submodule_size,
    min_module_size,
    verbose,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (!is.character(cluster_algo) ||
        length(cluster_algo) != 1 ||
        is.na(cluster_algo)) {
        stop("`cluster_algo` must be a single character string.")
    }
    if (!is.numeric(no_of_iterations) ||
        length(no_of_iterations) != 1 ||
        !is.finite(no_of_iterations) ||
        no_of_iterations < 1) {
        stop("`no_of_iterations` must be a positive numeric scalar.")
    }
    if (!is.numeric(resolution) ||
        length(resolution) == 0 ||
        any(!is.finite(resolution)) ||
        any(resolution <= 0)) {
        stop("`resolution` must contain positive finite numeric value(s).")
    }
    if (!is.null(resolution_grid) &&
        (!is.numeric(resolution_grid) || length(resolution_grid) == 0 || any(!is.finite(resolution_grid)) || any(resolution_grid <= 0))) {
        stop(
            "`resolution_grid` must be NULL or a numeric vector with ",
            "positive finite values."
        )
    }
    if (!is.logical(resolution_test_only) ||
        length(resolution_test_only) != 1 ||
        is.na(resolution_test_only)) {
        stop("`resolution_test_only` must be TRUE or FALSE.")
    }
    if (isTRUE(resolution_test_only) && is.null(resolution_grid)) {
        stop(
            "`resolution_test_only = TRUE` requires `resolution_grid`; ",
            "no split was applied."
        )
    }
    if (!is.character(partition_type) ||
        length(partition_type) != 1 ||
        is.na(partition_type)) {
        stop("`partition_type` must be a single character string.")
    }
    if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed)) {
        stop("`seed` must be a finite numeric scalar.")
    }
    if (!is.logical(drop_small_submodules) ||
        length(drop_small_submodules) != 1 ||
        is.na(drop_small_submodules)) {
        stop("`drop_small_submodules` must be TRUE or FALSE.")
    }
    if (!is.null(min_submodule_size) &&
        (!is.numeric(min_submodule_size) || length(min_submodule_size) != 1 || !is.finite(min_submodule_size) || min_submodule_size < 1)) {
        stop("`min_submodule_size` must be NULL or a positive numeric scalar.")
    }
    if (!is.null(min_module_size) &&
        (!is.numeric(min_module_size) || length(min_module_size) != 1 || !is.finite(min_module_size) || min_module_size < 1)) {
        stop("`min_module_size` must be NULL or a positive numeric scalar.")
    }
    if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) {
        stop("`verbose` must be TRUE or FALSE.")
    }

    merged_net <- hcobject[["integrated_output"]][["merged_net"]]
    list(
        merged_net = merged_net
    )
}

#' Split each selected module by sub-clustering its genes
#' Part of .hc_split_modules_driver().
#' @noRd
.hc_sm_split_each_module <- function(
    gfc_all,
    cluster_info,
    raw_module_label_map,
    module_label_map,
    target_colors,
    all_graph_nodes,
    resolution_by_module,
    merged_net,
    cluster_algo,
    no_of_iterations,
    partition_type,
    seed,
    drop_small_submodules,
    min_submodule_size
) {
    if (is.null(gfc_all) ||
        !is.data.frame(gfc_all) ||
        !("Gene" %in% colnames(gfc_all))) {
        stop("`integrated_output$GFC_all_layers` is missing or malformed.")
    }

    before_cluster_info <- cluster_info
    before_module_label_map <- if (!is.null(raw_module_label_map)) {
        raw_module_label_map
    } else {
        module_label_map
    }

    new_rows <- vector("list", nrow(cluster_info))
    row_ptr <- 0L
    split_summary_rows <- list()
    used_colors <- as.character(cluster_info$color)
    total_created_submodules <- 0L
    total_removed_small_submodules <- 0L
    total_removed_small_genes <- 0L
    total_removed_small_parent_modules <- 0L

    for (i in seq_len(nrow(cluster_info))) {
        row_i <- cluster_info[i, , drop = FALSE]
        this_color <- as.character(row_i$color[[1]])

        if (!(this_color %in% target_colors)) {
            row_ptr <- row_ptr + 1L
            new_rows[[row_ptr]] <- row_i
            next
        }

        parent_label <- if (this_color %in% names(module_label_map)) {
            as.character(module_label_map[[this_color]])
        } else {
            as.character(this_color)
        }

        genes <- .hc_parse_genes_from_gene_n(row_i$gene_n[[1]])
        genes <- genes[genes %in% all_graph_nodes]
        genes <- unique(genes)

        if (length(genes) < 3) {
            this_resolution <- as.numeric(resolution_by_module[[this_color]])
            row_ptr <- row_ptr + 1L
            new_rows[[row_ptr]] <- row_i
            split_summary_rows[[length(split_summary_rows) + 1L]] <- data.frame(
                parent_color = this_color,
                parent_label = parent_label,
                resolution = this_resolution,
                parent_genes = length(genes),
                n_submodules_raw = 1L,
                n_submodules = 1L,
                removed_small_submodules = 0L,
                removed_small_genes = 0L,
                status = "skipped_too_few_genes",
                stringsAsFactors = FALSE
            )
            next
        }

        subgraph <- igraph::induced_subgraph(merged_net, vids = genes)
        this_resolution <- as.numeric(resolution_by_module[[this_color]])
        membership <- .hc_split_membership(
            graph_obj = subgraph,
            cluster_algo = cluster_algo,
            no_of_iterations = as.integer(round(no_of_iterations)),
            resolution = this_resolution,
            partition_type = partition_type,
            seed = as.integer(round(seed))
        )

        if (length(membership) == 0) {
            row_ptr <- row_ptr + 1L
            new_rows[[row_ptr]] <- row_i
            split_summary_rows[[length(split_summary_rows) + 1L]] <- data.frame(
                parent_color = this_color,
                parent_label = parent_label,
                resolution = this_resolution,
                parent_genes = length(genes),
                n_submodules_raw = 1L,
                n_submodules = 1L,
                removed_small_submodules = 0L,
                removed_small_genes = 0L,
                status = "skipped_failed_membership",
                stringsAsFactors = FALSE
            )
            next
        }

        member_tbl <- sort(table(membership), decreasing = TRUE)
        member_levels <- names(member_tbl)
        member_sizes <- as.integer(member_tbl)
        n_sub_raw <- length(member_levels)
        kept_idx <- seq_along(member_levels)
        removed_small_submodules <- 0L
        removed_small_genes <- 0L
        if (isTRUE(drop_small_submodules)) {
            keep_mask <- member_sizes >= min_submodule_size
            kept_idx <- which(keep_mask)
            removed_small_submodules <- sum(!keep_mask)
            if (removed_small_submodules > 0) {
                removed_small_genes <- sum(member_sizes[!keep_mask])
            }
        }
        if (length(kept_idx) < 2) {
            if (isTRUE(drop_small_submodules) &&
                length(genes) < min_submodule_size) {
                total_removed_small_parent_modules <- total_removed_small_parent_modules + 1L
                total_removed_small_genes <- total_removed_small_genes + length(
                    genes
                )
                split_summary_rows[[length(
                    split_summary_rows
                ) + 1L]] <- data.frame(
                    parent_color = this_color,
                    parent_label = parent_label,
                    resolution = this_resolution,
                    parent_genes = length(genes),
                    n_submodules_raw = n_sub_raw,
                    n_submodules = 0L,
                    removed_small_submodules = removed_small_submodules,
                    removed_small_genes = length(genes),
                    status = "dropped_parent_below_min_size",
                    stringsAsFactors = FALSE
                )
                next
            }
            row_ptr <- row_ptr + 1L
            new_rows[[row_ptr]] <- row_i
            split_summary_rows[[length(split_summary_rows) + 1L]] <- data.frame(
                parent_color = this_color,
                parent_label = parent_label,
                resolution = this_resolution,
                parent_genes = length(genes),
                n_submodules_raw = n_sub_raw,
                n_submodules = 1L,
                removed_small_submodules = 0L,
                removed_small_genes = 0L,
                status = if (isTRUE(drop_small_submodules)) "skipped_after_small_module_filter" else "skipped_single_submodule",
                stringsAsFactors = FALSE
            )
            next
        }
        member_levels <- member_levels[kept_idx]
        member_levels <- .hc_order_split_member_levels(
            membership = membership,
            member_levels = member_levels,
            gfc_all = gfc_all
        )
        n_sub <- length(member_levels)
        total_removed_small_submodules <- total_removed_small_submodules + removed_small_submodules
        total_removed_small_genes <- total_removed_small_genes + removed_small_genes

        child_colors <- .hc_generate_module_shades(
            base_color = this_color,
            n = n_sub,
            avoid = used_colors
        )
        used_colors <- c(used_colors, child_colors)
        child_labels <- paste0(parent_label, ".", seq_len(n_sub))
        names(child_labels) <- child_colors

        child_rows <- .hc_build_child_cluster_rows(
            template_row = row_i,
            membership = membership,
            member_levels = member_levels,
            child_colors = child_colors,
            child_labels = child_labels,
            gfc_all = gfc_all
        )
        for (j in seq_len(nrow(child_rows))) {
            row_ptr <- row_ptr + 1L
            new_rows[[row_ptr]] <- child_rows[j, , drop = FALSE]
        }
        total_created_submodules <- total_created_submodules + n_sub

        module_label_map <- module_label_map[setdiff(
            names(module_label_map),
            this_color
        )]
        module_label_map <- c(module_label_map, child_labels)

        split_summary_rows[[length(split_summary_rows) + 1L]] <- data.frame(
            parent_color = this_color,
            parent_label = parent_label,
            resolution = this_resolution,
            parent_genes = length(genes),
            n_submodules_raw = n_sub_raw,
            n_submodules = n_sub,
            removed_small_submodules = removed_small_submodules,
            removed_small_genes = removed_small_genes,
            status = "split_ok",
            stringsAsFactors = FALSE
        )
    }
    list(
        before_cluster_info = before_cluster_info,
        before_module_label_map = before_module_label_map,
        new_rows = new_rows,
        row_ptr = row_ptr,
        split_summary_rows = split_summary_rows,
        total_created_submodules = total_created_submodules,
        total_removed_small_submodules = total_removed_small_submodules,
        total_removed_small_genes = total_removed_small_genes,
        total_removed_small_parent_modules = total_removed_small_parent_modules,
        module_label_map = module_label_map
    )
}

#' Store the split modules, their labels and the split history
#' Part of .hc_split_modules_driver().
#' @noRd
.hc_sm_store_split <- function(
    row_ptr,
    new_rows,
    module_label_map,
    module_prefix,
    hcobject,
    split_summary_rows,
    modules,
    cluster_algo,
    no_of_iterations,
    resolution,
    resolution_by_module,
    partition_type,
    seed,
    drop_small_submodules,
    min_submodule_size,
    min_module_size,
    resolution_grid,
    resolution_test_only,
    resolved,
    before_cluster_info,
    before_module_label_map
) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (row_ptr == 0L) {
        stop(
            "No module rows were retained after split; this should never ",
            "happen."
        )
    }

    new_cluster_info <- do.call(rbind, new_rows[seq_len(row_ptr)])
    rownames(new_cluster_info) <- NULL

    included_new <- if ("cluster_included" %in% colnames(new_cluster_info)) {
        as.character(
            new_cluster_info$color[as.character(
                new_cluster_info$cluster_included
            ) == "yes"]
        )
    } else {
        as.character(new_cluster_info$color)
    }
    included_new <- unique(included_new)
    if (length(included_new) == 0) {
        stop("Split produced no included modules.")
    }

    missing_map <- setdiff(included_new, names(module_label_map))
    if (length(missing_map) > 0) {
        map_start <- length(module_label_map) + 1L
        module_label_map <- c(
            module_label_map,
            stats::setNames(
                paste0(
                    module_prefix,
                    seq.int(map_start, length.out = length(missing_map))
                ),
                missing_map
            )
        )
    }
    module_label_map <- module_label_map[included_new]

    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "cluster_information"),
        new_cluster_info
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "module_label_map"),
        module_label_map
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "heatmap_cluster"),
        NULL
    )

    hcobject <- .hc_clear_outputs_after_module_change(
        hcobject = hcobject
    )$hcobject

    split_summary <- if (length(split_summary_rows) > 0) {
        do.call(rbind, split_summary_rows)
    } else {
        data.frame()
    }

    sat <- hcobject[["satellite_outputs"]]
    if (is.null(sat) || !is.list(sat)) {
        sat <- list()
    }
    hist <- sat[["module_split_history"]]
    if (is.null(hist) || !is.list(hist)) {
        hist <- list()
    }

    history_entry <- list(
        timestamp = as.character(Sys.time()),
        parameters = list(
            modules = as.character(modules),
            cluster_algo = cluster_algo,
            no_of_iterations = as.integer(round(no_of_iterations)),
            resolution = resolution,
            resolution_by_module = resolution_by_module,
            partition_type = partition_type,
            seed = as.integer(round(seed)),
            drop_small_submodules = drop_small_submodules,
            min_submodule_size = min_submodule_size,
            min_module_size = min_module_size,
            resolution_grid = resolution_grid,
            resolution_test_only = resolution_test_only
        ),
        resolved_modules = resolved$resolution_table,
        split_summary = split_summary,
        before = list(
            cluster_information = before_cluster_info,
            module_label_map = before_module_label_map
        ),
        after = list(
            cluster_information = new_cluster_info,
            module_label_map = module_label_map
        )
    )
    hist[[length(hist) + 1L]] <- history_entry
    sat[["module_split_history"]] <- hist
    sat[["module_split_last"]] <- history_entry
    module_gene_list_tbl <- .hc_module_gene_list_from_cluster_info(
        cluster_info = new_cluster_info,
        module_label_map = module_label_map
    )
    sat[["module_gene_list"]] <- module_gene_list_tbl
    hcobject <- .hc_set_hcobject_slot(hcobject, "satellite_outputs", sat)

    module_gene_list_name <- .hc_module_gene_list_filename(
        module_label_map = module_label_map,
        split_history = hist
    )
    tryCatch(
        .hc_write_xlsx_atomic(
            x = list(module_gene_list = module_gene_list_tbl),
            file = .hc_output_file(module_gene_list_name, hcobject = hcobject),
            overwrite = TRUE
        ),
        error = function(e) {
            warning(
                "Could not write ", module_gene_list_name, ": ",
                base::conditionMessage(e),
                call. = FALSE
            )
        }
    )
    list(
        new_cluster_info = new_cluster_info,
        hcobject = hcobject,
        split_summary = split_summary,
        hist = hist
    )
}


.hc_preview_split_resolutions <- function(
    merged_net,
    cluster_info,
    target_colors,
    module_label_map,
    cluster_algo,
    no_of_iterations,
    partition_type,
    seed,
    resolution_grid,
    drop_small_submodules,
    min_submodule_size,
    all_graph_nodes
) {
    if (length(target_colors) == 0 || length(resolution_grid) == 0) {
        return(list(
            by_module = data.frame(),
            by_resolution = data.frame()
        ))
    }

    cluster_info <- as.data.frame(cluster_info, stringsAsFactors = FALSE)
    cluster_included <- if ("cluster_included" %in% colnames(cluster_info)) {
        as.character(cluster_info$cluster_included) == "yes"
    } else {
        rep(TRUE, nrow(cluster_info))
    }
    base_included_modules <- sum(cluster_included)

    rows <- list()
    for (color in target_colors) {
        idx <- which(as.character(cluster_info$color) == as.character(color))
        if (length(idx) == 0) {
            next
        }
        row_i <- cluster_info[idx[[1]], , drop = FALSE]
        parent_label <- if (color %in% names(module_label_map)) {
            as.character(module_label_map[[color]])
        } else {
            as.character(color)
        }
        genes <- .hc_parse_genes_from_gene_n(row_i$gene_n[[1]])
        genes <- genes[genes %in% all_graph_nodes]
        genes <- unique(genes)

        for (res in resolution_grid) {
            n_sub_raw <- 1L
            n_sub_kept <- 1L
            removed_small_submodules <- 0L
            removed_small_genes <- 0L
            would_split <- FALSE
            status <- "skipped_too_few_genes"

            if (length(genes) >= 3) {
                subgraph <- igraph::induced_subgraph(merged_net, vids = genes)
                mem <- .hc_split_membership(
                    graph_obj = subgraph,
                    cluster_algo = cluster_algo,
                    no_of_iterations = no_of_iterations,
                    resolution = as.numeric(res),
                    partition_type = partition_type,
                    seed = seed
                )

                if (!is.null(mem) && length(mem) > 0) {
                    member_sizes <- as.integer(
                        sort(table(mem), decreasing = TRUE)
                    )
                    n_sub_raw <- length(member_sizes)
                    n_sub_kept <- n_sub_raw
                    if (isTRUE(drop_small_submodules)) {
                        keep_mask <- member_sizes >= min_submodule_size
                        n_sub_kept <- sum(keep_mask)
                        removed_small_submodules <- sum(!keep_mask)
                        if (removed_small_submodules > 0) {
                            removed_small_genes <- sum(member_sizes[!keep_mask])
                        }
                    }
                    would_split <- n_sub_kept >= 2
                    status <- if (would_split) "would_split" else "would_not_split"
                } else {
                    status <- "skipped_failed_membership"
                }
            }

            rows[[length(rows) + 1L]] <- data.frame(
                parent_color = as.character(color),
                parent_label = parent_label,
                parent_genes = length(genes),
                resolution = as.numeric(res),
                n_submodules_raw = as.integer(n_sub_raw),
                n_submodules_kept = as.integer(n_sub_kept),
                removed_small_submodules = as.integer(removed_small_submodules),
                removed_small_genes = as.integer(removed_small_genes),
                would_split = isTRUE(would_split),
                status = status,
                stringsAsFactors = FALSE
            )
        }
    }

    if (length(rows) == 0) {
        return(list(
            by_module = data.frame(),
            by_resolution = data.frame()
        ))
    }
    by_module <- do.call(rbind, rows)
    rownames(by_module) <- NULL

    res_levels <- unique(by_module$resolution)
    by_res_rows <- vector("list", length(res_levels))
    for (i in seq_along(res_levels)) {
        res <- res_levels[[i]]
        sub <- by_module[by_module$resolution == res, , drop = FALSE]
        n_modules_tested <- nrow(sub)
        n_modules_would_split <- sum(sub$would_split)
        total_created_submodules <- sum(
            ifelse(sub$would_split, sub$n_submodules_kept, 0L)
        )
        total_removed_small_submodules <- sum(sub$removed_small_submodules)
        total_removed_small_genes <- sum(sub$removed_small_genes)
        resulting_included_modules <- base_included_modules - n_modules_would_split + total_created_submodules

        by_res_rows[[i]] <- data.frame(
            resolution = as.numeric(res),
            n_modules_tested = as.integer(n_modules_tested),
            n_modules_would_split = as.integer(n_modules_would_split),
            total_created_submodules = as.integer(total_created_submodules),
            total_removed_small_submodules = as.integer(
                total_removed_small_submodules
            ),
            total_removed_small_genes = as.integer(total_removed_small_genes),
            resulting_included_modules = as.integer(resulting_included_modules),
            stringsAsFactors = FALSE
        )
    }
    by_resolution <- do.call(rbind, by_res_rows)
    rownames(by_resolution) <- NULL

    list(
        by_module = by_module,
        by_resolution = by_resolution
    )
}

#' Undo module splitting
#'
#' Restores cluster assignments from the split history created by
#' [hc_split_modules()].
#'
#' @param which Either `"last"` (undo one split step) or `"all"` (restore the
#'  original pre-split cluster state).
#' @param verbose Logical; print progress messages.
#' @noRd
.hc_unsplit_modules_driver <- function(
    which = c("last", "all"),
    verbose = TRUE,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    which <- base::match.arg(which)

    sat <- hcobject[["satellite_outputs"]]
    if (is.null(sat) ||
        !is.list(sat) ||
        !("module_split_history" %in% names(sat))) {
        stop("No module split history found.")
    }
    hist <- sat[["module_split_history"]]
    if (is.null(hist) || !is.list(hist) || length(hist) == 0) {
        stop("No module split history found.")
    }

    if (which == "last") {
        entry <- hist[[length(hist)]]
        if (length(hist) == 1) {
            hist <- list()
        } else {
            hist <- hist[-length(hist)]
        }
    } else {
        entry <- hist[[1]]
        hist <- list()
    }

    before <- entry[["before"]]
    if (is.null(before) ||
        !is.list(before) ||
        is.null(before[["cluster_information"]])) {
        stop(
            "Split history entry is malformed: missing ",
            "`before$cluster_information`."
        )
    }

    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "cluster_information"),
        before[["cluster_information"]]
    )
    if (!is.null(before[["module_label_map"]])) {
        hcobject <- .hc_set_hcobject_slot(
            hcobject,
            c("integrated_output", "cluster_calc", "module_label_map"),
            before[["module_label_map"]]
        )
    } else {
        hcobject <- .hc_set_hcobject_slot(
            hcobject,
            c("integrated_output", "cluster_calc", "module_label_map"),
            NULL
        )
    }
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "heatmap_cluster"),
        NULL
    )

    hcobject <- .hc_clear_outputs_after_module_change(
        hcobject = hcobject
    )$hcobject

    sat[["module_split_history"]] <- hist
    sat[["module_split_last_restore"]] <- list(
        timestamp = as.character(Sys.time()),
        restored_which = which,
        remaining_history_depth = length(hist)
    )
    if (length(hist) == 0) {
        sat[["module_split_last"]] <- NULL
    } else {
        sat[["module_split_last"]] <- hist[[length(hist)]]
    }
    hcobject <- .hc_set_hcobject_slot(hcobject, "satellite_outputs", sat)

    .hc_legacy_out(hcobject, if (isTRUE(verbose)) {
        message(
            "hc_unsplit_modules(): restored `", which, "` split state; ",
            "history depth = ", length(hist), "."
        )
    })
}


.hc_normalize_module_label_map_for_split <- function(
    module_label_map,
    available_colors,
    module_prefix = "M"
) {
    available_colors <- unique(as.character(available_colors))
    if (length(available_colors) == 0) {
        return(character())
    }

    if (is.null(module_label_map) || length(module_label_map) == 0) {
        return(stats::setNames(
            paste0(module_prefix, seq_along(available_colors)),
            available_colors
        ))
    }

    map_names <- names(module_label_map)
    module_label_map <- as.character(module_label_map)
    if (!is.null(map_names) && length(map_names) == length(module_label_map)) {
        names(module_label_map) <- as.character(map_names)
    }

    missing_before <- setdiff(available_colors, names(module_label_map))
    if (length(missing_before) > 0 && !is.null(names(module_label_map))) {
        inverse_map <- stats::setNames(
            names(module_label_map),
            as.character(module_label_map)
        )
        if (all(available_colors %in% names(inverse_map))) {
            module_label_map <- inverse_map
        }
    }

    module_label_map <- module_label_map[names(
        module_label_map
    ) %in% available_colors]
    missing_map <- setdiff(available_colors, names(module_label_map))
    if (length(missing_map) > 0) {
        start_idx <- length(module_label_map) + 1L
        module_label_map <- c(
            module_label_map,
            stats::setNames(
                paste0(
                    module_prefix,
                    seq.int(start_idx, length.out = length(missing_map))
                ),
                missing_map
            )
        )
    }

    module_label_map[available_colors]
}

.hc_split_module_order <- function(cluster_calc, available_colors) {
    available_colors <- unique(as.character(available_colors))
    if (length(available_colors) == 0) {
        return(character())
    }

    row_order <- tryCatch(
        cluster_calc[["heatmap_row_order"]],
        error = function(e) NULL
    )
    row_order <- as.character(unlist(row_order, use.names = FALSE))
    row_order <- row_order[!is.na(row_order) & nzchar(row_order) & row_order %in% available_colors]
    if (length(row_order) == 0) {
        heatmap_info <- tryCatch(
            .hc_heatmap_cache_info(cluster_calc),
            error = function(e) NULL
        )
        row_order <- if (!is.null(heatmap_info)) {
            as.character(heatmap_info$row_order)
        } else {
            character()
        }
        row_order <- row_order[!is.na(row_order) & nzchar(row_order) & row_order %in% available_colors]
    }

    if (length(row_order) == 0) {
        return(available_colors)
    }
    unique(c(row_order, setdiff(available_colors, row_order)))
}

.hc_resolve_modules_for_split <- function(
    modules,
    available_colors,
    module_label_map,
    module_order = NULL
) {
    available_colors <- unique(as.character(available_colors))
    module_order <- unique(as.character(module_order))
    module_order <- module_order[!is.na(module_order) & nzchar(module_order) & module_order %in% available_colors]
    if (length(module_order) == 0) {
        module_order <- available_colors
    } else {
        module_order <- c(module_order, setdiff(available_colors, module_order))
    }
    label_to_color <- stats::setNames(
        names(module_label_map),
        as.character(module_label_map)
    )

    resolved_colors <- character(0)
    resolution_rows <- list()
    input_vec <- modules
    if (is.list(input_vec)) {
        input_vec <- as.list(input_vec)
    } else if (is.numeric(input_vec)) {
        input_vec <- as.list(input_vec)
    } else {
        input_vec <- as.list(as.character(input_vec))
    }

    for (i in seq_along(input_vec)) {
        x <- input_vec[[i]]
        x_chr <- as.character(x)
        status <- "ok"
        resolved <- NA_character_

        if (is.numeric(x) && is.finite(x)) {
            idx <- if (abs(
                x - round(x)
            ) < 1e-8) {
                as.integer(round(x))
            } else {
                NA_integer_
            }
            if (!is.na(idx) && idx >= 1 && idx <= length(module_order)) {
                resolved <- module_order[[idx]]
            } else {
                status <- "not_found"
            }
        } else {
            x_chr <- trimws(x_chr)
            if (x_chr %in% available_colors) {
                resolved <- x_chr
            } else if (x_chr %in% names(label_to_color)) {
                resolved <- as.character(label_to_color[[x_chr]])
            } else if (grepl("^[0-9]+$", x_chr)) {
                idx <- .hc_as_integer_safely(x_chr)
                if (!is.na(idx) && idx >= 1 && idx <= length(module_order)) {
                    resolved <- module_order[[idx]]
                } else {
                    status <- "not_found"
                }
            } else {
                status <- "not_found"
            }
        }

        if (!is.na(resolved) && !(resolved %in% available_colors)) {
            status <- "not_found"
            resolved <- NA_character_
        }

        if (!is.na(resolved)) {
            resolved_colors <- c(resolved_colors, resolved)
        }

        resolved_label <- if (!is.na(resolved) && resolved %in% names(
            module_label_map
        )) {
            as.character(module_label_map[[resolved]])
        } else {
            NA_character_
        }
        resolved_index <- if (!is.na(resolved)) {
            match(resolved, module_order)
        } else {
            NA_integer_
        }

        resolution_rows[[length(resolution_rows) + 1L]] <- data.frame(
            input = x_chr,
            resolved_index = as.integer(resolved_index),
            resolved_color = resolved,
            resolved_label = resolved_label,
            status = status,
            stringsAsFactors = FALSE
        )
    }

    resolution_table <- do.call(rbind, resolution_rows)
    resolved_colors <- unique(resolved_colors[!is.na(resolved_colors)])
    resolved_labels <- if (length(resolved_colors) == 0) {
        character(0)
    } else {
        out <- module_label_map[resolved_colors]
        out[is.na(out)] <- resolved_colors[is.na(out)]
        as.character(out)
    }

    list(
        target_colors = resolved_colors,
        resolved_labels = resolved_labels,
        resolution_table = resolution_table
    )
}

.hc_split_resolution_by_module <- function(
    resolution,
    target_colors,
    resolved_labels,
    resolution_table = NULL
) {
    if (!is.numeric(resolution) ||
        length(resolution) == 0 ||
        any(!is.finite(resolution)) ||
        any(resolution <= 0)) {
        stop("`resolution` must contain positive finite numeric value(s).")
    }

    target_colors <- unique(as.character(target_colors))
    resolved_labels <- as.character(resolved_labels)
    if (length(target_colors) == 0) {
        return(stats::setNames(numeric(0), character(0)))
    }
    if (length(resolved_labels) != length(target_colors)) {
        resolved_labels <- target_colors
    }

    resolution_names <- names(resolution)
    resolution <- as.numeric(resolution)
    if (!is.null(resolution_names) &&
        length(resolution_names) == length(resolution)) {
        names(resolution) <- as.character(resolution_names)
    }

    resolution_names <- names(resolution)
    resolution_names_trimmed <- if (is.null(resolution_names)) {
        character(length(resolution))
    } else {
        trimws(as.character(resolution_names))
    }
    has_any_names <- any(
        !is.na(resolution_names_trimmed) & nzchar(resolution_names_trimmed)
    )
    if (!has_any_names) {
        if (length(resolution) == 1) {
            return(
                stats::setNames(
                    rep(as.numeric(resolution[[1]]), length(target_colors)),
                    target_colors
                )
            )
        }
        if (length(resolution) != length(target_colors)) {
            stop(
                "`resolution` must be length 1 or have one value per ",
                "resolved module (",
                length(target_colors), "); got ", length(resolution), "."
            )
        }
        return(stats::setNames(as.numeric(resolution), target_colors))
    }

    resolution_names <- resolution_names_trimmed
    if (length(resolution_names) != length(resolution) ||
        any(is.na(resolution_names) | !nzchar(resolution_names))) {
        stop(
            "All values in a named `resolution` vector must have ",
            "non-empty names."
        )
    }

    input_to_color <- character(0)
    if (!is.null(resolution_table) &&
        is.data.frame(resolution_table) &&
        all(c("input", "resolved_color") %in% colnames(resolution_table))) {
        ok <- !is.na(resolution_table$resolved_color)
        if (any(ok)) {
            input_to_color <- stats::setNames(
                as.character(resolution_table$resolved_color[ok]),
                as.character(resolution_table$input[ok])
            )
        }
    }

    out <- stats::setNames(rep(NA_real_, length(target_colors)), target_colors)
    unmatched <- character(0)
    duplicated_targets <- character(0)

    for (i in seq_along(resolution)) {
        nm <- resolution_names[[i]]
        matched_color <- character(0)

        if (nm %in% target_colors) {
            matched_color <- nm
        } else {
            label_hits <- target_colors[resolved_labels == nm]
            input_hits <- input_to_color[names(input_to_color) == nm]
            matched_color <- unique(c(label_hits, unname(input_hits)))
            matched_color <- matched_color[matched_color %in% target_colors]
        }

        if (length(matched_color) == 0) {
            unmatched <- c(unmatched, nm)
            next
        }
        if (length(matched_color) > 1) {
            duplicated_targets <- c(duplicated_targets, nm)
            next
        }

        color <- matched_color[[1]]
        if (!is.na(out[[color]]) &&
            !isTRUE(all.equal(out[[color]], as.numeric(resolution[[i]])))) {
            duplicated_targets <- c(duplicated_targets, nm)
            next
        }
        out[[color]] <- as.numeric(resolution[[i]])
    }

    if (length(unmatched) > 0) {
        stop(
            "`resolution` names must match requested module labels, ",
            "module colors, or input module identifiers. ",
            "Unmatched: ", paste(unique(unmatched), collapse = ", "), "."
        )
    }
    if (length(duplicated_targets) > 0) {
        stop(
            "`resolution` names must map to one unique requested module. ",
            "Ambiguous or conflicting names: ",
            paste(unique(duplicated_targets), collapse = ", "), "."
        )
    }

    missing_idx <- which(is.na(out))
    if (length(missing_idx) > 0) {
        missing_desc <- paste0(
            resolved_labels[missing_idx],
            " (",
            target_colors[missing_idx],
            ")"
        )
        stop(
            "`resolution` must provide one value for each resolved ",
            "module. Missing: ",
            paste(missing_desc, collapse = ", "), "."
        )
    }

    out
}

.hc_split_membership <- function(
    graph_obj,
    cluster_algo = "cluster_leiden",
    no_of_iterations = 2L,
    resolution = 0.1,
    partition_type = "RBConfigurationVertexPartition",
    seed = 168575L
) {
    if (igraph::vcount(graph_obj) <= 1) {
        out <- rep(1L, igraph::vcount(graph_obj))
        names(out) <- as.character(igraph::V(graph_obj)$name)
        return(out)
    }

    get_membership_single <- function(algo) {
        if (algo == "cluster_leiden") {
            part <- leidenbase::leiden_find_partition(
                igraph = graph_obj,
                partition_type = partition_type,
                edge_weights = igraph::E(graph_obj)$weight,
                resolution = resolution,
                num_iter = no_of_iterations,
                seed = seed
            )
            mem <- .hc_as_integer_safely(part$membership) + 1L
            names(mem) <- as.character(igraph::V(graph_obj)$name)
            return(mem)
        }

        if (!exists(algo, mode = "function", where = asNamespace("igraph"), inherits = FALSE)) {
            stop("Unknown clustering algorithm: ", algo)
        }
        fun <- getExportedValue("igraph", algo)
        fit <- tryCatch(fun(graph_obj), error = function(e) NULL)
        if (is.null(fit)) {
            return(NULL)
        }
        mem <- tryCatch(igraph::membership(fit), error = function(e) NULL)
        if (is.null(mem) && !is.null(fit$membership)) {
            mem <- fit$membership
        }
        if (is.null(mem)) {
            return(NULL)
        }

        if (is.list(mem) && !is.numeric(mem)) {
            # Older/newer igraph variants can expose a list-of-members
            # representation.
            vec <- rep(NA_integer_, igraph::vcount(graph_obj))
            for (ii in seq_along(mem)) {
                idx <- .hc_as_integer_safely(mem[[ii]])
                idx <- idx[is.finite(idx) & idx >= 1 & idx <= length(vec)]
                vec[idx] <- ii
            }
            mem <- vec
        }

        mem <- .hc_as_integer_safely(mem)
        if (all(is.na(mem))) {
            return(NULL)
        }
        if (is.null(names(mem)) || all(!nzchar(names(mem)))) {
            names(mem) <- as.character(igraph::V(graph_obj)$name)
        }
        mem
    }

    if (cluster_algo == "auto") {
        algos <- c(
            "cluster_leiden",
            "cluster_louvain",
            "cluster_fast_greedy",
            "cluster_infomap",
            "cluster_walktrap",
            "cluster_label_prop"
        )
        best_mem <- NULL
        best_mod <- -Inf
        for (algo in algos) {
            mem <- tryCatch(
                get_membership_single(algo),
                error = function(e) NULL
            )
            if (is.null(mem) || length(mem) != igraph::vcount(graph_obj)) {
                next
            }
            mod <- tryCatch(
                igraph::modularity(graph_obj, mem),
                error = function(e) NA_real_
            )
            if (is.finite(mod) && mod > best_mod) {
                best_mod <- mod
                best_mem <- mem
            }
        }
        if (is.null(best_mem)) {
            out <- rep(1L, igraph::vcount(graph_obj))
            names(out) <- as.character(igraph::V(graph_obj)$name)
            return(out)
        }
        out <- as.integer(as.factor(best_mem))
        names(out) <- names(best_mem)
        return(out)
    }

    mem <- get_membership_single(cluster_algo)
    if (is.null(mem)) {
        out <- rep(1L, igraph::vcount(graph_obj))
        names(out) <- as.character(igraph::V(graph_obj)$name)
        return(out)
    }
    out <- as.integer(as.factor(mem))
    names(out) <- names(mem)
    out
}

.hc_order_split_member_levels <- function(
    membership,
    member_levels,
    gfc_all
) {
    member_levels <- as.character(member_levels)
    if (length(member_levels) <= 1 ||
        is.null(gfc_all) ||
        !is.data.frame(gfc_all) ||
        !("Gene" %in% colnames(gfc_all))) {
        return(member_levels)
    }

    # Submodules are ordered by hierarchical clustering of their mean GFC
    # profiles. Euclidean distance is invariant to column permutation, so the
    # displayed heatmap column order has no bearing on this ordering.
    value_idx <- .hc_gfc_value_col_idx(gfc_all)
    if (length(value_idx) == 0) {
        return(member_levels)
    }

    row_means <- lapply(member_levels, function(lvl) {
        genes_k <- names(membership)[membership == as.integer(lvl)]
        genes_k <- unique(genes_k[!is.na(genes_k) & genes_k != ""])
        sub <- gfc_all[gfc_all$Gene %in% genes_k, value_idx, drop = FALSE]
        if (nrow(sub) == 0) {
            return(rep(NA_real_, length(value_idx)))
        }
        mat <- as.matrix(data.frame(lapply(sub, identity), check.names = FALSE))
        storage.mode(mat) <- "numeric"
        colMeans(mat, na.rm = TRUE)
    })
    profile_mat <- do.call(rbind, row_means)
    rownames(profile_mat) <- member_levels
    profile_mat[!is.finite(profile_mat)] <- 0

    if (nrow(profile_mat) <= 1 || ncol(profile_mat) == 0) {
        return(member_levels)
    }
    ordered <- tryCatch(
        {
            rownames(profile_mat)[stats::hclust(
                stats::dist(profile_mat),
                method = "complete"
            )$order]
        },
        error = function(e) NULL
    )
    if (is.null(ordered) || length(ordered) == 0) {
        return(member_levels)
    }
    unique(c(as.character(ordered), setdiff(member_levels, ordered)))
}

.hc_build_child_cluster_rows <- function(
    template_row,
    membership,
    member_levels,
    child_colors,
    child_labels,
    gfc_all
) {
    out <- template_row[rep(1, length(member_levels)), , drop = FALSE]

    for (k in seq_along(member_levels)) {
        lvl <- member_levels[[k]]
        genes_k <- names(membership)[membership == as.integer(lvl)]
        genes_k <- genes_k[!is.na(genes_k) & genes_k != ""]
        genes_k <- unique(genes_k)

        if ("clusters" %in% colnames(out)) {
            out$clusters[[k]] <- child_labels[[k]]
        }
        if ("gene_no" %in% colnames(out)) {
            out$gene_no[[k]] <- length(genes_k)
        }
        if ("gene_n" %in% colnames(out)) {
            out$gene_n[[k]] <- paste0(genes_k, collapse = ",")
        }
        if ("cluster_included" %in% colnames(out)) {
            out$cluster_included[[k]] <- "yes"
        }
        if ("color" %in% colnames(out)) {
            out$color[[k]] <- child_colors[[k]]
        }
        if ("vertexsize" %in% colnames(out)) {
            out$vertexsize[[k]] <- 3
        }

        gfc_means <- .hc_gfc_colmeans_for_genes(gfc_all, genes = genes_k)
        if ("conditions" %in% colnames(out)) {
            out$conditions[[k]] <- paste0(names(gfc_means), collapse = "#")
        }
        if ("grp_means" %in% colnames(out)) {
            out$grp_means[[k]] <- paste0(round(gfc_means, 3), collapse = ",")
        }
    }

    out
}

.hc_parse_genes_from_gene_n <- function(gene_n_value) {
    if (is.null(gene_n_value) ||
        length(gene_n_value) == 0 ||
        is.na(gene_n_value)) {
        return(character(0))
    }
    genes <- unlist(
        strsplit(as.character(gene_n_value), ",", fixed = TRUE),
        use.names = FALSE
    )
    genes <- trimws(as.character(genes))
    genes[genes != ""]
}

.hc_generate_module_shades <- function(base_color, n, avoid = character(0)) {
    if (n <= 1) {
        return(base_color)
    }

    mix_color <- function(col_a, col_b, alpha) {
        a <- grDevices::col2rgb(col_a) / 255
        b <- grDevices::col2rgb(col_b) / 255
        m <- (1 - alpha) * a + alpha * b
        grDevices::rgb(m[1], m[2], m[3])
    }

    dark <- mix_color(base_color, "#000000", 0.25)
    light <- mix_color(base_color, "#FFFFFF", 0.35)
    cols <- grDevices::colorRampPalette(c(dark, base_color, light))(n)

    avoid <- unique(as.character(avoid))
    for (i in seq_along(cols)) {
        if (!(cols[[i]] %in% avoid) && !duplicated(cols)[[i]]) {
            next
        }

        base_hsv <- grDevices::rgb2hsv(grDevices::col2rgb(cols[[i]]) / 255)
        h <- as.numeric(base_hsv[1, 1])
        s <- as.numeric(base_hsv[2, 1])
        v <- as.numeric(base_hsv[3, 1])

        trial <- 0L
        repeat {
            trial <- trial + 1L
            h_new <- (h + (trial * 0.03)) %% 1
            s_new <- min(1, max(0.3, s + ((trial %% 2) * 0.08)))
            v_new <- min(1, max(0.25, v - ((trial %% 3) * 0.06)))
            candidate <- grDevices::hsv(h = h_new, s = s_new, v = v_new)
            if (!(candidate %in% c(avoid, cols[seq_len(max(1L, i - 1L))]))) {
                cols[[i]] <- candidate
                break
            }
            if (trial > 25L) {
                cols[[i]] <- candidate
                break
            }
        }
    }
    cols
}

.hc_clear_outputs_after_module_change <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "enrichments"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "upstream_inference"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "knowledge_network"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "labelled_network"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "network_col_by_module"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "heatmap_cluster"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "heatmap_cluster_raw"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "heatmap_matrix"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "cluster_calc", "heatmap_row_order"),
        NULL
    )

    sat <- hcobject[["satellite_outputs"]]
    if (is.null(sat) || !is.list(sat)) {
        sat <- list()
    }

    sat[["enrichments"]] <- NULL
    sat[["upstream_inference"]] <- NULL
    sat[["knowledge_network"]] <- NULL
    sat[["labelled_network"]] <- NULL
    sat[["network_col_by_module"]] <- NULL
    # Mean GFC per module is derived from the heatmap matrix, which the module
    # change just invalidated. Unlike `module_gene_list` it cannot be rebuilt
    # from `cluster_information` alone, so drop it rather than leave stale rows
    # behind (they would still name modules that no longer exist). Re-running
    # `hc_plot_cluster_heatmap()` recreates it.
    sat[["module_gfc_means"]] <- NULL

    sat_names <- names(sat)
    if (!is.null(sat_names) && length(sat_names) > 0) {
        drop_nm <- sat_names[grepl("^celltype_annotation", sat_names)]
        if (length(drop_nm) > 0) {
            for (nm in drop_nm) {
                sat[[nm]] <- NULL
            }
        }
    }

    hcobject <- .hc_set_hcobject_slot(hcobject, "satellite_outputs", sat)
    .hc_legacy_out(hcobject, NULL)
}

.hc_module_gene_list_from_cluster_info <- function(
    cluster_info,
    module_label_map
) {
    if (base::is.null(cluster_info) ||
        !base::is.data.frame(cluster_info) ||
        base::nrow(cluster_info) == 0 ||
        !base::all(
            base::c("color", "gene_n") %in% base::colnames(cluster_info)
        )) {
        return(base::data.frame(
            genes = base::character(0),
            module = base::character(0),
            stringsAsFactors = FALSE
        ))
    }

    keep <- base::rep(TRUE, base::nrow(cluster_info))
    if ("cluster_included" %in% base::colnames(cluster_info)) {
        keep <- base::as.character(cluster_info$cluster_included) == "yes"
        keep[base::is.na(keep)] <- FALSE
    }
    cluster_info <- cluster_info[keep, , drop = FALSE]

    rows <- base::lapply(base::seq_len(base::nrow(cluster_info)), function(i) {
        color <- base::as.character(cluster_info$color[[i]])
        genes <- .hc_parse_genes_from_gene_n(cluster_info$gene_n[[i]])
        if (base::length(genes) == 0) {
            return(NULL)
        }
        label <- base::as.character(module_label_map[color])
        if (base::length(label) == 0 ||
            base::is.na(label[[1]]) ||
            !base::nzchar(label[[1]])) {
            label <- color
        } else {
            label <- label[[1]]
        }
        base::data.frame(
            genes = genes,
            module = base::rep(label, base::length(genes)),
            stringsAsFactors = FALSE
        )
    })
    rows <- rows[!base::vapply(
        rows,
        base::is.null,
        FUN.VALUE = base::logical(1)
    )]
    if (base::length(rows) == 0) {
        return(base::data.frame(
            genes = base::character(0),
            module = base::character(0),
            stringsAsFactors = FALSE
        ))
    }

    out <- base::do.call(base::rbind, rows)
    base::rownames(out) <- NULL
    out
}
