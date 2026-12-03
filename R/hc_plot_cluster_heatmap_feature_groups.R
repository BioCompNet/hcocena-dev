## Composition of each module by feature type (e.g. genes and metabolites),
## drawn as a stacked bar next to the module boxes of the module heatmap.

#' Check the feature groups given to hc_plot_cluster_heatmap()
#'
#' @param feature_groups `NULL`, or a named character vector or factor: one
#'   group (e.g. "gene", "metabolite") per feature, named by the feature
#'   names used in the network.
#' @param feature_group_colors `NULL`, or colours named by group.
#' @param feature_group_label Title of the annotation column and its legend.
#' @return `NULL` or a list with `groups` (named character), `levels` and
#'   `colors` (named by level), and `label`.
#' @noRd
.hc_hm_check_feature_groups <- function(feature_groups,
                                        feature_group_colors = NULL,
                                        feature_group_label = "feature type") {
    if (base::is.null(feature_groups)) {
        return(NULL)
    }
    if (!(base::is.character(feature_groups) || base::is.factor(feature_groups)) ||
        base::is.null(base::names(feature_groups)) ||
        base::any(base::is.na(base::names(feature_groups))) ||
        !base::all(base::nzchar(base::names(feature_groups)))) {
        stop(
            "`feature_groups` must be a named character vector or factor: ",
            "one group per feature, named by the feature (node) names, e.g. ",
            "c(Il1b = \"gene\", MET_lactate = \"metabolite\").",
            call. = FALSE
        )
    }
    if (base::anyDuplicated(base::names(feature_groups))) {
        stop("`feature_groups` names each feature more than once.", call. = FALSE)
    }
    levels <- if (base::is.factor(feature_groups)) {
        base::levels(base::droplevels(feature_groups))
    } else {
        base::unique(feature_groups[!base::is.na(feature_groups)])
    }
    groups <- stats::setNames(
        base::as.character(feature_groups),
        base::names(feature_groups)
    )
    if (base::length(levels) == 0) {
        stop("`feature_groups` contains no group.", call. = FALSE)
    }
    if (!base::is.character(feature_group_label) ||
        base::length(feature_group_label) != 1 ||
        base::is.na(feature_group_label)) {
        stop("`feature_group_label` must be a single string.", call. = FALSE)
    }

    if (base::is.null(feature_group_colors)) {
        palette <- c(
            "#2E6DB4", "#C0392B", "#27AE60", "#8E44AD", "#E67E22",
            "#16A085", "#D4AC0D", "#7F8C8D", "#E84393", "#2C3E50"
        )
        if (base::length(levels) > base::length(palette)) {
            palette <- grDevices::hcl.colors(base::length(levels), "Dark 3")
        }
        colors <- stats::setNames(palette[base::seq_along(levels)], levels)
    } else {
        if (base::is.null(base::names(feature_group_colors)) ||
            !base::all(levels %in% base::names(feature_group_colors))) {
            stop(
                "`feature_group_colors` must be named by group and give a ",
                "colour for each of: ",
                base::paste(levels, collapse = ", "), ".",
                call. = FALSE
            )
        }
        colors <- base::vapply(
            feature_group_colors[levels],
            base::as.character,
            base::character(1)
        )
        ok <- base::vapply(colors, function(cl) {
            !base::inherits(
                tryCatch(grDevices::col2rgb(cl), error = function(e) e),
                "error"
            )
        }, base::logical(1))
        if (!base::all(ok)) {
            stop(
                "`feature_group_colors` contains invalid colours: ",
                base::paste(colors[!ok], collapse = ", "), ".",
                call. = FALSE
            )
        }
    }
    list(
        groups = groups,
        levels = levels,
        colors = colors,
        label = feature_group_label
    )
}

#' Count the features of each module per group
#'
#' @param fg Output of `.hc_hm_check_feature_groups()`.
#' @param cluster_gene_map Named list: module colour -> features.
#' @param clusters Module colours in the row order of the heatmap.
#' @return A row-annotation entry: a list with `kind = "feature_groups"`,
#'   `label`, `mat` (modules x groups, counts) and `colors`. Features without
#'   a group are counted as "no group" (grey).
#' @noRd
.hc_hm_feature_group_entry <- function(fg, cluster_gene_map, clusters) {
    if (base::is.null(fg)) {
        return(NULL)
    }
    clusters <- base::as.character(clusters)
    members <- base::lapply(clusters, function(cl) {
        base::as.character(cluster_gene_map[[cl]])
    })
    all_members <- base::unique(base::unlist(members, use.names = FALSE))
    if (!base::any(all_members %in% base::names(fg$groups))) {
        stop(
            "None of the module members is named in `feature_groups`. ",
            "Its names must be the feature (node) names of the network, e.g. ",
            base::paste0(
                "\"", .hc_head_chr(all_members, 3), "\"",
                collapse = ", "
            ), ".",
            call. = FALSE
        )
    }
    no_group <- "no group"
    cols <- fg$levels
    colors <- fg$colors[cols]
    has_missing <- base::any(base::is.na(fg$groups[all_members]))
    if (has_missing) {
        cols <- c(cols, no_group)
        colors <- c(colors, "#BDBDBD")
        base::names(colors)[base::length(colors)] <- no_group
    }
    mat <- base::matrix(
        0,
        nrow = base::length(clusters),
        ncol = base::length(cols),
        dimnames = list(clusters, cols)
    )
    for (i in base::seq_along(clusters)) {
        grp <- fg$groups[members[[i]]]
        grp[base::is.na(grp)] <- no_group
        tab <- base::table(base::factor(grp, levels = cols))
        mat[i, ] <- base::as.numeric(tab)
    }
    list(
        kind = "feature_groups",
        label = fg$label,
        mat = mat,
        colors = base::unname(colors),
        groups = cols
    )
}

# First n elements of a character vector (utils is not imported).
.hc_head_chr <- function(x, n) {
    x[base::seq_len(base::min(n, base::length(x)))]
}

#' Separate the feature-group entry from the enrichment entries
#' @noRd
.hc_hm_split_feature_group_entry <- function(enrichment_entries) {
    is_fg <- base::vapply(
        enrichment_entries,
        function(e) base::identical(e$kind, "feature_groups"),
        base::logical(1)
    )
    list(
        feature_group = if (base::any(is_fg)) {
            enrichment_entries[[base::which(is_fg)[[1]]]]
        } else {
            NULL
        },
        enrichment_entries = enrichment_entries[!is_fg]
    )
}

#' First row annotations of the module heatmap: module boxes, module size and,
#' with feature groups, their stacked bar right after the size. The size column
#' then counts "features", since it includes all groups.
#' @noRd
.hc_hm_count_annotations <- function(module_box_anno,
                                     gene_text_anno,
                                     gene_bar_anno,
                                     feature_group_entry = NULL,
                                     feature_group_width_cm = 0) {
    count_name <- if (base::is.null(feature_group_entry)) {
        "# genes"
    } else {
        "# features"
    }
    annos <- list(modules = module_box_anno)
    annos[[count_name]] <- gene_text_anno
    if (base::is.null(feature_group_entry)) {
        annos[["genes"]] <- gene_bar_anno
    } else {
        # the stacked bar replaces the bar of module sizes
        fg_name <- feature_group_entry$label
        while (fg_name %in% base::names(annos)) {
            fg_name <- base::paste0(fg_name, " ")
        }
        annos[[fg_name]] <- .hc_hm_feature_group_annotation(
            feature_group_entry,
            width_cm = feature_group_width_cm
        )
    }
    annos
}

#' Stacked bar of the feature groups per module, and its legend
#' @noRd
.hc_hm_feature_group_annotation <- function(entry, width_cm) {
    ComplexHeatmap::anno_barplot(
        entry$mat,
        width = grid::unit(width_cm, "cm"),
        # no segment borders: an empty group would still show as a thin line
        gp = grid::gpar(fill = entry$colors, col = NA),
        baseline = 0,
        which = "row"
    )
}

#' @noRd
.hc_hm_feature_group_legend <- function(entry) {
    ComplexHeatmap::Legend(
        labels = entry$groups,
        title = entry$label,
        legend_gp = grid::gpar(fill = entry$colors),
        type = "grid"
    )
}
