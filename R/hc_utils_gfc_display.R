#' Resolve GFC value-column indices while preserving duplicate condition names
#' @noRd
.hc_gfc_value_col_idx <- function(gfc_df) {
    if (base::is.null(gfc_df) ||
        !base::is.data.frame(gfc_df) ||
        base::ncol(gfc_df) == 0) {
        return(base::integer())
    }
    gene_idx <- base::which(base::colnames(gfc_df) %in% "Gene")
    if (base::length(gene_idx) == 0) {
        stop("`GFC_all_layers` must contain a `Gene` column.")
    }
    base::setdiff(base::seq_len(base::ncol(gfc_df)), gene_idx)
}

#' Return GFC condition names without triggering name repair on duplicates
#' @noRd
.hc_gfc_condition_names <- function(gfc_df) {
    idx <- .hc_gfc_value_col_idx(gfc_df)
    if (base::length(idx) == 0) {
        return(base::character())
    }
    base::colnames(gfc_df)[idx]
}

#' Extract the numeric GFC value frame without the `Gene` column
#' @noRd
.hc_gfc_value_frame <- function(gfc_df) {
    idx <- .hc_gfc_value_col_idx(gfc_df)
    if (base::length(idx) == 0) {
        return(base::data.frame())
    }
    out <- gfc_df[, idx, drop = FALSE]
    if (inherits(out, "DataFrame")) {
        return(.hc_to_base_data_frame_preserve_names(out))
    }
    base::data.frame(base::lapply(out, base::identity), check.names = FALSE)
}

#' Compute mean GFC values for a gene set while preserving duplicate condition
#' names
#' @noRd
.hc_gfc_colmeans_for_genes <- function(gfc_df, genes) {
    if (base::is.null(gfc_df) ||
        !base::is.data.frame(gfc_df) ||
        !"Gene" %in% base::colnames(gfc_df)) {
        stop("`GFC_all_layers` must be a data.frame with a `Gene` column.")
    }
    cond_names <- .hc_gfc_condition_names(gfc_df)
    sub_df <- gfc_df[gfc_df[["Gene"]] %in% genes, , drop = FALSE]
    val_df <- .hc_gfc_value_frame(sub_df)
    if (base::ncol(val_df) == 0) {
        return(stats::setNames(base::numeric(), base::character()))
    }
    if (base::nrow(val_df) == 0) {
        return(
            stats::setNames(base::rep(NA_real_, base::ncol(val_df)), cond_names)
        )
    }
    val_mat <- base::as.matrix(val_df)
    storage.mode(val_mat) <- "numeric"
    stats::setNames(base::colMeans(val_mat, na.rm = TRUE), cond_names)
}

.hc_group_values_from_annotation_for_gfc <- function(anno_df, voi = NULL) {
    if (base::is.null(anno_df) ||
        !base::is.data.frame(anno_df) ||
        base::nrow(anno_df) == 0) {
        return(base::character())
    }

    candidate_cols <- base::intersect(
        base::as.character(voi),
        base::colnames(anno_df)
    )
    grp <- if (base::length(candidate_cols) > 1) {
        do.call(
            base::paste,
            base::c(anno_df[, candidate_cols, drop = FALSE], sep = "-")
        )
    } else if (base::length(candidate_cols) == 1) {
        anno_df[[candidate_cols[[1]]]]
    } else {
        anno_df[[1]]
    }

    grp <- base::trimws(base::as.character(grp))
    grp[grp %in% c("", "NA", "<NA>", "[NA]", "[<NA>]")] <- NA_character_
    grp[!base::is.na(grp) & base::nzchar(grp)]
}

.hc_layer_name_map <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    layer_ids <- base::names(hcobject[["layers"]])
    if (base::is.null(layer_ids) || base::length(layer_ids) == 0) {
        anno_keys <- base::grep(
            "_anno$",
            base::names(hcobject[["data"]]),
            value = TRUE
        )
        layer_ids <- base::sub("_anno$", "", anno_keys)
    }
    if (base::is.null(layer_ids) || base::length(layer_ids) == 0) {
        return(stats::setNames(base::character(), base::character()))
    }

    layer_names <- hcobject[["layers_names"]]
    if (base::is.null(layer_names) ||
        base::length(layer_names) != base::length(layer_ids)) {
        layer_names <- layer_ids
    }
    stats::setNames(
        base::as.character(layer_names),
        base::as.character(layer_ids)
    )
}

.hc_gfc_layer_source_rows <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    layer_map <- .hc_layer_name_map(hcobject)
    layer_ids <- base::names(layer_map)
    if (base::length(layer_ids) == 0) {
        return(base::data.frame())
    }

    voi <- tryCatch(
        hcobject[["global_settings"]][["voi"]],
        error = function(e) NULL
    )
    layer_specific <- hcobject[["layer_specific_outputs"]]
    out_rows <- base::vector("list", base::length(layer_ids))

    for (i in base::seq_along(layer_ids)) {
        lid <- layer_ids[[i]]
        layer_label <- layer_map[[lid]]
        anno_df <- hcobject[["data"]][[base::paste0(lid, "_anno")]]

        gfc_layer <- NULL
        if (!base::is.null(layer_specific) &&
            base::length(layer_specific) > 0) {
            gfc_layer <- tryCatch(
                layer_specific[[lid]][["part2"]][["GFC_all_genes"]],
                error = function(e) NULL
            )
            if (base::is.null(gfc_layer) && base::length(layer_specific) >= i) {
                gfc_layer <- tryCatch(
                    layer_specific[[i]][["part2"]][["GFC_all_genes"]],
                    error = function(e) NULL
                )
            }
        }

        cond_cols <- if (!base::is.null(
            gfc_layer
        ) && base::is.data.frame(gfc_layer)) {
            .hc_gfc_condition_names(gfc_layer)
        } else {
            base::sort(
                base::unique(
                    .hc_group_values_from_annotation_for_gfc(anno_df, voi = voi)
                )
            )
        }
        cond_cols <- base::as.character(cond_cols)
        cond_cols <- cond_cols[!base::is.na(
            cond_cols
        ) & base::nzchar(cond_cols)]

        grp_vals <- .hc_group_values_from_annotation_for_gfc(anno_df, voi = voi)
        grp_tbl <- if (base::length(grp_vals) > 0) base::table(grp_vals) else base::integer()
        sample_count <- .hc_as_integer_safely(grp_tbl[cond_cols])
        sample_count[base::is.na(sample_count)] <- 0L

        out_rows[[i]] <- base::data.frame(
            raw_condition = cond_cols,
            layer_id = lid,
            layer_name = layer_label,
            sample_count = sample_count,
            stringsAsFactors = FALSE
        )
    }

    out_rows <- out_rows[base::vapply(
        out_rows,
        function(x) base::is.data.frame(x) && base::nrow(x) > 0,
        FUN.VALUE = base::logical(1)
    )]
    if (base::length(out_rows) == 0) {
        return(base::data.frame())
    }

    out <- base::do.call(base::rbind, out_rows)
    out$occurrence <- stats::ave(
        base::seq_len(base::nrow(out)),
        out$raw_condition,
        FUN = base::seq_along
    )
    base::rownames(out) <- NULL
    out
}

.hc_gfc_column_display_metadata <- function(hcobject, cols) {
    on.exit(base::rm(hcobject), add = TRUE)
    cols <- base::as.character(cols)
    out <- base::data.frame(
        raw_condition = cols,
        display_label = cols,
        count_label = cols,
        layer_id = NA_character_,
        layer_name = NA_character_,
        sample_count = NA_integer_,
        stringsAsFactors = FALSE
    )
    if (base::length(cols) == 0) {
        return(out)
    }

    dup_raw <- base::duplicated(cols) | base::duplicated(cols, fromLast = TRUE)
    source <- .hc_gfc_layer_source_rows(hcobject)
    if (base::nrow(source) == 0) {
        return(out)
    }

    if (base::nrow(source) == base::length(cols) &&
        base::all(base::as.character(source$raw_condition) == cols)) {
        mapped <- source
    } else {
        occ <- stats::ave(base::seq_along(cols), cols, FUN = base::seq_along)
        mapped_idx <- base::vapply(
            base::seq_along(cols),
            function(i) {
                hit <- base::which(
                    source$raw_condition == cols[[i]] & source$occurrence == occ[[i]]
                )
                if (base::length(hit) > 0) hit[[1]] else NA_integer_
            },
            FUN.VALUE = base::integer(1)
        )
        mapped <- source[mapped_idx, , drop = FALSE]
    }

    has_map <- !base::is.na(mapped$layer_name) & base::nzchar(mapped$layer_name)
    display <- cols
    display[dup_raw & has_map] <- base::paste0(
        mapped$layer_name[dup_raw & has_map],
        ": ",
        cols[dup_raw & has_map]
    )

    count_label <- display
    has_count <- !base::is.na(mapped$sample_count) & mapped$sample_count > 0L
    count_label[has_count] <- base::paste0(
        display[has_count],
        "  [",
        mapped$sample_count[has_count],
        "]"
    )

    out$display_label <- display
    out$count_label <- count_label
    out$layer_id <- mapped$layer_id
    out$layer_name <- mapped$layer_name
    out$sample_count <- mapped$sample_count
    out
}

.hc_gfc_display_col_labels <- function(hcobject, cols) {
    on.exit(base::rm(hcobject), add = TRUE)
    .hc_gfc_column_display_metadata(hcobject, cols)$display_label
}

.hc_gfc_display_count_labels <- function(hcobject, cols) {
    on.exit(base::rm(hcobject), add = TRUE)
    .hc_gfc_column_display_metadata(hcobject, cols)$count_label
}

.hc_gfc_duplicate_condition_width_scale <- function(hcobject, cols) {
    on.exit(base::rm(hcobject), add = TRUE)
    meta <- .hc_gfc_column_display_metadata(hcobject, cols)
    if (!base::is.data.frame(meta) || base::nrow(meta) <= 1) {
        return(1)
    }

    raw_labels <- base::as.character(meta$raw_condition)
    display_labels <- base::as.character(meta$display_label)
    keep <- !base::is.na(raw_labels) & base::nzchar(raw_labels)
    raw_labels <- raw_labels[keep]
    display_labels <- display_labels[keep]
    if (base::length(raw_labels) <= 1) {
        return(1)
    }

    has_layer_prefixed_duplicates <- base::any(
        !base::is.na(display_labels) &
            base::nzchar(display_labels) &
            display_labels != raw_labels
    )
    if (!isTRUE(has_layer_prefixed_duplicates)) {
        return(1)
    }

    unique_n <- base::length(base::unique(raw_labels))
    total_n <- base::length(raw_labels)
    if (unique_n <= 0 || unique_n >= total_n) {
        return(1)
    }

    dup_factor <- total_n / unique_n
    width_scale <- 1 + (0.12 * (dup_factor - 1))
    width_scale <- base::max(1, base::min(1.25, width_scale))
    as.numeric(width_scale[[1]])
}

.hc_parse_heatmap_col_layer_suffix <- function(hcobject, cols) {
    on.exit(base::rm(hcobject), add = TRUE)
    cols <- base::as.character(cols)
    if (base::length(cols) == 0) {
        return(NULL)
    }

    layer_names <- base::unique(base::unname(.hc_layer_name_map(hcobject)))
    layer_names <- base::as.character(layer_names)
    layer_names <- layer_names[!base::is.na(
        layer_names
    ) & base::nzchar(layer_names)]
    if (base::length(layer_names) == 0) {
        return(NULL)
    }

    layer_names <- layer_names[base::order(
        base::nchar(layer_names),
        decreasing = TRUE
    )]
    parsed_layer <- base::rep(NA_character_, base::length(cols))
    parsed_prefix <- base::rep(NA_character_, base::length(cols))

    for (i in base::seq_along(cols)) {
        current_col <- cols[[i]]
        suffix_hits <- layer_names[base::endsWith(
            current_col,
            base::paste0("_", layer_names)
        )]
        if (base::length(suffix_hits) == 0) {
            next
        }
        matched_layer <- suffix_hits[[1]]
        suffix_txt <- base::paste0("_", matched_layer)
        prefix_txt <- base::substr(
            current_col,
            1,
            base::nchar(current_col) - base::nchar(suffix_txt)
        )
        parsed_layer[[i]] <- matched_layer
        parsed_prefix[[i]] <- if (base::nzchar(
            prefix_txt
        )) {
            prefix_txt
        } else {
            NA_character_
        }
    }

    if (!base::any(!base::is.na(parsed_layer) & base::nzchar(parsed_layer))) {
        return(NULL)
    }

    list(
        layer_name = parsed_layer,
        prefix = parsed_prefix
    )
}

.hc_heatmap_column_metadata_values <- function(
    hcobject,
    cols,
    metadata_column
) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (base::is.null(metadata_column) || base::length(metadata_column) == 0) {
        stop(
            "`column_gap_by` must be NULL or a non-empty metadata column name."
        )
    }
    metadata_column <- base::trimws(base::as.character(metadata_column[[1]]))
    if (base::is.na(metadata_column) || !base::nzchar(metadata_column)) {
        stop(
            "`column_gap_by` must be NULL or a non-empty metadata column name."
        )
    }

    cols <- base::as.character(cols)
    if (base::length(cols) == 0) {
        return(base::character())
    }

    clean_chr <- function(x) {
        x <- base::trimws(base::as.character(x))
        x[x %in% c("", "NA", "<NA>", "[NA]", "[<NA>]")] <- NA_character_
        x
    }
    group_vector <- function(anno_df, voi) {
        candidate_cols <- base::intersect(
            base::as.character(voi),
            base::colnames(anno_df)
        )
        grp <- if (base::length(candidate_cols) > 1) {
            do.call(
                base::paste,
                base::c(anno_df[, candidate_cols, drop = FALSE], sep = "-")
            )
        } else if (base::length(candidate_cols) == 1) {
            anno_df[[candidate_cols[[1]]]]
        } else {
            anno_df[[1]]
        }
        clean_chr(grp)
    }

    layer_map <- .hc_layer_name_map(hcobject)
    layer_ids <- base::names(layer_map)
    if (base::length(layer_ids) == 0) {
        stop(
            "`column_gap_by` cannot be used because no annotation layers ",
            "were found."
        )
    }

    meta <- .hc_gfc_column_display_metadata(hcobject, cols)
    parsed_layer_suffix <- .hc_parse_heatmap_col_layer_suffix(hcobject, cols)
    voi <- tryCatch(
        hcobject[["global_settings"]][["voi"]],
        error = function(e) NULL
    )
    data_list <- hcobject[["data"]]
    out <- base::rep(NA_character_, base::length(cols))
    metadata_found_anywhere <- FALSE

    for (i in base::seq_along(cols)) {
        candidate_layer_ids <- base::character()
        mapped_layer_id <- base::as.character(meta$layer_id[[i]])
        if (!base::is.na(mapped_layer_id) && base::nzchar(mapped_layer_id)) {
            candidate_layer_ids <- mapped_layer_id
        }
        if (base::length(candidate_layer_ids) == 0 &&
            !base::is.null(parsed_layer_suffix)) {
            parsed_layer <- base::as.character(
                parsed_layer_suffix$layer_name[[i]]
            )
            if (!base::is.na(parsed_layer) && base::nzchar(parsed_layer)) {
                candidate_layer_ids <- base::names(layer_map)[base::unname(layer_map) == parsed_layer]
            }
        }
        if (base::length(candidate_layer_ids) == 0) {
            candidate_layer_ids <- layer_ids
        }
        candidate_layer_ids <- base::unique(candidate_layer_ids)

        condition_candidates <- base::unique(clean_chr(base::c(
            cols[[i]],
            meta$raw_condition[[i]],
            if (!base::is.null(parsed_layer_suffix)) parsed_layer_suffix$prefix[[i]] else NA_character_
        )))
        condition_candidates <- condition_candidates[!base::is.na(
            condition_candidates
        )]

        values_i <- base::character()
        for (lid in candidate_layer_ids) {
            anno_df <- data_list[[base::paste0(lid, "_anno")]]
            if (base::is.null(anno_df)) {
                layer_pos <- base::match(lid, layer_ids)
                if (!base::is.na(layer_pos)) {
                    anno_df <- data_list[[base::paste0(
                        "set",
                        layer_pos,
                        "_anno"
                    )]]
                }
            }
            if (base::is.null(anno_df) || !base::is.data.frame(anno_df)) {
                next
            }
            if (!(metadata_column %in% base::colnames(anno_df))) {
                next
            }
            metadata_found_anywhere <- TRUE
            grp <- group_vector(anno_df, voi)
            hit <- !base::is.na(grp) & grp %in% condition_candidates
            if (!base::any(hit)) {
                next
            }
            values_i <- base::c(
                values_i,
                clean_chr(anno_df[[metadata_column]][hit])
            )
        }

        values_i <- base::unique(values_i[!base::is.na(values_i)])
        if (base::length(values_i) == 1) {
            out[[i]] <- values_i[[1]]
        } else if (base::length(values_i) > 1) {
            stop(
                "`column_gap_by = \"",
                metadata_column,
                "\"` maps heatmap column `",
                cols[[i]], "` to multiple metadata values: ",
                base::paste(values_i, collapse = ", "),
                ". Use a metadata column that is constant within each ",
                "heatmap column.",
                call. = FALSE
            )
        }
    }

    if (!isTRUE(metadata_found_anywhere)) {
        stop(
            "`column_gap_by = \"", metadata_column,
            "\"` was not found in any annotation table.",
            call. = FALSE
        )
    }
    if (base::any(base::is.na(out))) {
        missing_cols <- cols[base::is.na(out)]
        stop(
            "`column_gap_by = \"", metadata_column,
            "\"` could not be resolved for heatmap column(s): ",
            base::paste(missing_cols, collapse = ", "),
            ".",
            call. = FALSE
        )
    }

    out
}

.hc_heatmap_column_gap_spec <- function(
    hcobject,
    cols,
    cluster_columns = FALSE,
    gap_mm = 0.6,
    enabled = FALSE,
    metadata_column = NULL
) {
    on.exit(base::rm(hcobject), add = TRUE)
    cols <- base::as.character(cols)
    metadata_column <- if (base::is.null(metadata_column)) {
        NULL
    } else if (base::length(metadata_column) == 0) {
        NULL
    } else {
        base::trimws(base::as.character(metadata_column[[1]]))
    }
    if (!base::is.null(metadata_column) &&
        (base::is.na(metadata_column) || !base::nzchar(metadata_column))) {
        metadata_column <- NULL
    }
    metadata_split_requested <- !base::is.null(metadata_column)
    empty_out <- list(
        column_split = NULL,
        column_gap = NULL,
        total_gap_mm = 0,
        source = NULL,
        slice_count = 1L,
        slice_titles = NULL
    )
    if (!isTRUE(enabled) && !isTRUE(metadata_split_requested)) {
        return(empty_out)
    }
    if (base::length(cols) <= 1 || isTRUE(cluster_columns)) {
        return(empty_out)
    }
    if (base::length(cols) <= 3 && !isTRUE(metadata_split_requested)) {
        return(empty_out)
    }

    add_candidate <- function(
        store,
        keys,
        source,
        priority,
        show_titles = FALSE,
        allow_singleton_runs = FALSE
    ) {
        keys <- base::as.character(keys)
        if (base::length(keys) != base::length(cols)) {
            return(store)
        }
        keys[base::is.na(keys) | !base::nzchar(keys)] <- NA_character_
        if (base::any(base::is.na(keys))) {
            return(store)
        }
        runs <- base::rle(keys)
        if (base::length(runs$lengths) <= 1) {
            return(store)
        }
        if (base::all(runs$lengths == 1) && !isTRUE(allow_singleton_runs)) {
            return(store)
        }
        if (base::length(base::unique(keys)) <= 1) {
            return(store)
        }

        store[[base::length(store) + 1]] <- list(
            keys = keys,
            source = source,
            priority = as.integer(priority[[1]]),
            max_run = base::max(runs$lengths),
            mean_run = base::mean(runs$lengths),
            covered_cols = base::sum(runs$lengths[runs$lengths > 1]),
            n_runs = base::length(runs$lengths),
            show_titles = isTRUE(show_titles)
        )
        store
    }

    candidates <- list()
    if (isTRUE(metadata_split_requested)) {
        metadata_keys <- .hc_heatmap_column_metadata_values(
            hcobject = hcobject,
            cols = cols,
            metadata_column = metadata_column
        )
        candidates <- add_candidate(
            candidates,
            metadata_keys,
            base::paste0("metadata:", metadata_column),
            0L,
            show_titles = TRUE,
            allow_singleton_runs = TRUE
        )
    } else {
        meta <- .hc_gfc_column_display_metadata(hcobject, cols)
        parsed_layer_suffix <- .hc_parse_heatmap_col_layer_suffix(
            hcobject,
            cols
        )

        if (!base::is.null(parsed_layer_suffix)) {
            candidates <- add_candidate(
                candidates,
                parsed_layer_suffix$prefix,
                "prefix_before_layer",
                1L
            )
            candidates <- add_candidate(
                candidates,
                parsed_layer_suffix$layer_name,
                "layer_suffix",
                4L,
                show_titles = TRUE
            )
        }
        if (base::is.data.frame(meta) &&
            base::nrow(meta) == base::length(cols)) {
            candidates <- add_candidate(
                candidates,
                meta$raw_condition,
                "raw_condition",
                2L
            )
            candidates <- add_candidate(
                candidates,
                meta$layer_name,
                "layer_name",
                3L,
                show_titles = TRUE
            )
        }
        generic_prefix <- ifelse(
            base::grepl("_", cols),
            base::sub("_[^_]+$", "", cols),
            NA_character_
        )
        candidates <- add_candidate(
            candidates,
            generic_prefix,
            "prefix_before_last_underscore",
            5L
        )
    }

    if (base::length(candidates) == 0) {
        return(empty_out)
    }

    ordering <- base::order(
        -base::vapply(candidates, `[[`, numeric(1), "max_run"),
        -base::vapply(candidates, `[[`, numeric(1), "mean_run"),
        -base::vapply(candidates, `[[`, numeric(1), "covered_cols"),
        base::vapply(candidates, `[[`, integer(1), "n_runs"),
        base::vapply(candidates, `[[`, integer(1), "priority")
    )
    best <- candidates[[ordering[[1]]]]
    runs <- base::rle(best$keys)
    slice_count <- base::length(runs$lengths)
    if (slice_count <= 1) {
        return(empty_out)
    }

    slice_titles <- base::as.character(runs$values)
    slice_titles[base::is.na(slice_titles) | !base::nzchar(slice_titles)] <- base::paste0("Part ", base::seq_len(slice_count))
    if (isTRUE(best$show_titles)) {
        split_values <- base::make.unique(slice_titles, sep = " ")
        split_ids <- base::inverse.rle(list(
            values = split_values,
            lengths = runs$lengths
        ))
        split_ids <- base::factor(split_ids, levels = split_values)
    } else {
        slice_titles[] <- ""
        split_ids <- base::inverse.rle(list(
            values = base::seq_len(slice_count),
            lengths = runs$lengths
        ))
        split_ids <- base::factor(
            split_ids,
            levels = base::seq_len(slice_count)
        )
    }
    gap_mm_use <- as.numeric(gap_mm[[1]])
    if (!base::is.finite(gap_mm_use) || gap_mm_use <= 0) {
        gap_mm_use <- 0.6
    }
    gap_mm_use <- base::min(1.2, base::max(0.35, gap_mm_use))

    list(
        column_split = split_ids,
        column_gap = grid::unit(base::rep(gap_mm_use, slice_count - 1L), "mm"),
        total_gap_mm = (slice_count - 1L) * gap_mm_use,
        source = best$source,
        slice_count = as.integer(slice_count),
        slice_titles = slice_titles
    )
}

.hc_heatmap_add_column_gap_args <- function(
    hm_args,
    column_gap_spec,
    title_gp = NULL
) {
    if (base::is.null(hm_args) || !base::is.list(hm_args)) {
        return(hm_args)
    }
    if (base::is.null(column_gap_spec) ||
        base::is.null(column_gap_spec$column_split) ||
        base::is.null(column_gap_spec$column_gap) ||
        base::length(column_gap_spec$column_split) == 0) {
        return(hm_args)
    }

    hm_args$column_split <- column_gap_spec$column_split
    hm_args$column_gap <- column_gap_spec$column_gap
    hm_args$cluster_column_slices <- FALSE
    hm_args$column_title <- column_gap_spec$slice_titles
    if (!base::is.null(title_gp) &&
        !base::is.null(column_gap_spec$slice_titles) &&
        base::any(
            base::nzchar(base::as.character(column_gap_spec$slice_titles))
        )) {
        hm_args$column_title_gp <- title_gp
    }
    hm_args
}

.hc_heatmap_ggplot_column_layout <- function(
    cols,
    column_gap_spec = NULL,
    default_cell_mm = 5
) {
    cols <- base::as.character(cols)
    n_cols <- base::length(cols)
    if (n_cols == 0) {
        return(list(
            x = base::numeric(0),
            limits = c(0.5, 0.5),
            slice_df = base::data.frame(
                title = base::character(0),
                x = base::numeric(0),
                stringsAsFactors = FALSE
            )
        ))
    }

    has_gap <- !base::is.null(column_gap_spec) &&
        !base::is.null(column_gap_spec$column_split) &&
        base::length(column_gap_spec$column_split) == n_cols
    if (!isTRUE(has_gap)) {
        x <- base::seq_len(n_cols)
        return(list(
            x = x,
            limits = c(0.5, n_cols + 0.5),
            slice_df = base::data.frame(
                title = base::character(0),
                x = base::numeric(0),
                stringsAsFactors = FALSE
            )
        ))
    }

    split_chr <- base::as.character(column_gap_spec$column_split)
    runs <- base::rle(split_chr)
    if (base::length(runs$lengths) <= 1) {
        x <- base::seq_len(n_cols)
        return(list(
            x = x,
            limits = c(0.5, n_cols + 0.5),
            slice_df = base::data.frame(
                title = base::character(0),
                x = base::numeric(0),
                stringsAsFactors = FALSE
            )
        ))
    }

    default_cell_mm <- .hc_first_numeric_value(default_cell_mm[[1]])
    if (!base::is.finite(default_cell_mm) || default_cell_mm <= 0) {
        default_cell_mm <- 5
    }
    total_gap_mm <- .hc_first_numeric_value(column_gap_spec$total_gap_mm[[1]])
    gap_mm_each <- if (base::is.finite(
        total_gap_mm
    ) && (base::length(runs$lengths) > 1)) {
        total_gap_mm / (base::length(runs$lengths) - 1L)
    } else {
        0.6
    }
    gap_units <- base::max(0.08, base::min(0.24, gap_mm_each / default_cell_mm))

    x <- base::numeric(n_cols)
    slice_centers <- base::numeric(base::length(runs$lengths))
    idx_start <- 1L
    cursor <- 1
    for (i in base::seq_along(runs$lengths)) {
        len_i <- runs$lengths[[i]]
        idx_end <- idx_start + len_i - 1L
        pos_i <- cursor + base::seq.int(0, len_i - 1L)
        x[idx_start:idx_end] <- pos_i
        slice_centers[[i]] <- base::mean(pos_i)
        cursor <- base::max(pos_i) + 1 + if (i < base::length(
            runs$lengths
        )) {
            gap_units
        } else {
            0
        }
        idx_start <- idx_end + 1L
    }

    slice_titles <- column_gap_spec$slice_titles
    if (base::is.null(slice_titles) ||
        base::length(slice_titles) != base::length(runs$lengths)) {
        slice_titles <- base::as.character(runs$values)
    } else {
        slice_titles <- base::as.character(slice_titles)
    }
    keep_titles <- !base::is.na(slice_titles) & base::nzchar(slice_titles)

    list(
        x = x,
        limits = c(base::min(x) - 0.5, base::max(x) + 0.5),
        slice_df = base::data.frame(
            title = slice_titles[keep_titles],
            x = slice_centers[keep_titles],
            stringsAsFactors = FALSE
        )
    )
}

#' Internal Function Used In cluster_calculation()
#' @noRd
gfc_mean_clustergene <- function(rownum, cluster_df, gfc_dat) {
    d1 <- cluster_df[rownum, , drop = FALSE]
    gene_names <- d1["gene_n"] %>%
        stringi::stri_split_regex(pattern = ",") %>%
        base::unlist()

    gfc_means <- .hc_gfc_colmeans_for_genes(gfc_dat, genes = gene_names)

    d1$conditions <- base::paste0(base::names(gfc_means), collapse = "#")
    d1$grp_means <- base::paste0(base::round(gfc_means, 3), collapse = ",")
    return(d1)
}
