#' Internal Realization Of run_expression_analysis_2()
#'
#' Iterates over all datasets to perform the actions described in
#' run_expression_analysis_2().
#' @param x An integer giving the number of the dataset currently processed.
#' @param grouping_v A string giving a column name present in all annotation
#'   files, if this variable shall be used for grouping the samles isntead of
#'   the variable of interest. Default is NULL.
#' @param plot_HM A Boolean. Whether or not to plot the heatmap (for networks
#'   with many genes this may be very demanding for your computer if you are
#'   running the analysis locally). Default is TRUE.
#' @param method The method used for clustering the heatmap in the pheatmap
#'   function. Default is "complete".
#' @param additional_anno A list, with one slot per data set. A slot contains a
#'   vector of column names from that data set's annotation file that you wish
#'   to annotate with.
#'  If for some of the data sets you don't wish any further annotation, you can
#'  set the corresponding list slot to NULL. Default is NULL.
#' @param cols A named list of color vectors. The list names need to match the
#'   chosen annotation column names. Default is NULL which uses implemented
#'   colors.
#' @noRd
run_expression_analysis_2_body <- function(
    x,
    grouping_v,
    plot_HM,
    method,
    additional_anno,
    title,
    cols,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    message(
        "...Currently processed dataset: ",
        hcobject[["layers_names"]][x],
        "..."
    )

    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c(
            "layer_specific_outputs",
            base::paste0("set", x),
            "part2",
            "heatmap_out"
        ),
        heatmap_network_genes(
            x = x,
            plot_HM = plot_HM,
            method = method,
            additional_anno = additional_anno,
            title = title,
            cols = cols, hcobject = hcobject
        )
    )


    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c(
            "layer_specific_outputs",
            base::paste0("set", x),
            "part2",
            "GFC_all_genes"
        ),
        GFC_calculation(
            info_dataset = hcobject[["data"]][[base::paste0(
                "set",
                x,
                "_anno"
            )]],
            grouping_v = grouping_v,
            x = x, hcobject = hcobject
        )
    )
    .hc_legacy_out(hcobject, NULL)
}

#' Plot Heatmap Of Network Genes
#'
#' Plots a heatmap of the genes present in the network, thus those genes left
#' after filtering for the minimum correlation and removing too smal graph
#' components.
#' @param x An integer giving the number of the dataset currently processed.
#' @param plot_HM A Boolean. Whether or not to plot the heatmap.
#' @param method The method used for clustering in the pheatmap function.
#' @param additional_anno A vector of strings giving other columns from the
#'   annotation to be annotated in the heatmap in addition to the variable of
#'   interest.
#' @param cols A named list of color vectors. The list names need to match the
#'   chosen annotation column names. Default is NULL which uses implemented
#'   colors.
#' @noRd
heatmap_network_genes <- function(
    x,
    plot_HM,
    method,
    additional_anno,
    title,
    cols,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    # extract annotation data for current data layer:
    info_dataset <- hcobject[["data"]][[base::paste0("set", x, "_anno")]]

    message("...creating heatmap of network genes...")

    # collect function output:
    output <- list()

    # conditions to annotate in the heatmap:
    all_conditions <- base::unique(
        base::c(additional_anno, hcobject[["global_settings"]][["voi"]])
    )
    all_conditions <- all_conditions[!base::is.null(all_conditions)]

    # extract data exceeding set cutoff:
    filt_cutoff_data <- hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["corr_calc_out"]][["correlation_df_filt"]] %>%
        dplyr::filter(., rval >= hcobject[["cutoff_vec"]][x])

    # build network based on filtered data:
    filt_cutoff_graph <- igraph::graph_from_data_frame(
        filt_cutoff_data,
        directed = FALSE
    )

    # remove too small components:
    graph_components <- igraph::components(filt_cutoff_graph)

    # remove nodes from too small components from the network:
    gene_to_comp <- base::data.frame(
        gene = base::names(graph_components[["membership"]]),
        component = graph_components[["membership"]]
    )
    comps_to_keep <- base::which(
        graph_components[["csize"]] >= hcobject[["global_settings"]][["min_nodes_number_for_network"]]
    )
    nodes_to_remove <- dplyr::filter(
        gene_to_comp,
        !component %in% comps_to_keep
    ) %>% dplyr::pull(., "gene")
    filt_cutoff_graph <- igraph::delete_vertices(
        filt_cutoff_graph,
        nodes_to_remove
    )

    # remove edges from removed nodes from the cutoff data:
    filt_cutoff_data <- dplyr::filter(
        filt_cutoff_data,
        V1 %in% igraph::V(
            filt_cutoff_graph
        )$name & V2 %in% igraph::V(filt_cutoff_graph)$name
    )

    filt_cutoff_counts <- hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["ds"]][base::row.names(hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["ds"]]) %in%
        base::names(igraph::V(filt_cutoff_graph)), ]
    corresp_info <- info_dataset[base::rownames(base::t(hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["topvar"]])) %in% base::rownames(info_dataset), ]

    output[["filt_cutoff_graph"]] <- filt_cutoff_graph
    output[["filt_cutoff_data"]] <- filt_cutoff_data


    message(
        "...After using the optimal cutoff of ",
        hcobject[["cutoff_vec"]][x],
        " the number of edges = ",
        base::nrow(filt_cutoff_data),
        " and the number of nodes = ",
        base::nrow(filt_cutoff_counts),
        "..."
    )

    col_list <- list()
    if (base::is.null(cols)) {
        for (i in all_conditions) {
            tmp_col <- ggsci::pal_nejm(alpha = 1)(8)
            # if there are more groups than colours, expand palette:
            if (base::length(base::unique(hcobject[["data"]][[paste0("set", x, "_anno")]][, i])) > base::length(tmp_col)) {
                tmp_col <- grDevices::colorRampPalette(tmp_col)(base::length(
                    base::unique(
                        hcobject[["data"]][[base::paste0(
                            "set",
                            x,
                            "_anno"
                        )]][, i]
                    )
                ))
            } else {
                tmp_col <- tmp_col[base::seq_len(
                    base::length(
                        base::unique(
                            hcobject[["data"]][[base::paste0(
                                "set",
                                x,
                                "_anno"
                            )]][, i]
                        )
                    )
                )]
            }
            base::names(tmp_col) <- base::unique(
                hcobject[["data"]][[base::paste0("set", x, "_anno")]][, i]
            )
            col_list[[i]] <- tmp_col
        }
    } else {
        col_list <- cols
    }

    # Large matrices are rasterized explicitly to avoid the default
    # magick-based temp-file roundtrip, which can fail on some Windows setups.
    hm_use_raster <- base::nrow(filt_cutoff_counts) > 2000
    hm_raster_device <- if (isTRUE(
        base::capabilities("cairo")
    )) {
        "CairoPNG"
    } else {
        "png"
    }

    # filter annotation for pheatmap:
    anno_df <- dplyr::select(
        hcobject[["data"]][[base::paste0("set", x, "_anno")]],
        tidyselect::all_of(all_conditions)
    )

    heatmap_filtered_counts <- ComplexHeatmap::pheatmap(
        mat = base::as.matrix(filt_cutoff_counts),
        color = .hc_default_gfc_colors(),
        scale = "row",
        cluster_rows = TRUE,
        cluster_cols = TRUE,
        annotation_colors = col_list,
        annotation_col = anno_df,
        fontsize = 8,
        show_rownames = FALSE,
        show_colnames = TRUE,
        main = title,
        annotation_names_col = TRUE,
        clustering_distance_cols = "euclidean",
        clustering_method = method,
        use_raster = hm_use_raster,
        raster_by_magick = FALSE,
        raster_device = hm_raster_device,
        heatmap_legend_param = list(title = "scaled expr.")
    )
    # the heatmap is stored in the object; keep no function frame in it
    heatmap_filtered_counts <- .hc_heatmap_release_env(heatmap_filtered_counts)

    if (plot_HM) {
        ComplexHeatmap::plot.Heatmap(heatmap_filtered_counts)
    }

    output[["heatmap"]] <- heatmap_filtered_counts

    heatmap_export_file <- base::paste0(
        hcobject[["working_directory"]][["dir_output"]],
        hcobject[["global_settings"]][["save_folder"]],
        "/",
        "Heatmap_topvar_genes_",
        title,
        ".pdf"
    )
    output[["files"]] <- .hc_export_single_page_plot(
        file = heatmap_export_file,
        width = 7,
        height = 10,
        draw_fun = function() {
            ComplexHeatmap::plot.Heatmap(heatmap_filtered_counts)
        }
    )

    return(output)
}

#' Truncated Fold Changes
#'
#' Function calculates fold changes between given columns and a reference and
#' truncates them if the FCs exceed the set maximum GFC range.
#' @param grp A vector of column names for which the fold changes shall be
#'   calculated.
#' @param group_means Name of the column containing the reference level from
#'   which the FC shall be calculated.
#' @param trans_norm The dataframe containing the data.
#' @noRd
gfc_calc <- function(grp, trans_norm, group_means, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    df1 <- trans_norm[, grp]
    df2 <- .hc_foldchange(df1, group_means) %>%
        base::ifelse(
            . > hcobject[["global_settings"]][["range_GFC"]],
            hcobject[["global_settings"]][["range_GFC"]],
            .
        ) %>%
        base::ifelse(
            . < (-hcobject[["global_settings"]][["range_GFC"]]),
            -hcobject[["global_settings"]][["range_GFC"]],
            .
        ) %>%
        base::as.data.frame()
    base::colnames(df2) <- base::paste0("", grp)
    return(df2)
}

#' Calculate Group Fold Changes
#'
#' Function that computes fold changes for the define sample groups either with
#' reference to a control group or to the mean of all groups.
#' @param info_dataset The annotation dataframe for the dataset that contains
#'   the group labels.
#' @param grouping_v A string giving a column name present in all annotation
#'   files, if this variable shall be used for grouping the samples instead of
#'   the variable of interest.
#' @param x An integer giving the number of the currently processed dataset.
#' @noRd
GFC_calculation <- function(info_dataset, grouping_v, x, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    message("...calculate Group-Fold-Changes...")

    if (!base::is.null(grouping_v)) {
        info_dataset[["grpvar"]] <- info_dataset[, base::c(grouping_v)]
        message(
            "User-defined variable ",
            grouping_v,
            " will be used for grouping the data."
        )
    } else if (base::intersect(hcobject[["global_settings"]][["voi"]], base::colnames(info_dataset)) %>% base::length() > 0) {
        message(
            "...Variable: '", hcobject[["global_settings"]][["voi"]],
            "' will be used as grouping variables..."
        )

        info_dataset[["grpvar"]] <- purrr::pmap(
            info_dataset[base::intersect(
                hcobject[["global_settings"]][["voi"]],
                base::colnames(info_dataset)
            )],
            paste,
            sep = "-"
        ) %>% base::unlist()
    } else {
        message(
            "...The first column in the metadata will be used as the ",
            "grouping variable",
            "since the voi_id is not present in the metadata..."
        )

        info_dataset[["grpvar"]] <- info_dataset[, 1]
    }

    # Normalize grouping labels and remove missing/NA-like entries to avoid
    # creating artificial "[NA]" groups in downstream heatmaps.
    info_dataset[["grpvar"]] <- base::trimws(
        base::as.character(info_dataset[["grpvar"]])
    )
    info_dataset[["grpvar"]][info_dataset[["grpvar"]] %in% c(
        "",
        "NA",
        "<NA>",
        "[NA]",
        "[<NA>]"
    )] <- NA_character_

    missing_grp <- base::is.na(
        info_dataset[["grpvar"]]
    ) | !base::nzchar(info_dataset[["grpvar"]])
    if (base::any(missing_grp)) {
        warning(
            "Dropping ", base::sum(missing_grp),
            " sample(s) with missing grouping labels before GFC calculation.",
            call. = FALSE
        )
        info_dataset <- info_dataset[!missing_grp, , drop = FALSE]
    }
    if (base::nrow(info_dataset) == 0) {
        stop(
            "No samples with valid grouping labels available for GFC ",
            "calculation."
        )
    }


    if (hcobject[["global_settings"]][["control"]] == "none") {
        message("...GFC calculation with foldchange from mean...")

        # GFC calculation with fold-change from mean
        norm_data_anno <- base::merge(
            base::t(
                hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["topvar"]]
            ),
            base::subset(info_dataset, select = base::c("grpvar")),
            by = "row.names",
            all.x = TRUE
        )

        norm_data_anno <- norm_data_anno[, -1]

        norm_data_anno <- norm_data_anno[, base::c(
            base::ncol(norm_data_anno),
            base::seq_len(base::ncol(norm_data_anno) - 1L)
        )]

        trans_norm <- stats::setNames(
            base::data.frame(base::t(norm_data_anno[, -1])),
            norm_data_anno[, 1]
        )

        if (hcobject[["global_settings"]][["data_in_log"]] == TRUE) {
            trans_norm <- .hc_antilog_impl(trans_norm, 2)
        }


        trans_norm <- base::t(
            base::apply(
                trans_norm,
                1,
                function(i) {
                    base::tapply(
                        i,
                        base::colnames(trans_norm),
                        base::mean
                    )
                }
            )
        )
        trans_norm <- base::cbind(trans_norm, base::rowMeans(trans_norm))

        base::colnames(trans_norm)[base::ncol(trans_norm)] <- "group_mean"
        grplist <- base::colnames(trans_norm)[-(base::ncol(trans_norm))]


        GFC_all_genes <- base::do.call(
            "cbind",
            base::lapply(
                grplist,
                gfc_calc,
                trans_norm = trans_norm,
                group_means = trans_norm[, "group_mean"],
                hcobject = hcobject
            )
        )
        GFC_all_genes <- base::round(GFC_all_genes, 3)
        GFC_all_genes$Gene <- base::rownames(GFC_all_genes)


        return(GFC_all_genes)
    } else {
        message("...GFC calculation with foldchange from control...")
        # GFC calculation with foldchange from control
        norm_data_anno <- base::merge(
            base::t(
                hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["topvar"]]
            ),
            base::subset(info_dataset, select = base::c("grpvar")),
            by = "row.names",
            all.x = TRUE
        )


        # contains a column called Row.names (1st col)
        norm_data_anno <- norm_data_anno[, -1]

        norm_data_anno <- norm_data_anno[, base::c(
            base::ncol(norm_data_anno),
            base::seq_len(base::ncol(norm_data_anno) - 1L)
        )]


        trans_norm <- stats::setNames(
            base::data.frame(base::t(norm_data_anno[, -1])),
            norm_data_anno[, 1]
        )

        if (hcobject[["global_settings"]][["data_in_log"]] == TRUE) {
            trans_norm[trans_norm == 0] <- 1
            trans_norm <- .hc_antilog_impl(trans_norm, 2)
        }

        trans_norm <- base::t(
            base::apply(
                trans_norm,
                1,
                function(i) {
                    base::tapply(
                        i,
                        base::colnames(trans_norm),
                        base::mean
                    )
                }
            )
        )


        # Identify the control group. `control` is documented as a substring of
        # the control group's label, so keep substring matching -- but use fixed
        # = TRUE (group labels are data, not regular expressions) and fail
        # loudly when the keyword does not resolve to exactly one group.
        # Previously a typo matched nothing, `cbind()` appended no column, and
        # the rename below silently turned the last (alphabetically sorted)
        # condition into the reference, so every GFC was computed against an
        # arbitrary group with no warning.
        control_keyword <- base::as.character(
            hcobject[["global_settings"]][["control"]]
        )
        is_ctrl <- base::grepl(control_keyword, base::colnames(trans_norm),
            ignore.case = TRUE, fixed = FALSE
        )
        if (base::sum(is_ctrl) == 0) {
            stop(
                "The control keyword '",
                control_keyword,
                "' does not match any sample group. ",
                "Available groups: ", base::paste(
                    base::colnames(trans_norm),
                    collapse = ", "
                ),
                ". Set `control_keyword` to a string contained in the ",
                "control group's label, ",
                "or use \"none\" to compute group fold changes against the ",
                "mean of all groups.",
                call. = FALSE
            )
        }
        if (base::sum(is_ctrl) > 1) {
            stop(
                "The control keyword '",
                control_keyword,
                "' matches ",
                base::sum(is_ctrl),
                " sample groups (", base::paste(
                    base::colnames(trans_norm)[is_ctrl],
                    collapse = ", "
                ),
                "). It must identify exactly one control group; choose a ",
                "more specific keyword.",
                call. = FALSE
            )
        }

        ctrl_name <- base::colnames(trans_norm)[is_ctrl]
        trans_norm_no_ctrl <- trans_norm[, !is_ctrl, drop = FALSE]
        if (base::ncol(trans_norm_no_ctrl) == 0) {
            stop(
                "The only sample group ('",
                ctrl_name,
                "') was identified as the control group, ",
                "so no fold changes can be computed.",
                call. = FALSE
            )
        }

        trans_norm <- base::cbind(
            trans_norm_no_ctrl,
            trans_norm[, is_ctrl, drop = FALSE]
        )

        base::rownames(trans_norm) <- base::rownames(trans_norm_no_ctrl)
        base::colnames(trans_norm)[base::ncol(trans_norm)] <- "group_mean"
        grplist <- base::colnames(trans_norm)[-(base::ncol(trans_norm))]

        GFC_all_genes <- base::do.call(
            "cbind",
            base::lapply(
                grplist,
                gfc_calc,
                trans_norm = trans_norm,
                group_means = trans_norm[, "group_mean"],
                hcobject = hcobject
            )
        )
        GFC_all_genes <- base::round(GFC_all_genes, 3)
        base::rownames(GFC_all_genes) <- base::rownames(trans_norm)
        GFC_all_genes$Gene <- base::rownames(GFC_all_genes)
        # The control column was already excluded from `grplist`; drop it by
        # exact name rather than by substring, which used to also delete any
        # non-control condition (and potentially the "Gene" column) containing
        # the keyword.
        GFC_all_genes <- GFC_all_genes[, base::colnames(GFC_all_genes) != ctrl_name, drop = FALSE]

        return(GFC_all_genes)
    }
}

#' Get Union Of Graphs
#'
#' The function builds a multigraph from the union of all layer-specific
#' networks.
#'  Thus, also network parts that are unique to some layers will be present in
#'  the resulting integrated network, creating an integrated network that
#'  provides a wholistic, cross-dataset view on gene co-expression.
#' @noRd
get_union <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    combined_edgelist <- NULL

    for (x in base::seq_along(hcobject[["layer_specific_outputs"]])) {
        combined_edgelist <- base::rbind(
            combined_edgelist,
            hcobject[["layer_specific_outputs"]][[x]][["part2"]][["heatmap_out"]][["filt_cutoff_data"]]
        )
    }
    combined_edgelist$weight <- combined_edgelist$rval
    combined_edgelist$rval <- NULL
    combined_edgelist$pval <- NULL


    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "combined_edgelist"),
        combined_edgelist
    )
    .hc_legacy_out(hcobject, NULL)
}

#' Get Intersection With Reference Graph
#'
#' It generates a multigraph of the reference network.
#'  The vertices of the resulting network will be identical to the reference
#'  network, but the edges connecting them will be greatly impacted by the other
#'  datasets.
#' @param with Either an integer giving the number of the dataset to be used as
#'   reference (e.g., 1) or the name given to the layer.
#' @noRd
get_intersection <- function(with, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    # change to numeric representation of the dataset in case it was given as
    # the name of a dataset:
    if (with %in% hcobject[["layers_names"]]) {
        with <- match(with, hcobject[["layers_names"]])
    }

    # change to numeric representation of the dataset in case it was given as a
    # string:
    if (startsWith(with, "set")) {
        with <- base::strsplit(
            base::as.character(with),
            split = "set"
        )[[1]][2] %>% base::as.numeric()
    }

    # get edgelist of the reference network:
    combined_edgelist <- hcobject[["layer_specific_outputs"]][[with]][["part2"]][["heatmap_out"]][["filt_cutoff_data"]]

    # Edge keys need a separator that cannot occur in a gene symbol: pasting the
    # names directly made ("MT","CO1") and ("M","TCO1") collide, which produced
    # spurious intersection edges.
    .edge_key <- function(a, b) {
        base::paste0(base::as.character(a), "\r", base::as.character(b))
    }

    combined_edgelist$merged <- .edge_key(
        combined_edgelist$V1,
        combined_edgelist$V2
    )
    combined_edgelist$revmerged <- .edge_key(
        combined_edgelist$V2,
        combined_edgelist$V1
    )
    # iterate over datasets:
    for (x in base::seq_along(hcobject[["layer_specific_outputs"]])) {
        if (!x == with) {
            # get edgelist of current dataset:
            tmp <- hcobject[["layer_specific_outputs"]][[x]][["part2"]][["heatmap_out"]][["filt_cutoff_data"]]

            tmp$merged <- .edge_key(tmp$V1, tmp$V2)

            # check which edges overlap with reference network:
            tmp <- dplyr::filter(
                tmp,
                merged %in% combined_edgelist$merged | merged %in% combined_edgelist$revmerged
            )
            combined_edgelist <- base::rbind(combined_edgelist, tmp)
        }
    }
    combined_edgelist$weight <- combined_edgelist$rval
    combined_edgelist$rval <- NULL
    combined_edgelist$pval <- NULL
    combined_edgelist$merged <- NULL
    combined_edgelist$revmerged <- NULL

    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("integrated_output", "combined_edgelist"),
        combined_edgelist
    )
    .hc_legacy_out(hcobject, NULL)
}

#' Merge GFCs From Different Datasets
#'
#' Combines the GFC values per gene from the different datasets and substitutes
#' missing values.
#' @param GFC_when_missing The GFC value to enter when a gene has not been
#'   measured in a dataset, but in others. Default is the lower bound of the set
#'   GFC range.
#' @noRd
merge_GFCs <- function(
    GFC_when_missing = -hcobject[["global_settings"]][["range_GFC"]],
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    col_names_new_GFC <- NULL
    for (x in base::seq_along(hcobject[["layer_specific_outputs"]])) {
        new_col <- base::colnames(hcobject[["layer_specific_outputs"]][[x]][["part2"]][["GFC_all_genes"]])[-base::ncol(hcobject[["layer_specific_outputs"]][[x]][["part2"]][["GFC_all_genes"]])]

        col_names_new_GFC <- base::c(col_names_new_GFC, new_col)
    }
    new_GFC <- NULL
    for (y in igraph::vertex_attr(
        hcobject[["integrated_output"]][["merged_net"]]
    )$name) {
        line <- NULL


        for (z in base::seq_along(hcobject[["layer_specific_outputs"]])) {
            if (y %in% hcobject[["layer_specific_outputs"]][[z]][["part2"]][["GFC_all_genes"]][["Gene"]]) {
                GFC_tmp <- hcobject[["layer_specific_outputs"]][[z]][["part2"]][["GFC_all_genes"]]

                line <- base::c(
                    line,
                    GFC_tmp[GFC_tmp$Gene == y, base::colnames(GFC_tmp)[base::seq_len(base::ncol(GFC_tmp) - 1L)]]
                ) %>%
                    base::unlist(.)
            } else {
                line <- base::c(
                    line,
                    base::rep(
                        GFC_when_missing,
                        (base::length(
                            base::colnames(
                                hcobject[["layer_specific_outputs"]][[z]][["part2"]][["GFC_all_genes"]]
                            )
                        ) - 1)
                    )
                )
            }
        }

        line <- base::as.data.frame(line) %>% base::t()
        new_GFC <- base::rbind(new_GFC, line)
    }
    new_GFC <- base::as.data.frame(new_GFC)

    base::colnames(new_GFC) <- base::c(col_names_new_GFC)
    new_GFC$Gene <- igraph::vertex_attr(
        hcobject[["integrated_output"]][["merged_net"]]
    )$name
    rownames(new_GFC) <- new_GFC$Gene
    return(new_GFC)
}

#' Fixes Missing Slashes
#'
#' Adds slash to the end of provided directory if it is missing and gives and
#' error if the provided directory does not exist.
#' @param directory A string describing a directory path.
#' @noRd
fix_dir <- function(directory) {
    if (base::isFALSE(directory) || base::identical(directory, FALSE)) {
        return(FALSE)
    }
    if (base::length(directory) != 1) {
        stop("`directory` must be a scalar path string or FALSE.")
    }
    directory <- base::as.character(directory[[1]])
    if (base::is.na(directory) || !base::nzchar(directory)) {
        stop("`directory` must be a non-empty path string or FALSE.")
    }
    # check existance of path:
    if (!base::dir.exists(directory)) {
        stop("The directory '", directory, "' does not exist.")
    }
    # add slash if missing at the end:
    split_dir <- base::strsplit(directory, split = "")[[1]]
    if (split_dir[base::length(split_dir)] == "/") {
        return(directory)
    } else {
        return(base::paste0(directory, "/"))
    }
}
