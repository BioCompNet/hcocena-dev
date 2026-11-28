#' Adapted Version Of plot_cluster_heatmap()
#'
#' Subroutine to regroup_cluster_heatmap().
#' @noRd
replot_cluster_heatmap <- function(
    col_order = NULL,
    row_order = NULL,
    cluster_columns = FALSE,
    cluster_rows = TRUE,
    k = 0,
    return_HM = TRUE,
    cat_as_bp = NULL,
    file_name = "module_heatmap.pdf",
    GFCs,
    group,
    data, hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    # set user specific enrichments if they exist:
    if ("enriched_per_cluster" %in% base::names(hcobject[["satellite_outputs"]])) {
        if (!base::is.null(hcobject[["satellite_outputs"]][["enriched_per_cluster"]])) {
            user_enrichment_1 <- hcobject[["satellite_outputs"]][["enriched_per_cluster"]][["categories_per_cluster"]]
        }
    } else {
        user_enrichment_1 <- NULL
    }

    if ("enriched_per_cluster2" %in% base::names(hcobject[["satellite_outputs"]])) {
        if (!base::is.null(hcobject[["satellite_outputs"]][["enriched_per_cluster2"]])) {
            user_enrichment_2 <- hcobject[["satellite_outputs"]][["enriched_per_cluster2"]][["categories_per_cluster"]]
        }
    } else {
        user_enrichment_2 <- NULL
    }

    column_anno_categorical <- NULL

    column_anno_numerical <- NULL

    if (base::is.null(cat_as_bp)) {
        if (!base::is.null(column_anno_categorical)) {
            cat_as_bp <- base::rep(FALSE, base::length(column_anno_categorical))
        }
    }

    base::gc()

    # filter for included clusters (non-white)
    c_df <- dplyr::filter(
        hcobject[["integrated_output"]][["cluster_calc"]][["cluster_information"]],
        cluster_included == "yes"
    )
    mat_heatmap <- NULL


    if (!base::is.null(row_order)) {
        for (c in row_order) {
            # get genes from the original cluster
            genes <- c_df[c_df$color == c, ] %>%
                dplyr::pull(., "gene_n") %>%
                base::strsplit(., split = ",") %>%
                base::unlist(.)

            # GFCs of new data set, where genes are found in original cluster
            c_GFCs <- dplyr::filter(GFCs, Gene %in% genes)
            c_GFC_means <- base::apply(
                c_GFCs[, base::seq_len(base::ncol(c_GFCs) - 1L)],
                2,
                base::mean
            )

            mat_heatmap <- base::rbind(mat_heatmap, c_GFC_means)
        }
        base::rownames(mat_heatmap) <- row_order
    } else {
        for (c in base::unique(c_df$color)) {
            # get genes from the original cluster
            genes <- c_df[c_df$color == c, ] %>%
                dplyr::pull(., "gene_n") %>%
                base::strsplit(., split = ",") %>%
                base::unlist(.)


            # GFCs of new data set, where genes are found in original cluster
            c_GFCs <- dplyr::filter(GFCs, Gene %in% genes)

            if (base::is.vector(c_GFCs)) {
                c_GFC_means <- cGFCs
            } else {
                c_GFC_means <- base::apply(c_GFCs[, base::seq_len(
                    base::ncol(c_GFCs) - 1L
                )] %>%
                    base::as.data.frame(), 2, base::mean)
            }


            mat_heatmap <- base::rbind(mat_heatmap, c_GFC_means)
        }
        base::rownames(mat_heatmap) <- c_df$color
    }


    base::colnames(mat_heatmap) <- base::colnames(GFCs)[base::seq_len(
        base::ncol(GFCs) - 1L
    )]

    existing_heatmap_col_order <- .hc_heatmap_cache_info(
        hcobject[["integrated_output"]][["cluster_calc"]]
    )$col_order
    if (!isTRUE(cluster_columns)) {
        selected_col_order <- .hc_select_heatmap_col_order(
            available_cols = base::colnames(mat_heatmap),
            plot_order = col_order,
            main_order = existing_heatmap_col_order,
            fallback_order = base::colnames(mat_heatmap),
            context = "regrouped cluster heatmap"
        )
        if (base::length(selected_col_order) > 0) {
            mat_heatmap <- .hc_subset_matrix_cols_with_duplicates(
                mat_heatmap,
                selected_col_order
            ) %>% base::as.matrix()
        }
    }
    column_labels_display <- .hc_gfc_display_col_labels(
        hcobject,
        base::colnames(mat_heatmap)
    )
    column_gap_spec <- .hc_heatmap_column_gap_spec(
        hcobject = hcobject,
        cols = base::colnames(mat_heatmap),
        cluster_columns = cluster_columns,
        gap_mm = 0.6
    )

    enrich_mat1 <- list()
    enrich_count1 <- list()
    enrich_mat2 <- list()
    enrich_count2 <- list()

    if (!base::is.null(row_order)) {
        if (!base::is.null(user_enrichment_1)) {
            for (x in row_order) {
                enrich_mat1[[x]] <- dplyr::filter(
                    user_enrichment_1,
                    cluster == x
                ) %>%
                    dplyr::pull(., count)
                enrich_count1[[x]] <- dplyr::filter(
                    user_enrichment_1,
                    cluster == x
                ) %>%
                    dplyr::pull(., hits) %>%
                    dplyr::first(.)
            }
        }
        if (!base::is.null(user_enrichment_2)) {
            for (x in row_order) {
                enrich_mat2[[x]] <- dplyr::filter(
                    user_enrichment_2,
                    cluster == x
                ) %>%
                    dplyr::pull(., count)
                enrich_count2[[x]] <- dplyr::filter(
                    user_enrichment_2,
                    cluster == x
                ) %>%
                    dplyr::pull(., hits) %>%
                    dplyr::first(.)
            }
        }
    } else {
        for (x in base::unique(user_enrichment_1$cluster)) {
            enrich_mat1[[x]] <- dplyr::filter(
                user_enrichment_1,
                cluster == x
            ) %>%
                dplyr::pull(., count)
            enrich_count1[[x]] <- dplyr::filter(
                user_enrichment_1,
                cluster == x
            ) %>%
                dplyr::pull(., hits) %>%
                dplyr::first(.)
        }
        for (x in base::unique(user_enrichment_2$cluster)) {
            enrich_mat2[[x]] <- dplyr::filter(
                user_enrichment_2,
                cluster == x
            ) %>%
                dplyr::pull(., count)
            enrich_count2[[x]] <- dplyr::filter(
                user_enrichment_2,
                cluster == x
            ) %>%
                dplyr::pull(., hits) %>%
                dplyr::first(.)
        }
    }

    if (!base::length(enrich_mat1) == 0) {
        enrich_mat1 <- base::matrix(
            base::unlist(enrich_mat1),
            nrow = base::length(enrich_mat1),
            byrow = TRUE
        )
        enrich_count1 <- base::unlist(enrich_count1)
    }
    if (base::all(enrich_mat1 == 0) == TRUE) {
        enrich_mat1 <- list()
    }

    if (!base::length(enrich_mat2) == 0) {
        enrich_mat2 <- base::matrix(
            base::unlist(enrich_mat2),
            nrow = base::length(enrich_mat2),
            byrow = TRUE
        )
        enrich_count2 <- base::unlist(enrich_count2)
    }
    if (base::all(enrich_mat2 == 0) == TRUE) {
        enrich_mat2 <- list()
    }

    if (!base::is.null(row_order)) {
        cluster_colors <- base::factor(row_order)
        base::names(cluster_colors) <- row_order
        c_df <- c_df[base::match(row_order, c_df$color), ]
    } else {
        cluster_colors <- base::factor(c_df$color)
        base::names(cluster_colors) <- c_df$color
        row_order <- base::unique(c_df$color)
    }


    if (base::length(enrich_mat1) == 0 & base::length(enrich_mat2) == 0) {
        ha <- ComplexHeatmap::HeatmapAnnotation(
            modules = ComplexHeatmap::anno_simple(row_order,
                col = cluster_colors,
                simple_anno_size = grid::unit(0.5, "cm"), gp = grid::gpar(
                    col = "black"
                )
            ),
            genes = ComplexHeatmap::anno_barplot(
                c_df$gene_no,
                width = grid::unit(2.5, "cm")
            ),
            gene_nums = ComplexHeatmap::anno_text(
                c_df$gene_no,
                width = grid::unit(1.5, "cm"),
                gp = grid::gpar(fontsize = 10)
            ),
            which = "row",
            width = grid::unit(4.5, "cm"),
            annotation_name_side = "top",
            gap = grid::unit(2, "mm"),
            annotation_name_rot = 0,
            annotation_name_gp = grid::gpar(fontsize = 8)
        )

        lgd_list <- list()
    } else if (base::length(enrich_mat1) > 0 & base::length(enrich_mat2) == 0) {
        ha <- ComplexHeatmap::HeatmapAnnotation(
            modules = ComplexHeatmap::anno_simple(row_order,
                col = cluster_colors,
                simple_anno_size = grid::unit(0.5, "cm"), gp = grid::gpar(
                    col = "black"
                )
            ),
            genes = ComplexHeatmap::anno_barplot(
                c_df$gene_no,
                width = grid::unit(2.5, "cm")
            ),
            enriched_count = ComplexHeatmap::anno_text(
                base::paste0(enrich_count1, "/", c_df$gene_no),
                width = grid::unit(1.5, "cm")
            ),
            enriched = ComplexHeatmap::anno_barplot(enrich_mat1,
                width = grid::unit(3, "cm"),
                gp = grid::gpar(
                    fill = RColorBrewer::brewer.pal(n = 12, name = "Paired"),
                    col = RColorBrewer::brewer.pal(n = 12, name = "Paired")
                )
            ),
            which = "row",
            width = grid::unit(9, "cm"),
            annotation_name_side = "top",
            gap = grid::unit(2, "mm"),
            annotation_name_rot = 0,
            annotation_name_gp = grid::gpar(fontsize = 8)
        )

        lgd_list <- list(
            ComplexHeatmap::Legend(
                labels = base::unique(
                    user_enrichment_1$cell_type
                ), title = "enriched",
                legend_gp = grid::gpar(
                    col = RColorBrewer::brewer.pal(n = 12, name = "Paired")
                ),
                type = "points", pch = 15
            )
        )
    } else if (base::length(enrich_mat1) == 0 & base::length(enrich_mat2) > 0) {
        ha <- ComplexHeatmap::HeatmapAnnotation(
            modules = ComplexHeatmap::anno_simple(row_order,
                col = cluster_colors,
                simple_anno_size = grid::unit(0.5, "cm"), gp = grid::gpar(
                    col = "black"
                )
            ),
            genes = ComplexHeatmap::anno_barplot(
                c_df$gene_no,
                width = grid::unit(1.5, "cm")
            ),
            enriched_count = ComplexHeatmap::anno_text(
                base::paste0(
                    enrich_count2,
                    "/",
                    c_df$gene_no
                ),
                width = grid::unit(1.5, "cm"),
                gp = grid::gpar(fontsize = 8)
            ),
            enriched = ComplexHeatmap::anno_barplot(enrich_mat2,
                width = grid::unit(5, "cm"),
                gp = grid::gpar(
                    fill = ggsci::pal_d3(
                        palette = "category20"
                    )(base::ncol(enrich_mat2)),
                    col = ggsci::pal_d3(
                        palette = "category20"
                    )(base::ncol(enrich_mat2))
                )
            ),
            which = "row",
            width = grid::unit(9, "cm"),
            annotation_name_side = "top",
            gap = grid::unit(2, "mm"),
            annotation_name_rot = 0,
            annotation_name_gp = grid::gpar(fontsize = 8)
        )

        lgd_list <- list(
            ComplexHeatmap::Legend(
                labels = base::unique(
                    user_enrichment_2$cell_type
                ), title = "enriched",
                legend_gp = grid::gpar(
                    col = ggsci::pal_d3(palette = "category20")(20)
                ),
                type = "points", pch = 15
            )
        )
    } else {
        ha <- ComplexHeatmap::HeatmapAnnotation(
            modules = ComplexHeatmap::anno_simple(row_order,
                col = cluster_colors,
                simple_anno_size = grid::unit(0.25, "cm"), gp = grid::gpar(
                    col = "black"
                )
            ),
            genes = ComplexHeatmap::anno_barplot(
                c_df$gene_no,
                width = grid::unit(0.75, "cm")
            ),
            enriched_count_1 = ComplexHeatmap::anno_text(
                base::paste0(
                    enrich_count1,
                    "/",
                    c_df$gene_no
                ),
                width = grid::unit(0.75, "cm"),
                gp = grid::gpar(fontsize = 8)
            ),
            enriched_1 = ComplexHeatmap::anno_barplot(enrich_mat1,
                width = grid::unit(2, "cm"),
                gp = grid::gpar(
                    fill = RColorBrewer::brewer.pal(n = 12, name = "Paired")[base::seq_len(base::ncol(enrich_mat1))],
                    col = RColorBrewer::brewer.pal(n = 12, name = "Paired")[base::seq_len(base::ncol(enrich_mat1))]
                ),
                baseline = 0
            ),
            enriched_count_2 = ComplexHeatmap::anno_text(
                base::paste0(
                    enrich_count2,
                    "/",
                    c_df$gene_no
                ),
                width = grid::unit(0.75, "cm"),
                gp = grid::gpar(fontsize = 8)
            ),
            enriched_2 = ComplexHeatmap::anno_barplot(enrich_mat2,
                width = grid::unit(2, "cm"),
                gp = grid::gpar(
                    fill = ggsci::pal_d3(palette = "category20")(20)[base::seq_len(base::ncol(enrich_mat2))],
                    col = ggsci::pal_d3(palette = "category20")(20)[base::seq_len(base::ncol(enrich_mat2))]
                ),
                baseline = 0
            ),
            which = "row",
            width = grid::unit(12, "cm"),
            annotation_name_side = "top",
            gap = grid::unit(2, "mm"),
            annotation_name_rot = 0,
            annotation_name_gp = grid::gpar(fontsize = 8)
        )

        lgd_list <- list(
            ComplexHeatmap::Legend(
                labels = base::unique(
                    user_enrichment_1$cell_type
                ), title = "enriched_1",
                legend_gp = grid::gpar(
                    col = ggsci::pal_d3(palette = "category20")(20)[base::seq_len(base::ncol(enrich_mat1))]
                ),
                type = "points", pch = 15
            ),
            ComplexHeatmap::Legend(
                labels = base::unique(
                    user_enrichment_2$cell_type
                ), title = "enriched_2",
                legend_gp = grid::gpar(
                    col = ggsci::pal_d3(palette = "category20")(20)[base::seq_len(base::ncol(enrich_mat2))]
                ),
                type = "points", pch = 15
            )
        )
    }


    anno_list <- NULL


    if (!base::length(column_anno_categorical) == 0) {
        for (a in base::seq_along(column_anno_categorical)) {
            tmp_colour <- grDevices::colorRampPalette(ggsci::pal_d3("category20")(20))(base::ncol(column_anno_categorical[[a]]))
            if (cat_as_bp[a] == TRUE) {
                column_anno_categorical[[a]][base::is.na(
                    column_anno_categorical[[a]]
                )] <- 0
                if (base::is.null(anno_list)) {
                    anno_list <- ComplexHeatmap::HeatmapAnnotation(
                        col_anno = ComplexHeatmap::anno_barplot(column_anno_categorical[[a]] %>% base::as.matrix(),
                            width = grid::unit(2, "cm"),
                            gp = grid::gpar(
                                fill = tmp_colour,
                                col = tmp_colour
                            )
                        ),
                        which = "column",
                        height = grid::unit(1, "cm"),
                        annotation_name_side = "right",
                        gap = grid::unit(2, "mm"),
                        annotation_name_rot = 0,
                        annotation_name_gp = grid::gpar(fontsize = 8),
                        annotation_label = base::names(
                            column_anno_categorical
                        )[a]
                    )
                } else {
                    anno_list <- ComplexHeatmap::add_heatmap(anno_list,
                        ComplexHeatmap::HeatmapAnnotation(
                            col_anno = ComplexHeatmap::anno_barplot(column_anno_categorical[[a]] %>% base::as.matrix(),
                                width = grid::unit(2, "cm"),
                                gp = grid::gpar(
                                    fill = tmp_colour,
                                    col = tmp_colour
                                )
                            ),
                            which = "column",
                            height = grid::unit(1, "cm"),
                            annotation_name_side = "right",
                            gap = grid::unit(2, "mm"),
                            annotation_name_rot = 0,
                            annotation_name_gp = grid::gpar(fontsize = 8),
                            annotation_label = base::names(
                                column_anno_categorical
                            )[a]
                        ),
                        direction = "vertical"
                    )
                }
            } else {
                if (base::is.null(anno_list)) {
                    anno_list <- ComplexHeatmap::HeatmapAnnotation(
                        col_anno = ComplexHeatmap::anno_lines(column_anno_categorical[[a]] %>% base::as.matrix(),
                            width = grid::unit(2, "cm"),
                            gp = grid::gpar(col = tmp_colour),
                            add_points = TRUE,
                            pt_gp = grid::gpar(col = tmp_colour), pch = 16
                        ),
                        which = "column",
                        height = grid::unit(1, "cm"),
                        annotation_name_side = "right",
                        gap = grid::unit(2, "mm"),
                        annotation_name_rot = 0,
                        annotation_name_gp = grid::gpar(fontsize = 8),
                        annotation_label = base::names(
                            column_anno_categorical
                        )[a]
                    )
                } else {
                    anno_list <- ComplexHeatmap::add_heatmap(anno_list,
                        ComplexHeatmap::HeatmapAnnotation(
                            col_anno = ComplexHeatmap::anno_lines(column_anno_categorical[[a]] %>% base::as.matrix(),
                                width = grid::unit(2, "cm"),
                                gp = grid::gpar(col = tmp_colour),
                                add_points = TRUE,
                                pt_gp = grid::gpar(col = tmp_colour), pch = 16
                            ),
                            which = "column",
                            height = grid::unit(1, "cm"),
                            annotation_name_side = "right",
                            gap = grid::unit(2, "mm"),
                            annotation_name_rot = 0,
                            annotation_name_gp = grid::gpar(fontsize = 8),
                            annotation_label = base::names(
                                column_anno_categorical
                            )[a]
                        ),
                        direction = "vertical"
                    )
                }
            }


            lgd_list <- c(lgd_list, list(ComplexHeatmap::Legend(
                labels = colnames(
                    column_anno_categorical[[a]] %>% as.matrix()
                ), title = names(column_anno_categorical)[a],
                legend_gp = grid::gpar(col = tmp_colour),
                type = "points", pch = 15
            )))
        }
    }


    if (!base::length(column_anno_numerical) == 0) {
        for (a in base::seq_along(column_anno_numerical)) {
            tmp_col_anno_2 <- column_anno_numerical[[a]]
            tmp_col_anno_2 <- tmp_col_anno_2[base::colnames(mat_heatmap)]
            if (base::is.null(anno_list)) {
                anno_list <- ComplexHeatmap::HeatmapAnnotation(
                    cont_anno = ComplexHeatmap::anno_boxplot(
                        tmp_col_anno_2,
                        height = grid::unit(1, "cm")
                    ),
                    which = "column",
                    annotation_name_side = "right",
                    gap = grid::unit(2, "mm"),
                    annotation_name_rot = 0,
                    annotation_name_gp = grid::gpar(fontsize = 8),
                    annotation_label = base::names(
                        column_anno_numerical
                    )[a], show_legend = FALSE
                )
            } else {
                anno_list <- ComplexHeatmap::add_heatmap(anno_list,
                    ComplexHeatmap::HeatmapAnnotation(
                        cont_anno = ComplexHeatmap::anno_boxplot(
                            tmp_col_anno_2,
                            height = grid::unit(1, "cm")
                        ),
                        which = "column",
                        annotation_name_side = "right",
                        gap = grid::unit(2, "mm"),
                        annotation_name_rot = 0,
                        annotation_name_gp = grid::gpar(fontsize = 8),
                        annotation_label = base::names(
                            column_anno_numerical
                        )[a], show_legend = FALSE
                    ),
                    direction = "vertical"
                )
            }
        }
    }


    all_conditions <- .hc_gfc_display_count_labels(
        hcobject,
        base::colnames(mat_heatmap)
    )

    if (base::is.null(anno_list)) {
        anno_list <- ComplexHeatmap::columnAnnotation(
            groups = ComplexHeatmap::anno_text(all_conditions)
        )
    } else {
        anno_list <- ComplexHeatmap::add_heatmap(
            anno_list,
            ComplexHeatmap::columnAnnotation(
                groups = ComplexHeatmap::anno_text(all_conditions)
            ),
            direction = "vertical"
        )
    }


    # }


    gfc_scale_limits <- .hc_as_numeric_safely(
        hcobject[["integrated_output"]][["cluster_calc"]][["gfc_scale_limits"]]
    )
    if (base::length(gfc_scale_limits) == 1 &&
        base::is.finite(gfc_scale_limits) &&
        gfc_scale_limits > 0) {
        gfc_scale_limits <- c(
            -base::abs(gfc_scale_limits),
            base::abs(gfc_scale_limits)
        )
    }
    if (base::length(gfc_scale_limits) != 2 ||
        any(!base::is.finite(gfc_scale_limits))) {
        fallback_lim <- .hc_first_numeric_value(
            hcobject[["global_settings"]][["range_GFC"]]
        )
        if (!base::is.finite(fallback_lim) || fallback_lim <= 0) {
            fallback_lim <- 2
        }
        gfc_scale_limits <- c(-base::abs(fallback_lim), base::abs(fallback_lim))
    } else {
        gfc_scale_limits <- base::sort(gfc_scale_limits)
        if (gfc_scale_limits[1] == gfc_scale_limits[2]) {
            lim_abs <- base::abs(gfc_scale_limits[1])
            if (!base::is.finite(lim_abs) || lim_abs <= 0) {
                lim_abs <- 2
            }
            gfc_scale_limits <- c(-lim_abs, lim_abs)
        }
    }
    gfc_scale_breaks <- pretty(gfc_scale_limits, n = 5)
    gfc_scale_breaks <- gfc_scale_breaks[
        gfc_scale_breaks >= gfc_scale_limits[1] - .Machine$double.eps^0.5 &
            gfc_scale_breaks <= gfc_scale_limits[2] + .Machine$double.eps^0.5
    ]
    if (!any(base::abs(gfc_scale_breaks) < .Machine$double.eps^0.5)) {
        gfc_scale_breaks <- base::sort(
            base::unique(base::c(gfc_scale_breaks, 0))
        )
    }
    if (base::length(gfc_scale_breaks) < 3) {
        gfc_scale_breaks <- base::seq(
            gfc_scale_limits[1],
            gfc_scale_limits[2],
            length.out = 5
        )
    }
    gfc_scale_labels <- base::formatC(
        gfc_scale_breaks,
        format = "fg",
        digits = 3
    )
    gfc_scale_labels <- base::trimws(gfc_scale_labels)
    gfc_label_width <- base::max(base::nchar(gfc_scale_labels), na.rm = TRUE)
    gfc_scale_labels <- base::format(
        gfc_scale_labels,
        width = gfc_label_width,
        justify = "right"
    )
    gfc_palette <- grDevices::colorRampPalette(.hc_default_gfc_colors())(51)
    gfc_col_fun <- circlize::colorRamp2(
        seq(
            gfc_scale_limits[1],
            gfc_scale_limits[2],
            length.out = base::length(gfc_palette)
        ),
        gfc_palette
    )

    hm_args <- list(
        matrix = mat_heatmap,
        right_annotation = ha,
        col = gfc_col_fun,
        clustering_distance_rows = "euclidean",
        clustering_distance_columns = "euclidean",
        clustering_method_rows = "complete",
        clustering_method_columns = "complete",
        cluster_columns = cluster_columns,
        cluster_rows = cluster_rows,
        column_names_rot = 90,
        column_labels = column_labels_display,
        column_names_centered = FALSE,
        row_names_gp = grid::gpar(fontsize = 8),
        column_names_gp = grid::gpar(fontsize = 8),
        rect_gp = grid::gpar(col = "black"),
        heatmap_legend_param = list(
            title = "",
            at = gfc_scale_breaks,
            labels = gfc_scale_labels,
            title_gp = grid::gpar(fontsize = 7.6, fontface = "bold"),
            labels_gp = grid::gpar(fontsize = 6.6),
            legend_height = grid::unit(3, "cm")
        ),
        column_km = k
    )
    if (!base::is.null(column_gap_spec$column_split) &&
        !base::is.null(column_gap_spec$column_gap) &&
        (!base::is.numeric(k) || base::length(k) == 0 || base::all(k <= 0))) {
        hm_args$column_split <- column_gap_spec$column_split
        hm_args$column_gap <- column_gap_spec$column_gap
        hm_args$cluster_column_slices <- FALSE
        hm_args$column_title <- column_gap_spec$slice_titles
    }
    hm <- do.call(ComplexHeatmap::Heatmap, hm_args)

    if (base::is.null(anno_list)) {
        anno_list <- hm
    } else {
        anno_list <- ComplexHeatmap::add_heatmap(
            hm,
            anno_list,
            direction = c("vertical")
        )
    }

    export_draw_fun <- function() {
        ComplexHeatmap::draw(
            object = anno_list,
            annotation_legend_list = lgd_list,
            merge_legends = TRUE,
            padding = grid::unit(c(2, 2, 2, 30), "mm")
        )
    }
    .hc_export_single_page_plot(
        file = paste0(
            hcobject[["working_directory"]][["dir_output"]],
            hcobject[["global_settings"]][["save_folder"]],
            "/",
            file_name
        ),
        width = 50,
        height = 30,
        pointsize = 11,
        res = 300,
        pdf_dpi = 300,
        draw_fun = export_draw_fun
    )

    hm_w_lgd <- export_draw_fun()

    .hc_display_object(hm_w_lgd)
    if (return_HM) {
        return(hm_w_lgd)
    }
}
