.hc_select_enrichment_rows <- function(
    significant_rows,
    top,
    cluster_levels = NULL,
    consistent_terms = TRUE
) {
    if (base::is.null(cluster_levels) || base::length(cluster_levels) == 0) {
        cluster_levels <- base::names(significant_rows)
    }
    cluster_levels <- base::as.character(cluster_levels)

    selected_rows <- list()
    top_enr <- list()

    if (!isTRUE(consistent_terms)) {
        for (cl in cluster_levels) {
            cl_rows <- significant_rows[[cl]]
            if (base::is.null(cl_rows) || base::nrow(cl_rows) == 0) {
                next
            }
            pick_n <- base::min(top, base::nrow(cl_rows))
            tmp_selected <- cl_rows[base::seq_len(pick_n), , drop = FALSE]
            tmp_selected$rank <- base::seq_len(base::nrow(tmp_selected))
            selected_rows[[cl]] <- tmp_selected
            top_enr[[cl]] <- base::as.character(tmp_selected$Description)
        }
        return(list(
            selected_rows = selected_rows,
            top_enr = top_enr
        ))
    }

    selected_terms <- base::character(0)
    for (cl in cluster_levels) {
        cl_rows <- significant_rows[[cl]]
        if (base::is.null(cl_rows) || base::nrow(cl_rows) == 0) {
            next
        }
        pick_n <- base::min(top, base::nrow(cl_rows))
        selected_terms <- base::c(
            selected_terms,
            base::as.character(cl_rows$Description[base::seq_len(pick_n)])
        )
    }
    selected_terms <- base::unique(selected_terms)

    if (base::length(selected_terms) == 0) {
        return(list(
            selected_rows = selected_rows,
            top_enr = top_enr
        ))
    }

    for (cl in cluster_levels) {
        cl_rows <- significant_rows[[cl]]
        if (base::is.null(cl_rows) || base::nrow(cl_rows) == 0) {
            next
        }
        tmp_selected <- cl_rows[
            base::as.character(cl_rows$Description) %in% selected_terms, ,
            drop = FALSE
        ]
        if (base::nrow(tmp_selected) == 0) {
            next
        }
        selected_rows[[cl]] <- tmp_selected
        top_enr[[cl]] <- base::as.character(tmp_selected$Description)
    }

    list(
        selected_rows = selected_rows,
        top_enr = top_enr
    )
}

#' Functional enrichment analysis
#'
#' Returns a cluster-wise Gene Ontology Database enrichment.
#' @param gene_sets A vector. The names of databases enrichment should be
#'   performed for. Choose one or multiple of "Go", "Kegg", "Hallmark", and/or
#'   "Reactome".
#'  Available databases depend on supplement files previously set
#'  Default is "Hallmark".
#' @param custom_gmt_files Optional custom GMT file(s) to include directly in
#'  enrichment. Accepts a character vector or named list of file paths.
#'  Unnamed entries are auto-labeled (`CustomEnrichment1`, ...). Paths can be
#'  absolute/relative or file names inside `dir_reference_files`.
#' @param top Integer. The number of most strongly enriched terms to return per
#'   cluster. Default is 5.
#' @param clusters Either "all" (default) or a vector of clusters as strings.
#'   Defines for which clusters to perform the enrichment.
#' @param padj Method to use for multiple testing correction. Can be one of
#'   "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none".
#'   Default is "BH" (Benjamini-Hochberg).
#'  The reported `qvalue` column holds the p-values adjusted with this method,
#'  and `qval` is applied to it. (Up to and including 0.99.7 the `qvalue` column
#'  carried `clusterProfiler`'s Storey q-value, which is computed independently
#'  of `padj`, so this argument did not affect which terms were called
#'  significant. Result tables from earlier versions can therefore differ.)
#' @param qval Upper threshold for the adjusted p-value. Default is 0.05.
#' @param consistent_terms Logical. If `TRUE` (default), use the union of the
#'  top `top` enriched terms across the selected modules for each database and
#'  also show those terms in other modules whenever they are significantly
#'  enriched there. If `FALSE`, show the top enriched terms per module
#'  separately.
#' @param heatmap_side Position of the hCoCena heatmap in the combined output.
#'  Choose one of "left" (default) or "right".
#' @param heatmap_cluster_rows A Boolean whether or not to cluster rows in the
#'   hCoCena heatmap.
#' @param cluster_columns A Boolean whether or not to cluster columns in the
#'   hCoCena heatmap.
#' @param heatmap_cluster_columns Legacy alias for `cluster_columns`.
#' @param heatmap_show_row_dend A Boolean whether to show the row dendrogram
#'   when `heatmap_cluster_rows = TRUE`.
#' @param heatmap_show_column_dend A Boolean whether to show the column
#'   dendrogram when `cluster_columns = TRUE`.
#' @param col_order Optional character vector overriding the hCoCena
#'   heatmap column order for this enrichment plot only. If `NULL` (default),
#'   the column order from the main module heatmap is reused when available.
#' @param heatmap_col_order Legacy alias for `col_order`.
#' @param heatmap_order Optional character vector specifying module order in the
#'   hCoCena heatmap.
#'  Entries can be module colors (e.g. "turquoise") or module labels from the
#'  main heatmap
#'  (e.g. "M1", "M2", ...). Modules not listed are appended afterwards.
#' @param heatmap_module_label_mode Controls labels inside module color boxes of
#'   the hCoCena heatmap.
#'  One of "same" or "none". "same" reuses the prefix from
#'  `hc_plot_cluster_heatmap()`
#'  and reindexes modules consecutively (M1, M2, ...) after final module
#'  ordering.
#' @param heatmap_show_gene_counts A Boolean whether or not to show gene counts
#'   per module
#'  in the right annotation of the hCoCena heatmap. Default is FALSE.
#' @param enrichment_vertical_line_mode Controls vertical helper lines in the
#'   enrichment panel.
#'  One of "to_term" (default, current behavior), "full" (full-height lines), or
#'  "none".
#' @param enrichment_row_height_scale Numeric scaling factor for
#'   module/enrichment row height
#'  in the combined plot. Values < 1 make rows slimmer; values > 1 make rows
#'  taller.
#'  Default is 0.9.
#' @param enrichment_column_spacing_scale Numeric scaling factor for spacing
#'   between
#'  enrichment terms (x direction). Values < 1 reduce spacing and make the
#'  enrichment
#'  panel narrower; values > 1 increase spacing. Default is 1.
#' @param enrichment_line_width_scale Numeric scaling factor for line widths in
#'   the
#'  enrichment panel (module guide lines and vertical helper lines). Values < 1
#'  make
#'  lines thinner; values > 1 make lines thicker. Default is 1.
#' @param heatmap_column_label_fontsize Optional numeric font size for hCoCena
#'  heatmap column labels in enrichment plots. If NULL (default), uses automatic
#'  sizing.
#' @param heatmap_module_label_fontsize Optional numeric font size for module
#'   labels
#'  inside module color boxes (`M1`, `M2`, ...). If NULL (default), uses
#'  automatic sizing.
#' @param legend_fontsize Optional numeric base font size for enrichment-related
#'   legends
#'  (GFC legend and enrichment significance legend). If NULL (default), uses
#'  automatic sizing.
#' @param enrichment_label_fontsize Optional numeric font size for enrichment
#'   term labels.
#'  If NULL (default), uses automatic sizing.
#' @param enrichment_db_header_fontsize Optional numeric font size for database
#'  headers in combined all-DB enrichment plots (e.g. "Go", "Kegg", "Hallmark").
#'  If NULL (default), uses automatic sizing.
#' @param enrichment_label_wrap Logical. If TRUE, wraps enrichment term labels
#'   using
#'  `enrichment_label_wrap_width`. Default is FALSE.
#' @param enrichment_label_wrap_width Integer wrap width used when
#'  `enrichment_label_wrap = TRUE`. Default is 30.
#' @param gfc_colors Optional character vector of colors for the hCoCena heatmap
#'  GFC scale. If NULL, uses the hCoCena default GFC palette
#'  (RdBu-based with darker extremes).
#' @param gfc_scale_limits Optional numeric vector controlling the
#'   module-heatmap
#'  color scale limits used in enrichment plots. Provide one positive number
#'  (`x` -> `c(-x, x)`) or two numbers (`c(min, max)`). If NULL, uses stored
#'  limits from the latest main module heatmap when available, otherwise
#'  falls back to `c(-range_GFC, range_GFC)`.
#' @param pdf_width Optional numeric width (inches) for enrichment PDFs.
#'  If NULL (default), width is auto-estimated from content.
#' @param pdf_height Optional numeric height (inches) for enrichment PDFs.
#'  If NULL (default), height is auto-estimated from content.
#' @param pdf_pointsize Numeric base pointsize used for PDF devices.
#'  Default is 11.
#' @param overall_plot_scale Numeric scaling factor for the entire combined
#'   output
#'  (hCoCena heatmap + enrichment panel + title/labels/legend). Values > 1
#'  enlarge
#'  the full plot, values < 1 make it smaller. Default is 1.
#' @param store_panel_objects One of `"auto"` (default), `"always"`, or
#'   `"never"`.
#'  Controls whether heavy heatmap/panel objects are stored inside `hc` for
#'  later
#'  redraw with `hc_plot_enrichment_panels()`. `"auto"` stores them only for a
#'  single selected database; multi-database runs keep only tables to save
#'  memory.
#' @noRd

.hc_functional_enrichment_driver <- function(
    gene_sets = "Hallmark",
    custom_gmt_files = NULL,
    top = 5,
    clusters = c("all"),
    padj = "BH",
    qval = 0.05,
    universe = c(
        "all_genes",
        "network"
    ),
    consistent_terms = TRUE,
    heatmap_side = "left",
    heatmap_cluster_rows = FALSE,
    cluster_columns = FALSE,
    heatmap_cluster_columns = NULL,
    heatmap_show_row_dend = FALSE,
    heatmap_show_column_dend = FALSE,
    col_order = NULL,
    heatmap_col_order = NULL,
    heatmap_order = NULL,
    heatmap_module_label_mode = "same",
    heatmap_show_gene_counts = FALSE,
    enrichment_vertical_line_mode = "to_term",
    enrichment_row_height_scale = 0.9,
    enrichment_column_spacing_scale = 1,
    enrichment_line_width_scale = 1,
    heatmap_column_label_fontsize = NULL,
    heatmap_module_label_fontsize = NULL,
    legend_fontsize = NULL,
    enrichment_label_fontsize = NULL,
    enrichment_db_header_fontsize = NULL,
    enrichment_label_wrap = FALSE,
    enrichment_label_wrap_width = 30,
    gfc_colors = NULL,
    gfc_scale_limits = NULL,
    pdf_width = NULL,
    pdf_height = NULL,
    pdf_pointsize = 11,
    overall_plot_scale = 1,
    store_panel_objects = c("auto", "always", "never"), hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    gfc_colors_was_missing <- missing(gfc_colors)

    part <- .hc_fe_check_gene_sets(
        hcobject,
        custom_gmt_files,
        gene_sets,
        store_panel_objects
    )
    supplementary_data <- part$supplementary_data
    gene_sets <- part$gene_sets
    store_panel_objects <- part$store_panel_objects
    part <- NULL

    heatmap_side <- base::match.arg(heatmap_side, choices = c("left", "right"))
    heatmap_module_label_mode <- base::match.arg(
        heatmap_module_label_mode,
        choices = c("same", "none")
    )
    enrichment_vertical_line_mode <- base::match.arg(
        enrichment_vertical_line_mode,
        choices = c("to_term", "full", "none")
    )
    if (!base::is.logical(heatmap_cluster_rows) ||
        base::length(heatmap_cluster_rows) != 1) {
        stop("`heatmap_cluster_rows` must be TRUE or FALSE.")
    }
    cluster_columns <- .hc_resolve_cluster_columns_alias(
        cluster_columns = cluster_columns,
        heatmap_cluster_columns = heatmap_cluster_columns,
        cluster_columns_missing = missing(cluster_columns),
        heatmap_cluster_columns_missing = missing(heatmap_cluster_columns),
        context = ".hc_functional_enrichment_driver()"
    )
    if (!base::is.logical(cluster_columns) ||
        base::length(cluster_columns) != 1) {
        stop("`cluster_columns` must be TRUE or FALSE.")
    }
    if (!base::is.logical(heatmap_show_row_dend) ||
        base::length(heatmap_show_row_dend) != 1) {
        stop("`heatmap_show_row_dend` must be TRUE or FALSE.")
    }
    if (!base::is.logical(heatmap_show_column_dend) ||
        base::length(heatmap_show_column_dend) != 1) {
        stop("`heatmap_show_column_dend` must be TRUE or FALSE.")
    }
    col_order <- .hc_resolve_col_order_alias(
        col_order = col_order,
        heatmap_col_order = heatmap_col_order,
        col_order_missing = missing(col_order),
        heatmap_col_order_missing = missing(heatmap_col_order),
        context = ".hc_functional_enrichment_driver()"
    )
    part <- .hc_fe_check_display_args(
        heatmap_show_gene_counts,
        top,
        consistent_terms,
        enrichment_row_height_scale,
        enrichment_column_spacing_scale,
        enrichment_line_width_scale,
        overall_plot_scale,
        heatmap_order,
        gfc_colors,
        pdf_width,
        pdf_height,
        pdf_pointsize,
        heatmap_column_label_fontsize,
        heatmap_module_label_fontsize,
        legend_fontsize,
        enrichment_label_fontsize,
        enrichment_db_header_fontsize,
        enrichment_label_wrap,
        enrichment_label_wrap_width
    )
    top <- part$top
    overall_plot_scale <- part$overall_plot_scale
    gfc_colors <- part$gfc_colors
    enrichment_label_wrap_width <- part$enrichment_label_wrap_width
    part <- NULL

    resolve_gfc_scale_limits <- function(input_limits) {
        lims <- .hc_fe_normalize_scale_limits(input_limits)
        if (!base::is.null(lims)) {
            return(lims)
        }
        stored <- tryCatch(
            .hc_fe_normalize_scale_limits(
                hcobject[["integrated_output"]][["cluster_calc"]][["gfc_scale_limits"]]
            ),
            error = function(e) NULL
        )
        if (!base::is.null(stored)) {
            return(stored)
        }
        fallback_lim <- .hc_first_numeric_value(
            hcobject[["global_settings"]][["range_GFC"]]
        )
        if (!base::is.finite(fallback_lim) || fallback_lim <= 0) {
            fallback_lim <- 2
        }
        c(-base::abs(fallback_lim), base::abs(fallback_lim))
    }

    gfc_scale_limits <- resolve_gfc_scale_limits(gfc_scale_limits)
    gfc_scale_ticks <- .hc_fe_compute_scale_ticks(gfc_scale_limits)
    pdf_width_input <- pdf_width
    pdf_height_input <- pdf_height

    # Publication-oriented typography presets
    font_title <- 16 * overall_plot_scale
    font_axis <- 10 * overall_plot_scale
    db_header_fontsize <- if (base::is.null(enrichment_db_header_fontsize)) {
        font_axis
    } else {
        base::as.numeric(enrichment_db_header_fontsize)
    }
    font_annotation <- 11 * overall_plot_scale
    font_module <- 8.2 * overall_plot_scale
    # Keep enrichment panels closer to the visual footprint of the main heatmap.
    enrichment_panel_compact_scale <- 0.82

    compute_term_label_fontsize <- function(max_chars, base_font = font_axis) {
        if (!base::is.finite(max_chars) || max_chars <= 0) {
            return(base_font)
        }
        adaptive <- 280 / max_chars
        base::max(7.0, base::min(base_font, adaptive))
    }

    maybe_wrap_labels <- function(labels) {
        labels <- base::as.character(labels)
        if (!isTRUE(enrichment_label_wrap) || base::length(labels) == 0) {
            return(labels)
        }
        base::vapply(labels, function(lbl) {
            if (base::is.na(lbl) || lbl == "") {
                return(lbl)
            }
            wrapped <- base::strwrap(
                lbl,
                width = enrichment_label_wrap_width,
                simplify = FALSE
            )
            if (base::length(wrapped) == 0) {
                return(lbl)
            }
            base::paste(wrapped[[1]], collapse = "\n")
        }, FUN.VALUE = base::character(1))
    }

    cluster_info <- hcobject[["integrated_output"]][["cluster_calc"]][["cluster_information"]]

    # Background gene set the hypergeometric test is taken against.
    #
    #   "all_genes" - every gene measured in any layer. Answers "is this module
    #     enriched relative to the transcriptome?", but the modules can only
    #     ever
    #     contain network genes, so any bias already present in the top-variance
    #     selection and the correlation cutoff is attributed to the module.
    #
    #   "network" - only the genes that made it into the integrated network,
    #   i.e.
    #     the genes that could have landed in a module. Answers "is this module
    #     enriched relative to the other modules?" and removes that shared bias.
    #     Fewer, usually more specific terms.
    universe_mode <- base::match.arg(universe)
    universe <- if (base::identical(universe_mode, "network")) {
        base::unique(base::unlist(base::strsplit(
            base::as.character(cluster_info$gene_n),
            split = ","
        )))
    } else {
        base::unique(base::unlist(base::lapply(
            base::seq_along(hcobject[["layers"]]),
            function(x) {
                base::rownames(
                    hcobject[["data"]][[base::paste0("set", x, "_counts")]]
                )
            }
        )))
    }
    universe <- universe[!base::is.na(universe) & base::nzchar(universe)]
    if (base::length(universe) == 0) {
        stop("The `", universe_mode, "` universe is empty.")
    }

    all_clusters <- base::unique(cluster_info$color)
    all_clusters <- all_clusters[all_clusters != "white"]

    if (clusters[1] == "all") {
        clusters <- all_clusters
    }
    clusters <- base::as.character(clusters)
    missing_clusters <- base::setdiff(clusters, all_clusters)
    if (base::length(missing_clusters) > 0) {
        warning(
            "Ignoring unknown cluster(s): ",
            base::paste(missing_clusters, collapse = ", ")
        )
        clusters <- clusters[clusters %in% all_clusters]
    }
    if (base::length(clusters) == 0) {
        stop("No valid clusters available for enrichment.")
    }
    if (base::is.null(hcobject[["satellite_outputs"]][["enrichments"]]) ||
        !base::is.list(hcobject[["satellite_outputs"]][["enrichments"]])) {
        hcobject <- .hc_set_hcobject_slot(
            hcobject,
            c("satellite_outputs", "enrichments"),
            list()
        )
    } else {
        hcobject <- .hc_set_hcobject_slot(
            hcobject,
            c("satellite_outputs", "enrichments"),
            as.list(hcobject[["satellite_outputs"]][["enrichments"]])
        )
    }

    # Build a robust hCoCena heatmap matrix (rows = modules, columns =
    # conditions).
    part <- .hc_fe_module_heatmap(
        hcobject,
        all_clusters,
        cluster_info,
        col_order,
        gfc_colors_was_missing,
        gfc_colors,
        heatmap_order,
        heatmap_cluster_rows,
        clusters,
        heatmap_module_label_mode,
        font_module,
        heatmap_module_label_fontsize,
        enrichment_row_height_scale,
        overall_plot_scale,
        font_annotation,
        heatmap_show_gene_counts,
        cluster_columns,
        heatmap_column_label_fontsize,
        font_axis,
        gfc_scale_limits,
        gfc_scale_ticks,
        legend_fontsize,
        heatmap_show_row_dend,
        heatmap_show_column_dend
    )
    cluster_order <- part$cluster_order
    heatmap_mat <- part$heatmap_mat
    module_label_map_current <- part$module_label_map_current
    module_gene_list_tbl <- part$module_gene_list_tbl
    label_fontsize <- part$label_fontsize
    module_box_width_cm <- part$module_box_width_cm
    shared_heatmap_line_lwd <- part$shared_heatmap_line_lwd
    hc_body_w_mm <- part$hc_body_w_mm
    hc_body_h_mm <- part$hc_body_h_mm
    hc_ht <- part$hc_ht
    part <- NULL

    enrichment_summary_columns <- c(
        "database",
        "cluster",
        "module_label",
        "rank",
        "term",
        # `p_adjusted` is the value the requested `padj` method produced and
        # what the filtering uses; `q_storey` is clusterProfiler's Storey
        # q-value where it could be computed; `qvalue` is kept as an alias of
        # `p_adjusted` for compatibility. `padj_method` records which correction
        # was applied.
        "p_adjusted",
        "padj_method",
        "q_storey",
        "qvalue",
        "p.adjust",
        "pvalue",
        "GeneRatio",
        "BgRatio",
        "Count",
        "geneID"
    )
    normalize_enrichment_summary <- function(rows_list,
        database_name,
        cluster_levels) {
        if (base::length(rows_list) == 0) {
            return(.hc_fe_empty_enrichment_summary())
        }
        ordered_clusters <- cluster_levels[cluster_levels %in% base::names(
            rows_list
        )]
        if (base::length(ordered_clusters) == 0) {
            return(.hc_fe_empty_enrichment_summary())
        }
        rows_list <- rows_list[ordered_clusters]
        out <- base::do.call(base::rbind, rows_list)
        out <- out[, base::intersect(
            c(
                "cluster",
                "module_label",
                "rank",
                "Description",
                "p_adjusted",
                "padj_method",
                "q_storey",
                "qvalue",
                "p.adjust",
                "pvalue",
                "GeneRatio",
                "BgRatio",
                "Count",
                "geneID"
            ),
            base::colnames(out)
        ), drop = FALSE]
        if ("Description" %in% base::colnames(out)) {
            base::colnames(out)[base::colnames(out) == "Description"] <- "term"
        }
        out$database <- database_name
        if ("cluster" %in% base::colnames(out)) {
            out$cluster <- base::factor(out$cluster, levels = cluster_levels)
            out <- out[base::order(out$cluster, out$rank), , drop = FALSE]
            out$cluster <- base::as.character(out$cluster)
        }
        missing_cols <- base::setdiff(
            enrichment_summary_columns,
            base::colnames(out)
        )
        if (base::length(missing_cols) > 0) {
            for (mc in missing_cols) {
                out[[mc]] <- NA
            }
        }
        out <- out[, enrichment_summary_columns, drop = FALSE]
        base::rownames(out) <- NULL
        out
    }
    all_summary_all_dbs <- list()
    selected_summary_all_dbs <- list()
    significant_summary_all_dbs <- list()

    # Perform the analysis for each of the selected gene sets
    for (i in gene_sets) {
        part <- .hc_fe_one_gene_set(
            i,
            supplementary_data,
            clusters,
            cluster_info,
            padj,
            universe,
            module_label_map_current,
            qval,
            cluster_order,
            top,
            consistent_terms,
            normalize_enrichment_summary,
            all_summary_all_dbs,
            selected_summary_all_dbs,
            significant_summary_all_dbs,
            hcobject,
            .hc_fe_build_enrichment_export,
            module_gene_list_tbl,
            .hc_fe_interleaved_mixed_term_order,
            maybe_wrap_labels,
            .hc_fe_visual_max_label_chars,
            compute_term_label_fontsize,
            enrichment_label_fontsize,
            .hc_fe_estimate_rotated_label_height_cm,
            heatmap_mat,
            .hc_fe_q_to_sig_score,
            overall_plot_scale,
            label_fontsize,
            legend_fontsize,
            enrichment_column_spacing_scale,
            .hc_fe_wrap_width_factor,
            enrichment_panel_compact_scale,
            enrichment_line_width_scale,
            hc_body_h_mm,
            enrichment_vertical_line_mode,
            heatmap_side,
            hc_ht,
            shared_heatmap_line_lwd,
            font_title,
            module_box_width_cm,
            heatmap_show_gene_counts,
            hc_body_w_mm,
            .hc_fe_resolve_pdf_device_dim,
            pdf_width_input,
            pdf_height_input,
            pdf_pointsize,
            store_panel_objects,
            .hc_fe_deep_clone
        )
        all_summary_all_dbs <- part$all_summary_all_dbs
        selected_summary_all_dbs <- part$selected_summary_all_dbs
        significant_summary_all_dbs <- part$significant_summary_all_dbs
        hcobject <- part$hcobject
        row_color_by_name <- part$row_color_by_name
        part <- NULL
    }

    combined_all_summary <- .hc_fe_combine_summary_tables(all_summary_all_dbs)
    combined_selected_summary <- .hc_fe_combine_summary_tables(
        selected_summary_all_dbs
    )
    combined_significant_summary <- .hc_fe_combine_summary_tables(
        significant_summary_all_dbs
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("satellite_outputs", "enrichments", "top_all_dbs"),
        NULL
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("satellite_outputs", "enrichments", "top_all_dbs_mixed"),
        NULL
    )

    part <- .hc_fe_combined_panels(
        combined_selected_summary,
        cluster_order,
        .hc_fe_interleaved_mixed_term_order,
        heatmap_mat,
        maybe_wrap_labels,
        .hc_fe_visual_max_label_chars,
        compute_term_label_fontsize,
        enrichment_label_fontsize,
        .hc_fe_estimate_rotated_label_height_cm,
        qval,
        .hc_fe_q_to_sig_score,
        overall_plot_scale,
        label_fontsize,
        legend_fontsize,
        enrichment_column_spacing_scale,
        .hc_fe_wrap_width_factor,
        enrichment_panel_compact_scale,
        enrichment_line_width_scale,
        shared_heatmap_line_lwd,
        hc_body_h_mm,
        db_header_fontsize,
        enrichment_vertical_line_mode,
        heatmap_side,
        hc_ht,
        font_title,
        module_box_width_cm,
        heatmap_show_gene_counts,
        hc_body_w_mm,
        hcobject,
        top,
        .hc_fe_resolve_pdf_device_dim,
        pdf_width_input,
        pdf_height_input,
        pdf_pointsize,
        store_panel_objects,
        .hc_fe_deep_clone,
        module_label_map_current,
        combined_all_summary,
        combined_significant_summary,
        module_gene_list_tbl,
        row_color_by_name
    )
    row_color_by_name <- part$row_color_by_name
    hcobject <- part$hcobject
    part <- NULL
    .hc_legacy_out(hcobject, NULL)
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_normalize_scale_limits <- function(x) {
    if (base::is.null(x)) {
        return(NULL)
    }
    x <- .hc_as_numeric_safely(x)
    if (base::length(x) == 1) {
        if (!base::is.finite(x) || x <= 0) {
            stop("`gfc_scale_limits` as single value must be finite and > 0.")
        }
        return(c(-base::abs(x), base::abs(x)))
    }
    if (base::length(x) != 2 || any(!base::is.finite(x))) {
        stop(
            "`gfc_scale_limits` must be NULL, one positive number, or a ",
            "numeric vector of length 2."
        )
    }
    x <- base::sort(x)
    if (x[1] == x[2]) {
        stop("`gfc_scale_limits` must have different min/max values.")
    }
    x
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_compute_scale_ticks <- function(lims) {
    br <- pretty(lims, n = 5)
    br <- br[
        br >= lims[1] - .Machine$double.eps^0.5 &
            br <= lims[2] + .Machine$double.eps^0.5
    ]
    if (!any(base::abs(br) < .Machine$double.eps^0.5)) {
        br <- base::sort(base::unique(base::c(br, 0)))
    }
    if (base::length(br) < 3) {
        br <- base::seq(lims[1], lims[2], length.out = 5)
    }
    tick_labels <- base::formatC(br, format = "fg", digits = 3)
    tick_labels <- base::trimws(tick_labels)
    max_label_chars <- base::max(base::nchar(tick_labels), na.rm = TRUE)
    tick_labels <- base::format(
        tick_labels,
        width = max_label_chars,
        justify = "right"
    )
    list(
        breaks = br,
        labels = tick_labels
    )
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_deep_clone <- function(
    x,
    context = "functional enrichment heatmap object"
) {
    .hc_safe_deep_clone(
        x,
        context = context,
        max_bytes = 32 * 1024^2
    )
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_resolve_pdf_device_dim <- function(user_dim, auto_dim) {
    if (base::is.null(user_dim)) {
        return(auto_dim)
    }
    base::max(base::as.numeric(user_dim), auto_dim)
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_estimate_rotated_label_height_cm <- function(
    labels,
    font_size,
    min_cm = 4.8,
    max_cm = 11.2,
    extra_cm = 0.12
) {
    if (base::is.null(labels) || base::length(labels) == 0) {
        return(min_cm)
    }
    labels <- base::as.character(labels)
    labels <- labels[!base::is.na(labels) & labels != ""]
    if (base::length(labels) == 0) {
        return(min_cm)
    }
    label_width_cm <- base::vapply(labels, function(lbl) {
        grid::convertWidth(
            grid::grobWidth(
                grid::textGrob(lbl, gp = grid::gpar(fontsize = font_size))
            ),
            "cm",
            valueOnly = TRUE
        )
    }, FUN.VALUE = base::numeric(1))
    est_cm <- base::max(label_width_cm, na.rm = TRUE) + extra_cm
    base::max(min_cm, base::min(max_cm, est_cm))
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_visual_max_label_chars <- function(labels) {
    if (base::length(labels) == 0) {
        return(10)
    }
    labels <- base::as.character(labels)
    labels <- labels[!base::is.na(labels) & labels != ""]
    if (base::length(labels) == 0) {
        return(10)
    }
    base::max(
        base::vapply(
            base::strsplit(labels, "\n", fixed = TRUE),
            function(parts) {
                if (base::length(parts) == 0) {
                    return(0)
                }
                base::max(base::nchar(parts), na.rm = TRUE)
            },
            FUN.VALUE = base::numeric(1)
        ),
        na.rm = TRUE
    )
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_wrap_width_factor <- function(labels) {
    if (base::is.null(labels) || base::length(labels) == 0) {
        return(1)
    }
    labels <- base::as.character(labels)
    if (base::length(labels) == 0) {
        return(1)
    }
    has_wrapped_label <- base::any(base::grepl("\n", labels, fixed = TRUE))
    if (isTRUE(has_wrapped_label)) {
        return(2)
    }
    1
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_q_to_sig_score <- function(q) {
    if (base::is.na(q) || q <= 0) {
        return(0)
    }
    base::min(1, base::max(0, (-base::log10(q) - 1) / 4))
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_interleaved_mixed_term_order <- function(plot_df, cluster_levels) {
    if (base::is.null(plot_df) || base::nrow(plot_df) == 0) {
        return(base::character(0))
    }
    needed_cols <- c("term_with_db", "database", "cluster", "qvalue", "rank")
    if (!all(needed_cols %in% base::colnames(plot_df))) {
        return(base::unique(base::as.character(plot_df$term_with_db)))
    }

    df <- plot_df
    df$term_with_db <- base::as.character(df$term_with_db)
    df$database <- base::as.character(df$database)
    df$cluster <- base::as.character(df$cluster)
    df$qvalue <- .hc_as_numeric_safely(df$qvalue)
    df$rank <- .hc_as_numeric_safely(df$rank)

    cluster_idx_map <- stats::setNames(
        base::seq_along(cluster_levels),
        cluster_levels
    )
    df$cluster_idx <- cluster_idx_map[df$cluster]
    df$cluster_idx[base::is.na(
        df$cluster_idx
    )] <- base::length(cluster_levels) + 1

    idx_by_term <- base::split(base::seq_len(base::nrow(df)), df$term_with_db)
    term_meta_list <- base::lapply(base::names(idx_by_term), function(term_nm) {
        idx <- idx_by_term[[term_nm]]
        sub <- df[idx, , drop = FALSE]
        qv <- sub$qvalue[!base::is.na(sub$qvalue)]
        rk <- sub$rank[!base::is.na(sub$rank)]
        base::data.frame(
            term_with_db = term_nm,
            database = sub$database[1],
            first_cluster_idx = base::min(sub$cluster_idx, na.rm = TRUE),
            mean_cluster_idx = base::mean(sub$cluster_idx, na.rm = TRUE),
            hit_count = base::length(base::unique(sub$cluster)),
            best_q = if (base::length(qv) == 0) {
                Inf
            } else {
                base::min(qv)
            },
            best_rank = if (base::length(rk) == 0) {
                Inf
            } else {
                base::min(rk)
            },
            stringsAsFactors = FALSE
        )
    })
    term_meta <- base::do.call(base::rbind, term_meta_list)
    if (base::is.null(term_meta) || base::nrow(term_meta) == 0) {
        return(base::character(0))
    }
    term_meta$first_cluster_idx[!is.finite(
        term_meta$first_cluster_idx
    )] <- base::length(cluster_levels) + 1
    term_meta$mean_cluster_idx[!is.finite(
        term_meta$mean_cluster_idx
    )] <- base::length(cluster_levels) + 1
    term_meta$best_q[!is.finite(term_meta$best_q)] <- Inf
    term_meta$best_rank[!is.finite(term_meta$best_rank)] <- Inf

    db_order <- base::unique(df$database)
    cluster_buckets <- base::sort(base::unique(term_meta$first_cluster_idx))
    ordered_terms <- base::character(0)

    for (bucket_idx in cluster_buckets) {
        bucket_meta <- term_meta[term_meta$first_cluster_idx == bucket_idx, , drop = FALSE]
        if (base::nrow(bucket_meta) == 0) {
            next
        }
        db_lists <- base::lapply(db_order, function(db_nm) {
            x <- bucket_meta[bucket_meta$database == db_nm, , drop = FALSE]
            if (base::nrow(x) == 0) {
                return(base::character(0))
            }
            x <- x[base::order(
                x$best_rank,
                x$best_q,
                -x$hit_count,
                x$mean_cluster_idx,
                x$term_with_db
            ), , drop = FALSE]
            x$term_with_db
        })
        base::names(db_lists) <- db_order

        max_len <- base::max(base::lengths(db_lists))
        for (k in base::seq_len(max_len)) {
            for (db_nm in db_order) {
                cur_terms <- db_lists[[db_nm]]
                if (base::length(cur_terms) >= k) {
                    ordered_terms <- base::c(ordered_terms, cur_terms[k])
                }
            }
        }
    }

    ordered_terms <- base::unique(ordered_terms)
    missing_terms <- base::setdiff(term_meta$term_with_db, ordered_terms)
    if (base::length(missing_terms) > 0) {
        missing_meta <- term_meta[base::match(
            missing_terms,
            term_meta$term_with_db
        ), , drop = FALSE]
        missing_meta <- missing_meta[base::order(
            missing_meta$best_rank,
            missing_meta$best_q,
            -missing_meta$hit_count,
            missing_meta$mean_cluster_idx,
            missing_meta$term_with_db
        ), , drop = FALSE]
        ordered_terms <- base::c(ordered_terms, missing_meta$term_with_db)
    }
    ordered_terms
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_build_enrichment_export <- function(
    res_list,
    all_summary_tbl,
    selected_summary_tbl,
    significant_summary_tbl = NULL,
    top_n = 5L,
    module_gene_list_tbl = NULL
) {
    top_n <- .hc_first_numeric_value(.hc_as_integer_safely(top_n))
    if (!base::is.finite(top_n) || top_n < 1) {
        top_n <- 1L
    }
    selected_sheet_name <- base::paste0("top_", top_n, "_enrichments_summary")
    export_tables <- list(
        all_enrichments_summary = all_summary_tbl
    )
    export_tables[[selected_sheet_name]] <- selected_summary_tbl
    if (!base::is.null(significant_summary_tbl)) {
        export_tables <- base::c(
            export_tables,
            list(significant_enrichments_summary = significant_summary_tbl)
        )
    }
    if (!base::is.null(module_gene_list_tbl)) {
        export_tables <- base::c(
            export_tables,
            list(module_gene_list = module_gene_list_tbl)
        )
    }
    if (base::length(res_list) > 0) {
        export_tables <- base::c(export_tables, res_list)
    } else {
        export_tables <- base::c(
            export_tables,
            list(no_enrichment = base::data.frame())
        )
    }
    export_tables
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_empty_enrichment_summary <- function() {
    base::data.frame(
        database = base::character(0),
        cluster = base::character(0),
        module_label = base::character(0),
        rank = base::integer(0),
        term = base::character(0),
        p_adjusted = base::numeric(0),
        padj_method = base::character(0),
        q_storey = base::numeric(0),
        qvalue = base::numeric(0),
        p.adjust = base::numeric(0),
        pvalue = base::numeric(0),
        GeneRatio = base::character(0),
        BgRatio = base::character(0),
        Count = base::numeric(0),
        geneID = base::character(0),
        stringsAsFactors = FALSE
    )
}

#' Helper of .hc_functional_enrichment_driver()
#' @noRd
.hc_fe_combine_summary_tables <- function(summary_list) {
    combined <- .hc_fe_empty_enrichment_summary()
    if (base::length(summary_list) > 0) {
        non_empty <- base::lapply(summary_list, function(x) {
            if (base::is.null(x) || base::nrow(x) == 0) {
                return(NULL)
            }
            x
        })
        non_empty <- non_empty[!base::vapply(
            non_empty,
            base::is.null,
            FUN.VALUE = base::logical(1)
        )]
        if (base::length(non_empty) > 0) {
            combined <- base::do.call(base::rbind, non_empty)
            combined$cluster <- base::as.character(combined$cluster)
            base::rownames(combined) <- NULL
        }
    }
    combined
}


#' Check gene-set and storage arguments and read the supplementary gene sets
#' Part of .hc_functional_enrichment_driver().
#' @noRd
.hc_fe_check_gene_sets <- function(
    hcobject,
    custom_gmt_files,
    gene_sets,
    store_panel_objects
) {
    on.exit(base::rm(hcobject), add = TRUE)
    supplementary_data <- hcobject[["supplementary_data"]]
    if (base::is.null(supplementary_data) ||
        !base::is.list(supplementary_data)) {
        supplementary_data <- list()
    }

    custom_gmt_sets <- .hc_load_custom_gmt_term2gene(
        custom_gmt_files = custom_gmt_files,
        default_prefix = "CustomEnrichment",
        uppercase_genes = FALSE,
        add_database_prefix = FALSE,
        title_case_names = TRUE, hcobject = hcobject
    )
    if (base::length(custom_gmt_sets) > 0) {
        for (nm in base::names(custom_gmt_sets)) {
            supplementary_data[[nm]] <- custom_gmt_sets[[nm]][, c("term", "gene"), drop = FALSE]
        }
    }

    gene_sets <- base::as.character(gene_sets)
    gene_sets <- base::trimws(gene_sets)
    gene_sets <- gene_sets[!base::is.na(gene_sets) & gene_sets != ""]
    gene_sets <- stringr::str_to_title(gene_sets)
    if (base::length(custom_gmt_sets) > 0) {
        gene_sets <- base::unique(
            base::c(gene_sets, base::names(custom_gmt_sets))
        )
    } else {
        gene_sets <- base::unique(gene_sets)
    }
    if (base::length(gene_sets) == 0) {
        stop(
            "No gene sets selected. Provide `gene_sets` and/or ",
            "`custom_gmt_files`."
        )
    }
    available_gene_sets <- base::names(supplementary_data)
    missing_gene_sets <- base::setdiff(gene_sets, available_gene_sets)
    if (base::length(missing_gene_sets) > 0) {
        warning(
            "Skipping unknown gene set(s): ",
            base::paste(missing_gene_sets, collapse = ", ")
        )
    }
    gene_sets <- gene_sets[gene_sets %in% available_gene_sets]
    valid_gene_sets <- gene_sets[
        base::vapply(
            gene_sets,
            function(gs) {
                x <- supplementary_data[[gs]]
                base::is.data.frame(x) && all(
                    c("term", "gene") %in% base::colnames(x)
                )
            },
            FUN.VALUE = base::logical(1)
        )
    ]
    invalid_format_sets <- base::setdiff(gene_sets, valid_gene_sets)
    if (base::length(invalid_format_sets) > 0) {
        warning(
            "Skipping gene set(s) without `term`/`gene` columns: ",
            base::paste(invalid_format_sets, collapse = ", ")
        )
    }
    gene_sets <- valid_gene_sets
    if (base::length(gene_sets) == 0) {
        stop(
            "None of the selected gene sets are available. ",
            "Use `hc_set_supp_files()`/`hc_read_supplementary()` or ",
            "`custom_gmt_files`."
        )
    }
    store_panel_objects <- .hc_resolve_panel_storage_mode(
        store_panel_objects = store_panel_objects,
        n_databases = base::length(gene_sets)
    )
    list(
        supplementary_data = supplementary_data,
        gene_sets = gene_sets,
        store_panel_objects = store_panel_objects
    )
}

#' Check the display arguments of hc_functional_enrichment()
#' Part of .hc_functional_enrichment_driver().
#' @noRd
.hc_fe_check_display_args <- function(
    heatmap_show_gene_counts,
    top,
    consistent_terms,
    enrichment_row_height_scale,
    enrichment_column_spacing_scale,
    enrichment_line_width_scale,
    overall_plot_scale,
    heatmap_order,
    gfc_colors,
    pdf_width,
    pdf_height,
    pdf_pointsize,
    heatmap_column_label_fontsize,
    heatmap_module_label_fontsize,
    legend_fontsize,
    enrichment_label_fontsize,
    enrichment_db_header_fontsize,
    enrichment_label_wrap,
    enrichment_label_wrap_width
) {
    if (!base::is.logical(heatmap_show_gene_counts) ||
        base::length(heatmap_show_gene_counts) != 1) {
        stop("`heatmap_show_gene_counts` must be TRUE or FALSE.")
    }
    if (!base::is.numeric(top) ||
        base::length(top) != 1 ||
        base::is.na(top) ||
        top < 1) {
        stop("`top` must be a single numeric value >= 1.")
    }
    top <- base::as.integer(base::round(top))
    if (top < 1L) {
        top <- 1L
    }
    if (!base::is.logical(consistent_terms) ||
        base::length(consistent_terms) != 1 ||
        base::is.na(consistent_terms)) {
        stop("`consistent_terms` must be TRUE or FALSE.")
    }
    if (!base::is.numeric(enrichment_row_height_scale) ||
        base::length(enrichment_row_height_scale) != 1 ||
        base::is.na(enrichment_row_height_scale) ||
        enrichment_row_height_scale <= 0) {
        stop("`enrichment_row_height_scale` must be a positive numeric scalar.")
    }
    if (!base::is.numeric(enrichment_column_spacing_scale) ||
        base::length(enrichment_column_spacing_scale) != 1 ||
        base::is.na(enrichment_column_spacing_scale) ||
        enrichment_column_spacing_scale <= 0) {
        stop(
            "`enrichment_column_spacing_scale` must be a positive ",
            "numeric scalar."
        )
    }
    if (!base::is.numeric(enrichment_line_width_scale) ||
        base::length(enrichment_line_width_scale) != 1 ||
        base::is.na(enrichment_line_width_scale) ||
        enrichment_line_width_scale <= 0) {
        stop("`enrichment_line_width_scale` must be a positive numeric scalar.")
    }
    if (!base::is.numeric(overall_plot_scale) ||
        base::length(overall_plot_scale) != 1 ||
        base::is.na(overall_plot_scale) ||
        overall_plot_scale <= 0) {
        stop("`overall_plot_scale` must be a positive numeric scalar.")
    }
    if (!base::is.null(heatmap_order) && !base::is.character(heatmap_order)) {
        stop("`heatmap_order` must be NULL or a character vector.")
    }
    overall_plot_scale <- base::max(0.5, base::min(3, overall_plot_scale))
    if (!base::is.null(gfc_colors)) {
        if (!base::is.character(gfc_colors) || base::length(gfc_colors) < 2) {
            stop(
                "`gfc_colors` must be NULL or a character vector with at ",
                "least two colors."
            )
        }
        if (any(base::is.na(gfc_colors)) || any(gfc_colors == "")) {
            stop("`gfc_colors` must not contain NA or empty strings.")
        }
        gfc_colors <- base::as.character(gfc_colors)
    }
    if (!base::is.null(pdf_width) &&
        (!base::is.numeric(pdf_width) || base::length(pdf_width) != 1 || base::is.na(pdf_width) || pdf_width <= 0)) {
        stop("`pdf_width` must be NULL or a single positive number.")
    }
    if (!base::is.null(pdf_height) &&
        (!base::is.numeric(pdf_height) || base::length(pdf_height) != 1 || base::is.na(pdf_height) || pdf_height <= 0)) {
        stop("`pdf_height` must be NULL or a single positive number.")
    }
    if (!base::is.numeric(pdf_pointsize) ||
        base::length(pdf_pointsize) != 1 ||
        base::is.na(pdf_pointsize) ||
        pdf_pointsize <= 0) {
        stop("`pdf_pointsize` must be a single positive number.")
    }
    if (!base::is.null(heatmap_column_label_fontsize) &&
        (!base::is.numeric(heatmap_column_label_fontsize) ||
            base::length(heatmap_column_label_fontsize) != 1 ||
            base::is.na(heatmap_column_label_fontsize) ||
            heatmap_column_label_fontsize <= 0)) {
        stop(
            "`heatmap_column_label_fontsize` must be NULL or a single ",
            "positive number."
        )
    }
    if (!base::is.null(heatmap_module_label_fontsize) &&
        (!base::is.numeric(heatmap_module_label_fontsize) ||
            base::length(heatmap_module_label_fontsize) != 1 ||
            base::is.na(heatmap_module_label_fontsize) ||
            heatmap_module_label_fontsize <= 0)) {
        stop(
            "`heatmap_module_label_fontsize` must be NULL or a single ",
            "positive number."
        )
    }
    if (!base::is.null(legend_fontsize) &&
        (!base::is.numeric(legend_fontsize) ||
            base::length(legend_fontsize) != 1 ||
            base::is.na(legend_fontsize) ||
            legend_fontsize <= 0)) {
        stop("`legend_fontsize` must be NULL or a single positive number.")
    }
    if (!base::is.null(enrichment_label_fontsize) &&
        (!base::is.numeric(enrichment_label_fontsize) ||
            base::length(enrichment_label_fontsize) != 1 ||
            base::is.na(enrichment_label_fontsize) ||
            enrichment_label_fontsize <= 0)) {
        stop(
            "`enrichment_label_fontsize` must be NULL or a single ",
            "positive number."
        )
    }
    if (!base::is.null(enrichment_db_header_fontsize) &&
        (!base::is.numeric(enrichment_db_header_fontsize) ||
            base::length(enrichment_db_header_fontsize) != 1 ||
            base::is.na(enrichment_db_header_fontsize) ||
            enrichment_db_header_fontsize <= 0)) {
        stop(
            "`enrichment_db_header_fontsize` must be NULL or a single ",
            "positive number."
        )
    }
    if (!base::is.logical(enrichment_label_wrap) ||
        base::length(enrichment_label_wrap) != 1 ||
        base::is.na(enrichment_label_wrap)) {
        stop("`enrichment_label_wrap` must be TRUE or FALSE.")
    }
    if (!base::is.numeric(enrichment_label_wrap_width) ||
        base::length(enrichment_label_wrap_width) != 1 ||
        base::is.na(enrichment_label_wrap_width) ||
        enrichment_label_wrap_width <= 0) {
        stop("`enrichment_label_wrap_width` must be a single positive number.")
    }
    enrichment_label_wrap_width <- base::as.integer(
        base::round(enrichment_label_wrap_width)
    )
    if (enrichment_label_wrap_width < 5) {
        stop("`enrichment_label_wrap_width` must be >= 5.")
    }
    list(
        top = top,
        overall_plot_scale = overall_plot_scale,
        gfc_colors = gfc_colors,
        enrichment_label_wrap_width = enrichment_label_wrap_width
    )
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Module x condition matrix of mean GFCs, built from `GFC_all_layers` when
#' no cached heatmap matrix is available.
#' @noRd
.hc_fe_module_gfc_matrix <- function(gfc_all, all_clusters, cluster_info) {
    if (base::is.null(gfc_all) ||
        base::nrow(gfc_all) == 0 ||
        base::ncol(gfc_all) < 2) {
        stop(
            "Unable to build hCoCena heatmap matrix: missing ",
            "`GFC_all_layers`."
        )
    }
    # `GFC_all_layers` carries one column per group and layer, so when the
    # layers share their group names the condition columns repeat. Address
    # them by position: dplyr::filter() refuses a frame with duplicate names
    # outright, and selecting by name would silently take the first matching
    # layer twice.
    value_idx <- base::seq_len(base::ncol(gfc_all) - 1L)
    value_cols <- base::colnames(gfc_all)[value_idx]
    m_list <- list()
    for (c in all_clusters) {
        genes <- dplyr::filter(cluster_info, color == c) %>%
            dplyr::pull(., "gene_n") %>%
            base::strsplit(split = ",") %>%
            base::unlist()
        if (base::length(genes) == 0) {
            next
        }
        c_gfcs <- base::as.data.frame(gfc_all)
        c_gfcs <- c_gfcs[c_gfcs[["Gene"]] %in% genes, , drop = FALSE]
        if (base::nrow(c_gfcs) == 0) {
            next
        }
        c_means <- base::apply(
            c_gfcs[, value_idx, drop = FALSE],
            2,
            base::mean
        )
        base::names(c_means) <- value_cols
        m_list[[c]] <- c_means
    }
    if (base::length(m_list) == 0) {
        stop(
            "Unable to build hCoCena heatmap matrix: no module GFC means ",
            "available."
        )
    }
    m <- base::do.call(base::rbind, m_list)
    m <- m %>% base::as.matrix()
    m
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Module label map stored with the main heatmap, inverted when it is keyed
#' by label instead of module color.
#' @noRd
.hc_fe_stored_module_label_map <- function(cluster_calc, module_order) {
    module_label_map <- cluster_calc[["module_label_map"]]
    if (!base::is.null(module_label_map) &&
        base::length(module_label_map) > 0) {
        map_names <- base::names(cluster_calc[["module_label_map"]])
        module_label_map <- base::as.character(module_label_map)
        if (!base::is.null(map_names) &&
            base::length(map_names) == base::length(module_label_map)) {
            base::names(module_label_map) <- base::as.character(map_names)
        }
        missing_before <- base::setdiff(
            module_order,
            base::names(module_label_map)
        )
        if (base::length(missing_before) > 0) {
            inverse_map <- stats::setNames(
                base::names(module_label_map),
                base::as.character(module_label_map)
            )
            if (base::all(module_order %in% base::names(inverse_map))) {
                module_label_map <- inverse_map
            }
        }
    }
    module_label_map
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Validated layout settings stored by the main heatmap; invalid entries
#' become NULL (or the default renderer).
#' @noRd
.hc_fe_stored_heatmap_settings <- function(cluster_calc) {
    stored_module_label_fontsize <- cluster_calc[["module_label_fontsize"]]
    if (!base::is.numeric(stored_module_label_fontsize) ||
        base::length(stored_module_label_fontsize) != 1 ||
        base::is.na(stored_module_label_fontsize) ||
        stored_module_label_fontsize <= 0) {
        stored_module_label_fontsize <- NULL
    }
    stored_module_label_pt_size <- cluster_calc[["module_label_pt_size"]]
    if (!base::is.numeric(stored_module_label_pt_size) ||
        base::length(stored_module_label_pt_size) != 1 ||
        base::is.na(stored_module_label_pt_size) ||
        stored_module_label_pt_size <= 0) {
        stored_module_label_pt_size <- NULL
    }
    stored_module_box_width_cm <- cluster_calc[["module_box_width_cm"]]
    if (!base::is.numeric(stored_module_box_width_cm) ||
        base::length(stored_module_box_width_cm) != 1 ||
        base::is.na(stored_module_box_width_cm) ||
        stored_module_box_width_cm <= 0) {
        stored_module_box_width_cm <- NULL
    }
    stored_module_box_to_cell_ratio <- cluster_calc[[
        "module_box_to_cell_ratio"
    ]]
    if (!base::is.numeric(stored_module_box_to_cell_ratio) ||
        base::length(stored_module_box_to_cell_ratio) != 1 ||
        base::is.na(stored_module_box_to_cell_ratio) ||
        stored_module_box_to_cell_ratio <= 0) {
        stored_module_box_to_cell_ratio <- NULL
    }
    stored_heatmap_cell_size_mm <- cluster_calc[["heatmap_cell_size_mm"]]
    if (!base::is.numeric(stored_heatmap_cell_size_mm) ||
        base::length(stored_heatmap_cell_size_mm) != 1 ||
        base::is.na(stored_heatmap_cell_size_mm) ||
        stored_heatmap_cell_size_mm <= 0) {
        stored_heatmap_cell_size_mm <- NULL
    }
    if (base::is.null(stored_module_box_to_cell_ratio) &&
        !base::is.null(stored_module_box_width_cm) &&
        !base::is.null(stored_heatmap_cell_size_mm)) {
        stored_module_box_to_cell_ratio <- (
            stored_module_box_width_cm * 10
        ) / stored_heatmap_cell_size_mm
        if (!base::is.finite(stored_module_box_to_cell_ratio) ||
            stored_module_box_to_cell_ratio <= 0) {
            stored_module_box_to_cell_ratio <- NULL
        }
    }
    stored_gene_count_fontsize <- cluster_calc[["gene_count_fontsize"]]
    if (!base::is.numeric(stored_gene_count_fontsize) ||
        base::length(stored_gene_count_fontsize) != 1 ||
        base::is.na(stored_gene_count_fontsize) ||
        stored_gene_count_fontsize <= 0) {
        stored_gene_count_fontsize <- NULL
    }
    stored_gene_count_renderer <- cluster_calc[["gene_count_renderer"]]
    if (base::is.null(stored_gene_count_renderer) ||
        !base::is.character(stored_gene_count_renderer) ||
        base::length(stored_gene_count_renderer) != 1 ||
        !(stored_gene_count_renderer %in% c("pch", "text"))) {
        stored_gene_count_renderer <- "pch"
    }
    stored_gene_count_pt_size <- cluster_calc[["gene_count_pt_size"]]
    if (!base::is.numeric(stored_gene_count_pt_size) ||
        base::length(stored_gene_count_pt_size) != 1 ||
        base::is.na(stored_gene_count_pt_size) ||
        stored_gene_count_pt_size <= 0) {
        stored_gene_count_pt_size <- NULL
    }
    stored_gfc_colors <- cluster_calc[["gfc_colors"]]
    if (!base::is.character(stored_gfc_colors) ||
        base::length(stored_gfc_colors) < 2 ||
        any(base::is.na(stored_gfc_colors)) ||
        any(stored_gfc_colors == "")) {
        stored_gfc_colors <- NULL
    } else {
        stored_gfc_colors <- base::as.character(stored_gfc_colors)
    }
    list(
        stored_module_label_fontsize = stored_module_label_fontsize,
        stored_module_label_pt_size = stored_module_label_pt_size,
        stored_module_box_width_cm = stored_module_box_width_cm,
        stored_heatmap_cell_size_mm = stored_heatmap_cell_size_mm,
        stored_gene_count_fontsize = stored_gene_count_fontsize,
        stored_gene_count_renderer = stored_gene_count_renderer,
        stored_gene_count_pt_size = stored_gene_count_pt_size,
        stored_gfc_colors = stored_gfc_colors
    )
}

#' Helper of .hc_fe_module_heatmap()
#'
#' GFC color ramp: user colors, else the colors stored with the main
#' heatmap, else the package default.
#' @noRd
.hc_fe_resolve_module_gfc_colors <- function(
    gfc_colors,
    gfc_colors_was_missing,
    stored_gfc_colors
) {
    if ((gfc_colors_was_missing || base::is.null(gfc_colors)) &&
        !base::is.null(stored_gfc_colors)) {
        gfc_colors <- stored_gfc_colors
    }
    if (base::is.null(gfc_colors)) {
        gfc_colors <- .hc_default_gfc_colors()
    }
    if (!base::is.character(gfc_colors) || base::length(gfc_colors) < 2) {
        stop(
            "`gfc_colors` must be NULL or a character vector with at ",
            "least two colors."
        )
    }
    if (any(base::is.na(gfc_colors)) || any(gfc_colors == "")) {
        stop("`gfc_colors` must not contain NA or empty strings.")
    }
    gfc_colors <- base::as.character(gfc_colors)
    gfc_colors
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Fills in the module prefix and labels (prefix + index) for modules the
#' stored label map does not cover.
#' @noRd
.hc_fe_complete_module_label_map <- function(
    module_label_map,
    module_prefix,
    module_order
) {
    if (base::is.null(module_prefix) ||
        !base::is.character(module_prefix) ||
        base::length(module_prefix) != 1) {
        module_prefix <- "M"
    }
    if (base::is.null(module_label_map) ||
        base::length(module_label_map) == 0) {
        module_label_map <- stats::setNames(
            base::paste0(module_prefix, base::seq_along(module_order)),
            module_order
        )
    }
    missing_map <- base::setdiff(module_order, base::names(module_label_map))
    if (base::length(missing_map) > 0) {
        start_idx <- base::length(module_label_map) + 1
        module_label_map <- base::c(
            module_label_map,
            stats::setNames(
                base::paste0(
                    module_prefix,
                    base::seq.int(
                        start_idx,
                        length.out = base::length(missing_map)
                    )
                ),
                missing_map
            )
        )
    }
    list(
        module_label_map = module_label_map,
        module_prefix = module_prefix
    )
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Applies a user `heatmap_order` (module colors or labels) to the module
#' order.
#' @noRd
.hc_fe_map_heatmap_order <- function(
    heatmap_order,
    module_label_map,
    module_order
) {
    inverse_map <- stats::setNames(
        base::names(module_label_map),
        base::as.character(module_label_map)
    )
    mapped_order <- base::vapply(
        heatmap_order,
        function(x) {
            if (x %in% module_order) {
                return(x)
            }
            if (x %in% base::names(inverse_map)) {
                return(inverse_map[[x]])
            }
            return(NA_character_)
        },
        FUN.VALUE = base::character(1)
    )
    unknown_entries <- base::unique(
        heatmap_order[base::is.na(mapped_order)]
    )
    if (base::length(unknown_entries) > 0) {
        stop(
            "Unknown entries in `heatmap_order`: ",
            base::paste(unknown_entries, collapse = ", ")
        )
    }
    mapped_order <- base::unique(mapped_order)
    module_order <- base::c(
        mapped_order,
        base::setdiff(module_order, mapped_order)
    )
    module_order
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Gene count and display label of each plotted module.
#' @noRd
.hc_fe_module_counts_and_labels <- function(
    cluster_info,
    cluster_order,
    module_label_map,
    module_prefix
) {
    cluster_counts_df <- dplyr::filter(
        cluster_info,
        color %in% cluster_order
    ) %>%
        dplyr::select(color, gene_no) %>%
        dplyr::distinct(color, .keep_all = TRUE)
    gene_count_map <- stats::setNames(
        cluster_counts_df$gene_no,
        cluster_counts_df$color
    )
    gene_counts <- gene_count_map[cluster_order]
    gene_counts[base::is.na(gene_counts)] <- 0
    module_labels <- base::as.character(module_label_map[cluster_order])
    missing_label_mask <- base::is.na(module_labels) | module_labels == ""
    if (base::any(missing_label_mask)) {
        module_labels[missing_label_mask] <- base::paste0(
            module_prefix,
            base::which(missing_label_mask)
        )
    }
    list(
        gene_counts = gene_counts,
        module_labels = module_labels
    )
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Gene-to-module table (columns `genes`, `module`) for the plotted modules.
#' @noRd
.hc_fe_module_gene_list_tbl <- function(
    cluster_order,
    cluster_info,
    module_label_map_current
) {
    module_gene_rows <- base::lapply(cluster_order, function(cl) {
        idx <- base::which(cluster_info$color == cl)
        if (base::length(idx) == 0) {
            return(NULL)
        }
        gene_n_value <- cluster_info$gene_n[[idx[[1]]]]
        if (base::is.null(gene_n_value) ||
            base::length(gene_n_value) == 0 ||
            base::is.na(gene_n_value)) {
            return(NULL)
        }
        genes <- base::trimws(
            base::unlist(
                base::strsplit(
                    base::as.character(gene_n_value),
                    ",",
                    fixed = TRUE
                ),
                use.names = FALSE
            )
        )
        genes <- genes[genes != ""]
        if (base::length(genes) == 0) {
            return(NULL)
        }
        base::data.frame(
            genes = genes,
            module = base::as.character(module_label_map_current[[cl]]),
            stringsAsFactors = FALSE
        )
    })
    module_gene_rows <- module_gene_rows[!base::vapply(
        module_gene_rows,
        base::is.null,
        FUN.VALUE = base::logical(1)
    )]
    module_gene_list_tbl <- if (base::length(module_gene_rows) > 0) {
        out <- base::do.call(base::rbind, module_gene_rows)
        out <- out[, base::c("genes", "module"), drop = FALSE]
        base::rownames(out) <- NULL
        out
    } else {
        base::data.frame(
            genes = base::character(0),
            module = base::character(0),
            stringsAsFactors = FALSE
        )
    }
    module_gene_list_tbl
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Font size of the module labels and the longest label (in characters).
#' @noRd
.hc_fe_module_label_fontsize <- function(
    n_modules,
    font_module,
    heatmap_module_label_mode,
    module_labels,
    stored_module_label_fontsize,
    heatmap_module_label_fontsize
) {
    label_fontsize <- if (n_modules <= 8) {
        font_module + 1.0
    } else if (n_modules <= 14) {
        font_module + 0.4
    } else if (n_modules <= 20) {
        font_module - 0.2
    } else if (n_modules <= 30) {
        font_module - 0.9
    } else {
        font_module - 1.4
    }
    max_label_chars <- if (heatmap_module_label_mode == "same") {
        base::max(base::nchar(module_labels), na.rm = TRUE)
    } else {
        1
    }
    label_fontsize <- base::max(
        5.5,
        base::min(
            10.5,
            base::min(label_fontsize, 17 / base::max(1.5, max_label_chars))
        )
    )
    if (heatmap_module_label_mode == "same" &&
        !base::is.null(stored_module_label_fontsize)) {
        label_fontsize <- stored_module_label_fontsize
    }
    if (!base::is.null(heatmap_module_label_fontsize)) {
        label_fontsize <- base::as.numeric(heatmap_module_label_fontsize)
    }
    list(
        label_fontsize = label_fontsize,
        max_label_chars = max_label_chars
    )
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Cell size (mm) of the module heatmap in the enrichment figure.
#' @noRd
.hc_fe_module_cell_mm <- function(
    n_hc_rows,
    n_hc_cols,
    heatmap_module_label_mode,
    stored_heatmap_cell_size_mm,
    enrichment_row_height_scale,
    overall_plot_scale
) {
    if (heatmap_module_label_mode == "same" &&
        !base::is.null(stored_heatmap_cell_size_mm)) {
        # Match the main hCoCena heatmap geometry exactly when label mode is
        # "same".
        hc_cell_mm <- stored_heatmap_cell_size_mm
    } else {
        hc_cell_mm_base <- if (n_hc_rows <= 10) {
            7.0
        } else if (n_hc_rows <= 18) {
            6.0
        } else if (n_hc_rows <= 30) {
            5.0
        } else {
            4.2
        }
        hc_cell_mm <- hc_cell_mm_base * enrichment_row_height_scale
        hc_cell_mm <- base::max(3.6, base::min(10.5, hc_cell_mm))
        if (n_hc_cols > 8) {
            hc_cell_mm <- base::min(hc_cell_mm, 5.4)
        }
        if (n_hc_cols > 12) {
            hc_cell_mm <- base::min(hc_cell_mm, 4.6)
        }
    }
    hc_cell_mm <- hc_cell_mm * overall_plot_scale
    hc_cell_mm
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Width of the module label boxes and the label size fitted to them.
#' @noRd
.hc_fe_module_label_box <- function(
    heatmap_module_label_mode,
    stored_module_box_width_cm,
    stored_module_label_pt_size,
    max_label_chars,
    label_fontsize,
    overall_plot_scale,
    heatmap_module_label_fontsize,
    module_labels,
    n_hc_rows,
    hc_cell_mm
) {
    use_stored_module_box_width <- (
        heatmap_module_label_mode == "same" &&
            !base::is.null(stored_module_box_width_cm)
    )
    module_box_width_cm <- if (heatmap_module_label_mode == "same") {
        if (use_stored_module_box_width) {
            stored_module_box_width_cm
        } else {
            base::max(
                0.65,
                base::min(
                    3.2,
                    0.34 + (0.14 * max_label_chars) + (0.035 * label_fontsize)
                )
            )
        }
    } else {
        0.35
    }
    if (!use_stored_module_box_width) {
        module_box_width_cm <- module_box_width_cm * overall_plot_scale
    }
    module_label_pt_size <- if (heatmap_module_label_mode == "same" &&
        !base::is.null(stored_module_label_pt_size)) {
        stored_module_label_pt_size
    } else {
        base::max(
            0.16,
            base::min(
                0.72,
                0.06 * label_fontsize
            )
        )
    }
    if (!base::is.null(heatmap_module_label_fontsize)) {
        module_label_pt_size <- base::max(
            0.16,
            base::min(
                0.72,
                0.06 * label_fontsize
            )
        )
    }
    module_label_fit <- .hc_module_label_fit_pt(
        module_label_pt_size = module_label_pt_size,
        module_box_width_cm = module_box_width_cm,
        module_labels_display = if (heatmap_module_label_mode == "same") {
            module_labels
        } else {
            NULL
        },
        n_heat_rows = n_hc_rows,
        cell_size_mm = hc_cell_mm,
        module_label_fontsize = label_fontsize,
        use_fontsize_request = !base::is.null(heatmap_module_label_fontsize),
        fontface = "bold"
    )
    module_label_pt_size_unit <- if (heatmap_module_label_mode == "same" &&
        base::length(module_labels) > 0 &&
        base::length(module_label_fit$pt_size) ==
            base::length(module_labels)) {
        grid::unit(module_label_fit$pt_size, "pt")
    } else {
        grid::unit(module_label_pt_size, "snpc")
    }
    module_label_fontsize_draw <- .hc_module_label_effective_fontsize(
        module_label_fit = module_label_fit,
        fallback_fontsize = label_fontsize,
        fallback_pt_size = module_label_pt_size
    )
    list(
        module_box_width_cm = module_box_width_cm,
        module_label_fit = module_label_fit
    )
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Row annotation with the module color boxes and (optionally) gene counts.
#' @noRd
.hc_fe_module_right_annotation <- function(
    cluster_order,
    heatmap_module_label_mode,
    module_labels,
    module_label_fit,
    module_box_width_cm,
    shared_heatmap_line_lwd,
    stored_gene_count_fontsize,
    stored_gene_count_pt_size,
    stored_module_label_pt_size,
    stored_gene_count_renderer,
    font_annotation,
    heatmap_show_gene_counts,
    gene_counts,
    overall_plot_scale
) {
    module_color_map <- stats::setNames(cluster_order, cluster_order)
    module_box_anno <- .hc_module_label_box_annotation(
        values = cluster_order,
        colors = module_color_map,
        labels = if (heatmap_module_label_mode == "same") {
            module_labels
        } else {
            NULL
        },
        label_color = "white",
        label_fontsize_pt = module_label_fit$base_pt_size,
        fontface = "bold",
        width_cm = module_box_width_cm,
        border_gp = grid::gpar(col = "black", lwd = shared_heatmap_line_lwd),
        which = "row"
    )

    gene_count_fontsize <- if (!base::is.null(stored_gene_count_fontsize)) {
        stored_gene_count_fontsize
    } else {
        font_annotation
    }
    gene_count_pt_size <- if (!base::is.null(stored_gene_count_pt_size)) {
        stored_gene_count_pt_size
    } else if (!base::is.null(stored_module_label_pt_size)) {
        stored_module_label_pt_size
    } else {
        0.5
    }
    gene_count_anno <- if (heatmap_show_gene_counts) {
        if (stored_gene_count_renderer == "pch") {
            ComplexHeatmap::anno_simple(
                x = base::rep("count_text", base::length(gene_counts)),
                col = c(count_text = "transparent"),
                pch = base::as.character(gene_counts),
                pt_gp = grid::gpar(
                    col = "black",
                    fontsize = gene_count_fontsize,
                    fontface = "plain"
                ),
                pt_size = grid::unit(gene_count_pt_size, "snpc"),
                gp = grid::gpar(col = NA),
                simple_anno_size = grid::unit(1.2 * overall_plot_scale, "cm"),
                which = "row"
            )
        } else {
            ComplexHeatmap::anno_text(
                x = base::as.character(gene_counts),
                width = grid::unit(1.2 * overall_plot_scale, "cm"),
                just = "left",
                gp = grid::gpar(fontsize = gene_count_fontsize),
                which = "row"
            )
        }
    } else {
        ComplexHeatmap::anno_empty(
            width = grid::unit(0, "mm"),
            which = "row",
            border = FALSE
        )
    }

    right_anno <- ComplexHeatmap::HeatmapAnnotation(
        modules = module_box_anno,
        `# genes` = gene_count_anno,
        which = "row",
        show_legend = FALSE,
        show_annotation_name = FALSE,
        annotation_name_side = "top",
        annotation_name_gp = grid::gpar(fontsize = font_annotation),
        gap = grid::unit(2 * overall_plot_scale, "mm")
    )
    right_anno
}

#' Helper of .hc_fe_module_heatmap()
#'
#' Builds the GFC module heatmap (ComplexHeatmap object) and its body size.
#' @noRd
.hc_fe_module_gfc_heatmap <- function(
    heatmap_mat,
    right_anno,
    column_gap_spec,
    heatmap_column_labels_display,
    hc_cell_mm,
    heatmap_column_label_fontsize,
    font_axis,
    gfc_colors,
    gfc_scale_limits,
    gfc_scale_ticks,
    legend_fontsize,
    overall_plot_scale,
    heatmap_cluster_rows,
    cluster_columns,
    heatmap_show_row_dend,
    heatmap_show_column_dend,
    shared_heatmap_line_lwd
) {
    n_hc_rows <- base::nrow(heatmap_mat)
    n_hc_cols <- base::ncol(heatmap_mat)
    hc_body_w_mm <- base::max(
        18,
        (n_hc_cols * hc_cell_mm) + column_gap_spec$total_gap_mm
    )
    hc_body_h_mm <- base::max(20, n_hc_rows * hc_cell_mm)
    heatmap_column_fontsize <- if (base::is.null(
        heatmap_column_label_fontsize
    )) {
        font_axis
    } else {
        base::as.numeric(heatmap_column_label_fontsize)
    }
    gfc_palette <- grDevices::colorRampPalette(gfc_colors)(51)
    gfc_col_fun <- circlize::colorRamp2(
        seq(
            gfc_scale_limits[1],
            gfc_scale_limits[2],
            length.out = base::length(gfc_palette)
        ),
        gfc_palette
    )

    gfc_legend_param <- list(
        title = "GFC",
        at = gfc_scale_ticks$breaks,
        labels = gfc_scale_ticks$labels,
        title_gp = grid::gpar(
            fontsize = 7.6 * overall_plot_scale,
            fontface = "bold"
        ),
        labels_gp = grid::gpar(fontsize = 6.6 * overall_plot_scale)
    )
    if (!base::is.null(legend_fontsize)) {
        gfc_legend_param$labels_gp <- grid::gpar(
            fontsize = base::as.numeric(legend_fontsize)
        )
        gfc_legend_param$title_gp <- grid::gpar(
            fontsize = base::as.numeric(legend_fontsize) + 0.8,
            fontface = "bold"
        )
    }

    hc_ht_args <- list(
        matrix = heatmap_mat,
        name = "GFC",
        right_annotation = right_anno,
        col = gfc_col_fun,
        clustering_distance_rows = "euclidean",
        clustering_distance_columns = "euclidean",
        clustering_method_rows = "complete",
        clustering_method_columns = "complete",
        cluster_rows = heatmap_cluster_rows,
        cluster_columns = cluster_columns,
        show_row_dend = heatmap_cluster_rows && heatmap_show_row_dend,
        show_column_dend = cluster_columns && heatmap_show_column_dend,
        column_names_rot = 90,
        column_labels = heatmap_column_labels_display,
        show_row_names = FALSE,
        row_names_side = "right",
        row_names_gp = grid::gpar(fontsize = font_axis),
        column_names_gp = grid::gpar(fontsize = heatmap_column_fontsize),
        width = grid::unit(hc_body_w_mm, "mm"),
        height = grid::unit(hc_body_h_mm, "mm"),
        rect_gp = grid::gpar(col = "black", lwd = shared_heatmap_line_lwd),
        show_heatmap_legend = TRUE,
        heatmap_legend_param = gfc_legend_param
    )
    hc_ht_args <- .hc_heatmap_add_column_gap_args(
        hc_ht_args,
        column_gap_spec = column_gap_spec,
        title_gp = grid::gpar(
            fontsize = heatmap_column_fontsize,
            fontface = "bold"
        )
    )
    hc_ht <- do.call(ComplexHeatmap::Heatmap, hc_ht_args)
    list(
        hc_ht = hc_ht,
        hc_body_w_mm = hc_body_w_mm,
        hc_body_h_mm = hc_body_h_mm
    )
}

#' Module heatmap (GFC per condition) shown next to the enrichment panels
#' Part of .hc_functional_enrichment_driver().
#' @noRd
.hc_fe_module_heatmap <- function(
    hcobject,
    all_clusters,
    cluster_info,
    col_order,
    gfc_colors_was_missing,
    gfc_colors,
    heatmap_order,
    heatmap_cluster_rows,
    clusters,
    heatmap_module_label_mode,
    font_module,
    heatmap_module_label_fontsize,
    enrichment_row_height_scale,
    overall_plot_scale,
    font_annotation,
    heatmap_show_gene_counts,
    cluster_columns,
    heatmap_column_label_fontsize,
    font_axis,
    gfc_scale_limits,
    gfc_scale_ticks,
    legend_fontsize,
    heatmap_show_row_dend,
    heatmap_show_column_dend
) {
    on.exit(base::rm(hcobject), add = TRUE)
    cluster_calc <- hcobject[["integrated_output"]][["cluster_calc"]]
    heatmap_info <- .hc_heatmap_cache_info(cluster_calc)
    stored_hm <- heatmap_info$heatmap_obj
    m <- heatmap_info$matrix

    if (base::is.null(m)) {
        m <- .hc_fe_module_gfc_matrix(
            gfc_all = hcobject[["integrated_output"]][["GFC_all_layers"]],
            all_clusters = all_clusters,
            cluster_info = cluster_info
        )
    }

    module_colors <- base::rownames(m)
    if (base::is.null(module_colors) || base::length(module_colors) == 0) {
        stop("Unable to build hCoCena heatmap: no module rows available.")
    }

    # Keep condition order from the previously drawn main heatmap when
    # available.
    selected_col_order <- .hc_select_heatmap_col_order(
        available_cols = base::colnames(m),
        plot_order = col_order,
        main_order = heatmap_info$col_order,
        context = "functional enrichment heatmap"
    )
    if (base::length(selected_col_order) > 0) {
        m <- .hc_subset_matrix_cols_with_duplicates(m, selected_col_order)
    }

    module_order <- module_colors
    if (!base::is.null(heatmap_info$row_order) &&
        base::length(heatmap_info$row_order) > 0) {
        keep_rows <- heatmap_info$row_order[
            heatmap_info$row_order %in% module_colors
        ]
        if (base::length(keep_rows) > 0) {
            module_order <- base::c(
                keep_rows,
                base::setdiff(module_colors, keep_rows)
            )
        }
    }

    module_prefix <- cluster_calc[["module_prefix"]]
    module_label_map <- .hc_fe_stored_module_label_map(
        cluster_calc = cluster_calc,
        module_order = module_order
    )
    part <- .hc_fe_stored_heatmap_settings(cluster_calc)
    stored_module_label_fontsize <- part$stored_module_label_fontsize
    stored_module_label_pt_size <- part$stored_module_label_pt_size
    stored_module_box_width_cm <- part$stored_module_box_width_cm
    stored_heatmap_cell_size_mm <- part$stored_heatmap_cell_size_mm
    stored_gene_count_fontsize <- part$stored_gene_count_fontsize
    stored_gene_count_renderer <- part$stored_gene_count_renderer
    stored_gene_count_pt_size <- part$stored_gene_count_pt_size
    stored_gfc_colors <- part$stored_gfc_colors
    part <- NULL
    gfc_colors <- .hc_fe_resolve_module_gfc_colors(
        gfc_colors = gfc_colors,
        gfc_colors_was_missing = gfc_colors_was_missing,
        stored_gfc_colors = stored_gfc_colors
    )
    part <- .hc_fe_complete_module_label_map(
        module_label_map = module_label_map,
        module_prefix = module_prefix,
        module_order = module_order
    )
    module_label_map <- part$module_label_map
    module_prefix <- part$module_prefix
    part <- NULL

    if (!base::is.null(heatmap_order)) {
        module_order <- .hc_fe_map_heatmap_order(
            heatmap_order = heatmap_order,
            module_label_map = module_label_map,
            module_order = module_order
        )
        heatmap_cluster_rows <- FALSE
    }

    cluster_order <- module_order[module_order %in% clusters]
    if (base::length(cluster_order) == 0) {
        stop(
            "No valid module rows available after applying cluster ",
            "selection/order."
        )
    }
    heatmap_mat <- m[cluster_order, , drop = FALSE]

    part <- .hc_fe_module_counts_and_labels(
        cluster_info = cluster_info,
        cluster_order = cluster_order,
        module_label_map = module_label_map,
        module_prefix = module_prefix
    )
    gene_counts <- part$gene_counts
    module_labels <- part$module_labels
    part <- NULL
    module_label_map_current <- stats::setNames(module_labels, cluster_order)
    module_gene_list_tbl <- .hc_fe_module_gene_list_tbl(
        cluster_order = cluster_order,
        cluster_info = cluster_info,
        module_label_map_current = module_label_map_current
    )

    heatmap_row_names <- if (heatmap_module_label_mode == "same") {
        module_labels
    } else {
        cluster_order
    }
    base::rownames(heatmap_mat) <- heatmap_row_names

    part <- .hc_fe_module_label_fontsize(
        n_modules = base::length(cluster_order),
        font_module = font_module,
        heatmap_module_label_mode = heatmap_module_label_mode,
        module_labels = module_labels,
        stored_module_label_fontsize = stored_module_label_fontsize,
        heatmap_module_label_fontsize = heatmap_module_label_fontsize
    )
    label_fontsize <- part$label_fontsize
    max_label_chars <- part$max_label_chars
    part <- NULL

    # Match module box size to the hCoCena heatmap cell geometry used in this
    # enrichment figure, while preserving proportions from the main heatmap.
    n_hc_rows <- base::nrow(heatmap_mat)
    hc_cell_mm <- .hc_fe_module_cell_mm(
        n_hc_rows = n_hc_rows,
        n_hc_cols = base::ncol(heatmap_mat),
        heatmap_module_label_mode = heatmap_module_label_mode,
        stored_heatmap_cell_size_mm = stored_heatmap_cell_size_mm,
        enrichment_row_height_scale = enrichment_row_height_scale,
        overall_plot_scale = overall_plot_scale
    )
    part <- .hc_fe_module_label_box(
        heatmap_module_label_mode = heatmap_module_label_mode,
        stored_module_box_width_cm = stored_module_box_width_cm,
        stored_module_label_pt_size = stored_module_label_pt_size,
        max_label_chars = max_label_chars,
        label_fontsize = label_fontsize,
        overall_plot_scale = overall_plot_scale,
        heatmap_module_label_fontsize = heatmap_module_label_fontsize,
        module_labels = module_labels,
        n_hc_rows = n_hc_rows,
        hc_cell_mm = hc_cell_mm
    )
    module_box_width_cm <- part$module_box_width_cm
    module_label_fit <- part$module_label_fit
    part <- NULL

    shared_heatmap_line_lwd <- 0.5
    right_anno <- .hc_fe_module_right_annotation(
        cluster_order = cluster_order,
        heatmap_module_label_mode = heatmap_module_label_mode,
        module_labels = module_labels,
        module_label_fit = module_label_fit,
        module_box_width_cm = module_box_width_cm,
        shared_heatmap_line_lwd = shared_heatmap_line_lwd,
        stored_gene_count_fontsize = stored_gene_count_fontsize,
        stored_gene_count_pt_size = stored_gene_count_pt_size,
        stored_module_label_pt_size = stored_module_label_pt_size,
        stored_gene_count_renderer = stored_gene_count_renderer,
        font_annotation = font_annotation,
        heatmap_show_gene_counts = heatmap_show_gene_counts,
        gene_counts = gene_counts,
        overall_plot_scale = overall_plot_scale
    )

    # Keep module-expression tiles square-like in the combined enrichment
    # figure.
    column_gap_spec <- .hc_heatmap_column_gap_spec(
        hcobject = hcobject,
        cols = base::colnames(heatmap_mat),
        cluster_columns = cluster_columns,
        gap_mm = 0.6 * overall_plot_scale
    )
    heatmap_column_labels_display <- .hc_gfc_display_col_labels(
        hcobject,
        base::colnames(heatmap_mat)
    )
    part <- .hc_fe_module_gfc_heatmap(
        heatmap_mat = heatmap_mat,
        right_anno = right_anno,
        column_gap_spec = column_gap_spec,
        heatmap_column_labels_display = heatmap_column_labels_display,
        hc_cell_mm = hc_cell_mm,
        heatmap_column_label_fontsize = heatmap_column_label_fontsize,
        font_axis = font_axis,
        gfc_colors = gfc_colors,
        gfc_scale_limits = gfc_scale_limits,
        gfc_scale_ticks = gfc_scale_ticks,
        legend_fontsize = legend_fontsize,
        overall_plot_scale = overall_plot_scale,
        heatmap_cluster_rows = heatmap_cluster_rows,
        cluster_columns = cluster_columns,
        heatmap_show_row_dend = heatmap_show_row_dend,
        heatmap_show_column_dend = heatmap_show_column_dend,
        shared_heatmap_line_lwd = shared_heatmap_line_lwd
    )
    hc_ht <- part$hc_ht
    hc_body_w_mm <- part$hc_body_w_mm
    hc_body_h_mm <- part$hc_body_h_mm
    part <- NULL
    list(
        cluster_order = cluster_order,
        heatmap_mat = heatmap_mat,
        module_label_map_current = module_label_map_current,
        module_gene_list_tbl = module_gene_list_tbl,
        label_fontsize = label_fontsize,
        module_box_width_cm = module_box_width_cm,
        shared_heatmap_line_lwd = shared_heatmap_line_lwd,
        hc_body_w_mm = hc_body_w_mm,
        hc_body_h_mm = hc_body_h_mm,
        hc_ht = hc_ht
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Runs clusterProfiler::enricher() for every module and returns all and
#' significant result rows per module.
#' @noRd
.hc_fe_run_cluster_enrichment <- function(
    clusters,
    cluster_info,
    term2gene,
    padj,
    universe,
    module_label_map_current,
    qval
) {
    res <- list()
    all_rows <- list()
    significant_rows <- list()

    # Perform the enrichment for each of the clusters
    for (c in clusters) {
        genes <- dplyr::filter(cluster_info, color == c) %>%
            dplyr::pull(., "gene_n") %>%
            base::strsplit(split = ",") %>%
            base::unlist()

        enrich <- clusterProfiler::enricher(
            gene = genes,
            TERM2GENE = term2gene,
            pvalueCutoff = 1,
            qvalueCutoff = 1,
            pAdjustMethod = padj,
            universe = universe
        )

        if (!base::is.null(enrich) &&
            !base::is.null(enrich@result) &&
            base::nrow(enrich@result) > 0) {
            tmp_all <- enrich@result
            # Three different quantities used to share two column names
            # here.
            #
            # clusterProfiler returns `pvalue`, `p.adjust` (corrected by the
            # requested `pAdjustMethod`) and `qvalue` (a Storey q-value from
            # the qvalue package, computed independently of that method).
            # Everything downstream keyed off `qvalue`, so the user's `padj`
            # choice had no effect on which terms were called significant -
            # and `qvalue` is NA whenever the p-value distribution is too
            # degenerate to fit pi0, which silently dropped every term for
            # small gene-set collections.
            #
            # `p_adjusted` now carries the value the requested method
            # produced and is what the filtering and ranking use; `q_storey`
            # keeps the Storey q-value where it exists; `padj_method`
            # records which correction was applied. `qvalue` stays as an
            # alias of `p_adjusted` so existing scripts, exports and the
            # cell-type annotation keep working, and is documented as such.
            if ("qvalue" %in% base::colnames(tmp_all)) {
                tmp_all$q_storey <- .hc_as_numeric_safely(tmp_all$qvalue)
            } else {
                tmp_all$q_storey <- NA_real_
            }
            tmp_all$p_adjusted <- if ("p.adjust" %in% base::colnames(
                tmp_all
            )) {
                .hc_as_numeric_safely(tmp_all$p.adjust)
            } else {
                .hc_as_numeric_safely(tmp_all$pvalue)
            }
            tmp_all$padj_method <- base::as.character(padj)
            tmp_all$qvalue <- tmp_all$p_adjusted
            tmp_all <- tmp_all[base::order(
                tmp_all$qvalue,
                tmp_all$p.adjust,
                tmp_all$pvalue,
                tmp_all$Description
            ), , drop = FALSE]
            tmp_all$cluster <- c
            tmp_all$module_label <- module_label_map_current[[c]]
            tmp_all$rank <- base::seq_len(base::nrow(tmp_all))
            all_rows[[c]] <- tmp_all
            res[[c]] <- tmp_all

            tmp_significant <- tmp_all
            tmp_significant <- tmp_significant[
                !base::is.na(tmp_significant$qvalue) &
                    tmp_significant$qvalue <= qval, ,
                drop = FALSE
            ]
            if (base::nrow(tmp_significant) > 0) {
                tmp_significant <- tmp_significant[base::order(
                    tmp_significant$qvalue,
                    tmp_significant$p.adjust,
                    tmp_significant$pvalue,
                    tmp_significant$Description
                ), , drop = FALSE]
                tmp_significant$rank <- base::seq_len(
                    base::nrow(tmp_significant)
                )
                significant_rows[[c]] <- tmp_significant
            }
        }
    }
    list(
        res = res,
        all_rows = all_rows,
        significant_rows = significant_rows
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Enrichment of all modules against one database, the selected top terms
#' and the normalized summary tables (all, selected, significant).
#' @noRd
.hc_fe_db_enrichment_tables <- function(
    i_title,
    term2gene,
    clusters,
    cluster_info,
    padj,
    universe,
    module_label_map_current,
    qval,
    plot_cluster_order,
    top,
    consistent_terms,
    normalize_enrichment_summary
) {
    part <- .hc_fe_run_cluster_enrichment(
        clusters = clusters,
        cluster_info = cluster_info,
        term2gene = term2gene,
        padj = padj,
        universe = universe,
        module_label_map_current = module_label_map_current,
        qval = qval
    )
    res <- part$res
    all_rows <- part$all_rows
    significant_rows <- part$significant_rows
    part <- NULL

    selection_info <- .hc_select_enrichment_rows(
        significant_rows = significant_rows,
        top = top,
        cluster_levels = plot_cluster_order,
        consistent_terms = consistent_terms
    )
    selected_rows <- selection_info$selected_rows
    top_enr <- selection_info$top_enr

    all_summary <- normalize_enrichment_summary(
        rows_list = all_rows,
        database_name = i_title,
        cluster_levels = plot_cluster_order
    )
    selected_summary <- normalize_enrichment_summary(
        rows_list = selected_rows,
        database_name = i_title,
        cluster_levels = plot_cluster_order
    )
    significant_summary <- normalize_enrichment_summary(
        rows_list = significant_rows,
        database_name = i_title,
        cluster_levels = plot_cluster_order
    )
    list(
        res = res,
        selected_rows = selected_rows,
        top_enr = top_enr,
        all_summary = all_summary,
        selected_summary = selected_summary,
        significant_summary = significant_summary
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Writes the per-database enrichment workbook.
#' @noRd
.hc_fe_write_db_xlsx <- function(
    file,
    build_enrichment_export,
    res,
    all_summary,
    selected_summary,
    significant_summary,
    top,
    module_gene_list_tbl
) {
    .hc_write_xlsx_atomic(
        x = build_enrichment_export(
            res_list = res,
            all_summary_tbl = all_summary,
            selected_summary_tbl = selected_summary,
            significant_summary_tbl = significant_summary,
            top_n = top,
            module_gene_list_tbl = module_gene_list_tbl
        ),
        file = file,
        overwrite = TRUE
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Stores the result entry of a database without a drawable panel and writes
#' its workbook.
#' @noRd
.hc_fe_store_db_without_panel <- function(
    hcobject,
    i,
    result,
    res,
    all_summary,
    selected_summary,
    significant_summary,
    xlsx_file,
    build_enrichment_export,
    top,
    module_gene_list_tbl
) {
    on.exit(base::rm(hcobject), add = TRUE)
    output <- list(
        p = NULL,
        result = result,
        enrichment = res,
        all_enrichments = all_summary,
        selected_enrichments = selected_summary,
        significant_enrichments = significant_summary
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("satellite_outputs", "enrichments", base::paste0("top_", i)),
        output
    )
    .hc_fe_write_db_xlsx(
        file = xlsx_file,
        build_enrichment_export = build_enrichment_export,
        res = res,
        all_summary = all_summary,
        selected_summary = selected_summary,
        significant_summary = significant_summary,
        top = top,
        module_gene_list_tbl = module_gene_list_tbl
    )
    hcobject
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Selected terms as a term x module table and as a long data frame.
#' @noRd
.hc_fe_top_term_tables <- function(top_enr, plot_cluster_order) {
    max_terms <- base::max(base::lengths(top_enr))
    top_enr_matrix <- base::do.call(
        base::cbind,
        base::lapply(plot_cluster_order, function(cl) {
            x <- top_enr[[cl]]
            if (base::length(x) < max_terms) {
                x <- base::c(
                    x,
                    base::rep(NA_character_, max_terms - base::length(x))
                )
            }
            x
        })
    )
    if (base::is.null(base::dim(top_enr_matrix))) {
        top_enr_matrix <- base::matrix(top_enr_matrix, ncol = 1)
    }
    base::colnames(top_enr_matrix) <- plot_cluster_order
    top_enr_out <- top_enr_matrix %>% base::as.data.frame(
        stringsAsFactors = FALSE
    )

    ggplot_df <- base::do.call(
        base::rbind,
        base::lapply(plot_cluster_order, function(cl) {
            terms <- top_enr_matrix[, cl]
            terms <- terms[!base::is.na(terms)]
            if (base::length(terms) == 0) {
                return(NULL)
            }
            base::data.frame(
                terms = terms,
                cluster = cl,
                stringsAsFactors = FALSE
            )
        })
    )
    list(
        top_enr_out = top_enr_out,
        ggplot_df = ggplot_df
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Orders the selected terms of one database for the panel columns.
#' @noRd
.hc_fe_single_db_term_levels <- function(
    ggplot_df,
    selected_summary,
    plot_cluster_order,
    cluster_order,
    interleaved_mixed_term_order
) {
    ggplot_df$cluster <- base::factor(
        ggplot_df$cluster,
        levels = plot_cluster_order
    )
    ggplot_df <- ggplot_df[stats::complete.cases(ggplot_df), ] %>%
        dplyr::arrange(cluster)
    term_levels <- base::unique(base::as.character(ggplot_df$terms))
    # Apply the same smart ordering logic used in mixed all-DB plots.
    # For single DB plots, this still gives a module-aware,
    # significance-aware term order.
    term_order_df <- selected_summary
    if (base::nrow(term_order_df) > 0 &&
        all(
            c(
                "database",
                "cluster",
                "term",
                "qvalue",
                "rank"
            ) %in% base::colnames(term_order_df)
        )) {
        term_order_df <- term_order_df[
            !base::is.na(term_order_df$term) & term_order_df$term != "", ,
            drop = FALSE
        ]
        term_order_df$term_with_db <- base::as.character(term_order_df$term)
        ordered_terms <- interleaved_mixed_term_order(
            plot_df = term_order_df,
            cluster_levels = cluster_order
        )
        ordered_terms <- ordered_terms[ordered_terms %in% term_levels]
        term_levels <- base::c(
            ordered_terms,
            base::setdiff(term_levels, ordered_terms)
        )
    }
    list(
        ggplot_df = ggplot_df,
        term_levels = term_levels
    )
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' Display labels, label font size and label height of the term columns.
#' @noRd
.hc_fe_term_label_layout <- function(
    term_levels,
    maybe_wrap_labels,
    visual_max_label_chars,
    compute_term_label_fontsize,
    enrichment_label_fontsize,
    estimate_rotated_label_height_cm,
    max_cm
) {
    term_levels_display <- maybe_wrap_labels(term_levels)
    max_term_chars <- visual_max_label_chars(term_levels_display)
    term_label_fontsize <- compute_term_label_fontsize(max_term_chars)
    if (!base::is.null(enrichment_label_fontsize)) {
        term_label_fontsize <- base::as.numeric(enrichment_label_fontsize)
    }
    enrichment_colname_max_cm <- estimate_rotated_label_height_cm(
        labels = term_levels_display,
        font_size = term_label_fontsize,
        min_cm = 4.8,
        max_cm = max_cm,
        extra_cm = 0.10
    )
    list(
        term_levels_display = term_levels_display,
        term_label_fontsize = term_label_fontsize,
        enrichment_colname_max_cm = enrichment_colname_max_cm
    )
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' Per-row hit flags, per-column hit flags and the line color of each term
#' column (color of the first module with a hit).
#' @noRd
.hc_fe_term_line_colors <- function(enrich_mat, row_color_by_name) {
    row_has_hits <- base::rowSums(!base::is.na(enrich_mat)) > 0
    row_has_hits_map <- stats::setNames(
        row_has_hits,
        base::rownames(enrich_mat)
    )
    col_has_hits <- base::colSums(!base::is.na(enrich_mat)) > 0
    term_line_color <- base::rep("grey70", base::ncol(enrich_mat))
    base::names(term_line_color) <- base::colnames(enrich_mat)
    if (base::ncol(enrich_mat) > 0) {
        for (jj in base::seq_len(base::ncol(enrich_mat))) {
            hit_rows <- which(!base::is.na(enrich_mat[, jj]))
            if (base::length(hit_rows) == 0) {
                next
            }
            first_hit_row <- base::rownames(enrich_mat)[hit_rows[1]]
            row_col <- row_color_by_name[[first_hit_row]]
            if (!base::is.null(row_col) && !base::is.na(row_col)) {
                term_line_color[jj] <- row_col
            }
        }
    }
    list(
        row_has_hits_map = row_has_hits_map,
        col_has_hits = col_has_hits,
        term_line_color = term_line_color
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Module x term hit matrix and q-value matrix of one database.
#' @noRd
.hc_fe_single_db_hit_matrices <- function(
    ggplot_df,
    selected_rows,
    plot_cluster_order,
    heatmap_mat,
    cluster_order,
    term_levels
) {
    row_names_for_enrichment <- base::rownames(heatmap_mat)
    row_name_by_cluster <- stats::setNames(
        row_names_for_enrichment,
        cluster_order
    )
    row_color_by_name <- stats::setNames(
        cluster_order,
        row_names_for_enrichment
    )

    enrich_mat <- base::matrix(
        NA_real_,
        nrow = base::length(row_names_for_enrichment),
        ncol = base::length(term_levels),
        dimnames = list(row_names_for_enrichment, term_levels)
    )
    enrich_q_mat <- base::matrix(
        NA_real_,
        nrow = base::length(row_names_for_enrichment),
        ncol = base::length(term_levels),
        dimnames = list(row_names_for_enrichment, term_levels)
    )
    q_lookup <- list()
    for (cl in plot_cluster_order) {
        cl_res <- selected_rows[[cl]]
        if (base::is.null(cl_res) || base::nrow(cl_res) == 0) {
            next
        }
        cl_res <- cl_res[, c("Description", "qvalue"), drop = FALSE]
        q_lookup[[cl]] <- stats::setNames(cl_res$qvalue, cl_res$Description)
    }
    for (r in base::seq_len(base::nrow(ggplot_df))) {
        cl <- base::as.character(ggplot_df$cluster[r])
        tr <- base::as.character(ggplot_df$terms[r])
        rn <- row_name_by_cluster[[cl]]
        if (!base::is.null(rn) &&
            !base::is.na(rn) &&
            rn %in% base::rownames(enrich_mat) &&
            tr %in% base::colnames(enrich_mat)) {
            enrich_mat[rn, tr] <- 1
            qv <- NA_real_
            if (!base::is.null(q_lookup[[cl]]) &&
                tr %in% base::names(q_lookup[[cl]])) {
                qv <- q_lookup[[cl]][[tr]]
            }
            enrich_q_mat[rn, tr] <- qv
        }
    }
    part <- .hc_fe_term_line_colors(enrich_mat, row_color_by_name)
    list(
        row_color_by_name = row_color_by_name,
        enrich_mat = enrich_mat,
        enrich_q_mat = enrich_q_mat,
        row_has_hits_map = part$row_has_hits_map,
        col_has_hits = part$col_has_hits,
        term_line_color = part$term_line_color
    )
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' Legend for the dot sizes (enrichment significance).
#' @noRd
.hc_fe_significance_legend <- function(
    qval,
    q_to_sig_score,
    overall_plot_scale,
    label_fontsize,
    legend_fontsize
) {
    # The legend graphics are closures of this frame; force all arguments so
    # that they do not keep promises to the caller's frame.
    base::force(qval)
    base::force(q_to_sig_score)
    base::force(overall_plot_scale)
    base::force(label_fontsize)
    base::force(legend_fontsize)
    q_legend_breaks <- base::c(qval, qval / 5, qval / 25)
    q_legend_breaks[q_legend_breaks <= 0] <- qval
    # Keep legend in low -> high significance direction.
    q_legend_breaks <- base::sort(
        base::unique(q_legend_breaks),
        decreasing = TRUE
    )
    q_legend_breaks <- q_legend_breaks[q_legend_breaks <= qval]
    if (base::length(q_legend_breaks) == 0) {
        q_legend_breaks <- qval
    }
    sig_scores <- base::vapply(
        q_legend_breaks,
        q_to_sig_score,
        FUN.VALUE = base::numeric(1)
    )
    sig_sizes_mm <- (2.8 + (2.6 * sig_scores)) * overall_plot_scale
    sig_level_names <- if (base::length(q_legend_breaks) == 1) {
        "Low"
    } else if (base::length(q_legend_breaks) == 2) {
        c("Low", "High")
    } else if (base::length(q_legend_breaks) == 3) {
        c("Low", "Medium", "High")
    } else {
        base::c(
            "Low",
            "Medium",
            "High",
            base::rep("Very high", base::length(q_legend_breaks) - 3)
        )
    }
    sig_labels <- base::paste0(
        sig_level_names,
        "\n(q <= ",
        format(q_legend_breaks, digits = 2, scientific = TRUE),
        ")"
    )
    sig_legend_graphics <- base::lapply(sig_sizes_mm, function(sz) {
        force(sz)
        function(x, y, w, h) {
            grid::grid.points(
                x = x,
                y = y,
                pch = 16,
                size = grid::unit(sz * 0.66, "mm"),
                gp = grid::gpar(col = "grey30")
            )
        }
    })
    # Match enrichment-significance legend text size to module labels (M1,
    # M2, ...).
    sig_legend_label_fontsize <- base::max(5.2, label_fontsize * 0.88)
    sig_legend_title_fontsize <- base::max(
        sig_legend_label_fontsize,
        label_fontsize * 0.94 + 0.6
    )
    if (!base::is.null(legend_fontsize)) {
        sig_legend_label_fontsize <- base::as.numeric(legend_fontsize)
        sig_legend_title_fontsize <- base::as.numeric(legend_fontsize) + 0.8
    }
    sig_legend <- ComplexHeatmap::Legend(
        title = "Enrichment\nsignificance",
        labels = sig_labels,
        labels_gp = grid::gpar(
            fontsize = sig_legend_label_fontsize,
            col = "grey20"
        ),
        title_gp = grid::gpar(
            fontsize = sig_legend_title_fontsize,
            fontface = "bold",
            col = "grey20"
        ),
        graphics = sig_legend_graphics,
        gap = grid::unit(0.8, "mm")
    )
    sig_legend
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' Body width (mm) of an enrichment panel with `n_enrich_cols` term columns.
#' @noRd
.hc_fe_enrichment_body_width <- function(
    n_enrich_cols,
    term_levels_display,
    enrichment_column_spacing_scale,
    wrap_width_factor,
    overall_plot_scale,
    enrichment_panel_compact_scale
) {
    enrich_cell_w_mm_base <- if (n_enrich_cols <= 8) {
        8.2
    } else if (n_enrich_cols <= 14) {
        7.0
    } else if (n_enrich_cols <= 22) {
        6.0
    } else {
        5.2
    }
    enrich_cell_w_mm <- enrich_cell_w_mm_base *
        enrichment_column_spacing_scale
    enrich_cell_w_mm <- base::max(2.8, base::min(9.0, enrich_cell_w_mm))
    enrich_cell_w_mm <- enrich_cell_w_mm * wrap_width_factor(
        term_levels_display
    )
    enrich_cell_w_mm <- base::max(2.8, base::min(18.0, enrich_cell_w_mm))
    enrich_cell_w_mm <- enrich_cell_w_mm * overall_plot_scale
    enrich_cell_w_mm <- enrich_cell_w_mm * enrichment_panel_compact_scale
    enrichment_body_w_mm <- base::max(24, n_enrich_cols * enrich_cell_w_mm)
    enrichment_body_w_mm
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' `cell_fun` of an enrichment panel: module lines, term lines and dots
#' sized by significance.
#' @noRd
.hc_fe_enrichment_cell_fun <- function(
    enrich_mat,
    enrich_q_mat,
    enrichment_vertical_line_mode,
    col_has_hits,
    term_line_color,
    row_color_by_name,
    row_has_hits_map,
    lwd_row,
    lwd_vertical,
    q_to_sig_score,
    overall_plot_scale
) {
    # The returned function is a closure of this frame and is stored with the
    # panel; force all arguments so that it does not keep promises to the
    # caller's frame.
    base::force(enrich_mat)
    base::force(enrich_q_mat)
    base::force(enrichment_vertical_line_mode)
    base::force(col_has_hits)
    base::force(term_line_color)
    base::force(row_color_by_name)
    base::force(row_has_hits_map)
    base::force(lwd_row)
    base::force(lwd_vertical)
    base::force(q_to_sig_score)
    base::force(overall_plot_scale)
    function(j, i, x, y, w, h, fill) {
        if (enrichment_vertical_line_mode == "full" &&
            i == 1 &&
            isTRUE(col_has_hits[j])) {
            grid::grid.lines(
                x = base::c(x, x),
                y = base::c(grid::unit(0, "npc"), grid::unit(1, "npc")),
                gp = grid::gpar(
                    col = term_line_color[j],
                    lwd = lwd_vertical,
                    alpha = 0.4
                )
            )
        }
        row_name <- base::rownames(enrich_mat)[i]
        row_col <- row_color_by_name[[row_name]]
        row_has_hit <- row_has_hits_map[[row_name]]
        if (base::is.null(row_has_hit) || isFALSE(row_has_hit)) {
            row_col <- "grey75"
            line_alpha <- 0.35
        } else {
            if (base::is.null(row_col) || base::is.na(row_col)) {
                row_col <- "grey70"
            }
            line_alpha <- 0.5
        }
        grid::grid.lines(
            x = base::c(x - w * 0.5, x + w * 0.5),
            y = base::c(y, y),
            gp = grid::gpar(
                col = row_col,
                lwd = lwd_row,
                alpha = line_alpha
            )
        )
        if (!base::is.na(enrich_mat[i, j])) {
            qv <- enrich_q_mat[i, j]
            sig_score <- q_to_sig_score(qv)
            point_size_mm <- (2.8 + (2.6 * sig_score)) * overall_plot_scale
            if (enrichment_vertical_line_mode == "to_term") {
                grid::grid.lines(
                    x = base::c(x, x),
                    y = base::c(y, grid::unit(0, "npc")),
                    gp = grid::gpar(
                        col = row_col,
                        lwd = lwd_vertical,
                        alpha = 0.42
                    )
                )
            }
            grid::grid.points(
                x = x,
                y = y,
                pch = 16,
                size = grid::unit(point_size_mm, "mm"),
                gp = grid::gpar(col = row_col, alpha = 0.92)
            )
        }
    }
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' Enrichment panel heatmap without column split (single database and mixed
#' all-database panels).
#' @noRd
.hc_fe_enrichment_panel_heatmap <- function(
    enrich_mat,
    name,
    term_levels_display,
    term_label_fontsize,
    enrichment_colname_max_cm,
    enrichment_body_w_mm,
    hc_body_h_mm,
    cell_fun
) {
    ComplexHeatmap::Heatmap(
        enrich_mat,
        name = name,
        col = c("1" = "white"),
        na_col = "white",
        show_heatmap_legend = FALSE,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        border = FALSE,
        show_row_names = FALSE,
        show_column_names = TRUE,
        column_names_rot = 90,
        column_labels = term_levels_display,
        column_names_gp = grid::gpar(fontsize = term_label_fontsize),
        column_names_max_height = grid::unit(
            enrichment_colname_max_cm,
            "cm"
        ),
        width = grid::unit(enrichment_body_w_mm, "mm"),
        height = grid::unit(hc_body_h_mm, "mm"),
        rect_gp = grid::gpar(col = NA),
        cell_fun = cell_fun
    )
}

#' Helper of .hc_fe_one_gene_set() and .hc_fe_combined_panels()
#'
#' PDF page size (inches) of a panel figure; limits and extra space differ
#' between single-database and all-database panels.
#' @noRd
.hc_fe_panel_pdf_dims <- function(
    hc_body_h_mm,
    hc_body_w_mm,
    enrichment_colname_max_cm,
    enrichment_body_w_mm,
    sig_legend_width_mm,
    module_box_width_cm,
    heatmap_show_gene_counts,
    overall_plot_scale,
    height_limits,
    height_extra_mm,
    width_limits,
    width_extra_mm
) {
    pdf_height <- base::max(
        height_limits[1],
        base::min(
            height_limits[2],
            (
                hc_body_h_mm +
                    base::max(20, enrichment_colname_max_cm * 10) +
                    height_extra_mm
            ) / 25.4
        )
    )
    hc_annotation_extra_mm <- (module_box_width_cm * 10) +
        (if (heatmap_show_gene_counts) {
            14 * overall_plot_scale
        } else {
            2
        }) +
        (2 * overall_plot_scale)
    pdf_width <- base::max(
        width_limits[1],
        base::min(
            width_limits[2],
            (
                hc_body_w_mm +
                    hc_annotation_extra_mm +
                    enrichment_body_w_mm +
                    sig_legend_width_mm +
                    width_extra_mm
            ) / 25.4
        )
    )
    list(
        pdf_width = pdf_width,
        pdf_height = pdf_height
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Draws a single-database panel with legends, body border and title.
#' @noRd
.hc_fe_draw_with_body_borders <- function(
    ht_obj,
    sig_legend,
    panel_border_gp,
    overall_plot_scale,
    font_title,
    panel_title = NULL,
    panel_title_target = "enrichment",
    panel_title_slice = 1L,
    ...
) {
    drawn_ht <- ComplexHeatmap::draw(
        ht_obj,
        newpage = TRUE,
        merge_legends = TRUE,
        annotation_legend_list = list(sig_legend),
        annotation_legend_side = "right",
        heatmap_legend_side = "right",
        show_annotation_legend = TRUE,
        show_heatmap_legend = TRUE,
        ...
    )
    border_targets <- base::unique(
        base::c("enrichment", panel_title_target)
    )
    for (nm in border_targets) {
        try(
            ComplexHeatmap::decorate_heatmap_body(nm, {
                # Draw border slightly inset so PDF viewport clipping
                # does not trim the top edge.
                grid::grid.rect(
                    x = grid::unit(0.5, "npc"),
                    y = grid::unit(0.5, "npc"),
                    width = grid::unit(0.996, "npc"),
                    height = grid::unit(0.996, "npc"),
                    gp = panel_border_gp
                )
            }),
            silent = TRUE
        )
    }
    if (!base::is.null(panel_title) &&
        base::is.character(panel_title) &&
        base::length(panel_title) == 1 &&
        !base::is.na(panel_title) &&
        base::nzchar(panel_title)) {
        panel_title_slice <- .hc_first_numeric_value(
            .hc_as_integer_safely(panel_title_slice)
        )
        if (!base::is.finite(panel_title_slice) ||
            panel_title_slice < 1) {
            panel_title_slice <- 1L
        }
        try(
            ComplexHeatmap::decorate_heatmap_body(panel_title_target,
                slice = panel_title_slice,
                {
                    grid::grid.text(
                        label = panel_title,
                        x = grid::unit(0.5, "npc"),
                        y = grid::unit(1, "npc") + grid::unit(
                            2.8 * overall_plot_scale,
                            "mm"
                        ),
                        just = c("center", "bottom"),
                        gp = grid::gpar(
                            fontsize = font_title,
                            fontface = "bold"
                        )
                    )
                }
            ),
            silent = TRUE
        )
    }
    invisible(drawn_ht)
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Builds, exports (PDF/PNG) and draws the panel of one database.
#' @noRd
.hc_fe_single_db_panel <- function(
    ggplot_df,
    selected_summary,
    selected_rows,
    plot_cluster_order,
    cluster_order,
    interleaved_mixed_term_order,
    maybe_wrap_labels,
    visual_max_label_chars,
    compute_term_label_fontsize,
    enrichment_label_fontsize,
    estimate_rotated_label_height_cm,
    heatmap_mat,
    qval,
    q_to_sig_score,
    overall_plot_scale,
    label_fontsize,
    legend_fontsize,
    enrichment_column_spacing_scale,
    wrap_width_factor,
    enrichment_panel_compact_scale,
    enrichment_line_width_scale,
    hc_body_h_mm,
    enrichment_vertical_line_mode,
    heatmap_side,
    hc_ht,
    shared_heatmap_line_lwd,
    font_title,
    module_box_width_cm,
    heatmap_show_gene_counts,
    hc_body_w_mm,
    resolve_pdf_device_dim,
    pdf_width_input,
    pdf_height_input,
    pdf_pointsize,
    panel_file,
    i_title
) {
    part <- .hc_fe_single_db_term_levels(
        ggplot_df = ggplot_df,
        selected_summary = selected_summary,
        plot_cluster_order = plot_cluster_order,
        cluster_order = cluster_order,
        interleaved_mixed_term_order = interleaved_mixed_term_order
    )
    ggplot_df <- part$ggplot_df
    term_levels <- part$term_levels
    part <- NULL
    part <- .hc_fe_term_label_layout(
        term_levels = term_levels,
        maybe_wrap_labels = maybe_wrap_labels,
        visual_max_label_chars = visual_max_label_chars,
        compute_term_label_fontsize = compute_term_label_fontsize,
        enrichment_label_fontsize = enrichment_label_fontsize,
        estimate_rotated_label_height_cm = estimate_rotated_label_height_cm,
        max_cm = 11.0
    )
    term_levels_display <- part$term_levels_display
    term_label_fontsize <- part$term_label_fontsize
    enrichment_colname_max_cm <- part$enrichment_colname_max_cm
    part <- NULL
    part <- .hc_fe_single_db_hit_matrices(
        ggplot_df = ggplot_df,
        selected_rows = selected_rows,
        plot_cluster_order = plot_cluster_order,
        heatmap_mat = heatmap_mat,
        cluster_order = cluster_order,
        term_levels = term_levels
    )
    row_color_by_name <- part$row_color_by_name
    enrich_mat <- part$enrich_mat
    enrich_q_mat <- part$enrich_q_mat
    row_has_hits_map <- part$row_has_hits_map
    col_has_hits <- part$col_has_hits
    term_line_color <- part$term_line_color
    part <- NULL
    sig_legend <- .hc_fe_significance_legend(
        qval = qval,
        q_to_sig_score = q_to_sig_score,
        overall_plot_scale = overall_plot_scale,
        label_fontsize = label_fontsize,
        legend_fontsize = legend_fontsize
    )
    enrichment_body_w_mm <- .hc_fe_enrichment_body_width(
        n_enrich_cols = base::ncol(enrich_mat),
        term_levels_display = term_levels_display,
        enrichment_column_spacing_scale = enrichment_column_spacing_scale,
        wrap_width_factor = wrap_width_factor,
        overall_plot_scale = overall_plot_scale,
        enrichment_panel_compact_scale = enrichment_panel_compact_scale
    )
    line_width_scale <- base::max(
        0.2,
        base::min(4, enrichment_line_width_scale)
    )
    lwd_row <- 1.1 * line_width_scale
    lwd_vertical <- 0.9 * line_width_scale

    enrichment_ht <- .hc_fe_enrichment_panel_heatmap(
        enrich_mat = enrich_mat,
        name = "enrichment",
        term_levels_display = term_levels_display,
        term_label_fontsize = term_label_fontsize,
        enrichment_colname_max_cm = enrichment_colname_max_cm,
        enrichment_body_w_mm = enrichment_body_w_mm,
        hc_body_h_mm = hc_body_h_mm,
        cell_fun = .hc_fe_enrichment_cell_fun(
            enrich_mat = enrich_mat,
            enrich_q_mat = enrich_q_mat,
            enrichment_vertical_line_mode = enrichment_vertical_line_mode,
            col_has_hits = col_has_hits,
            term_line_color = term_line_color,
            row_color_by_name = row_color_by_name,
            row_has_hits_map = row_has_hits_map,
            lwd_row = lwd_row,
            lwd_vertical = lwd_vertical,
            q_to_sig_score = q_to_sig_score,
            overall_plot_scale = overall_plot_scale
        )
    )

    cp <- if (heatmap_side == "left") {
        hc_ht + enrichment_ht
    } else {
        enrichment_ht + hc_ht
    }
    panel_border_gp <- grid::gpar(
        col = "black",
        fill = NA,
        lwd = shared_heatmap_line_lwd
    )
    sig_legend_width_mm <- grid::convertWidth(
        grid::grobWidth(sig_legend@grob),
        "mm",
        valueOnly = TRUE
    )
    panel_title_default_offset_mm <- 2.8 * overall_plot_scale
    panel_title_top_padding_mm <- base::max(
        6 * overall_plot_scale,
        panel_title_default_offset_mm +
            (font_title * 25.4 / 72) +
            (2.0 * overall_plot_scale)
    )
    draw_padding_mm <- c(
        14 * overall_plot_scale,
        6 * overall_plot_scale,
        panel_title_top_padding_mm,
        base::max(22, sig_legend_width_mm + 20) * overall_plot_scale
    )
    draw_padding <- grid::unit(draw_padding_mm, "mm")
    part <- .hc_fe_panel_pdf_dims(
        hc_body_h_mm = hc_body_h_mm,
        hc_body_w_mm = hc_body_w_mm,
        enrichment_colname_max_cm = enrichment_colname_max_cm,
        enrichment_body_w_mm = enrichment_body_w_mm,
        sig_legend_width_mm = sig_legend_width_mm,
        module_box_width_cm = module_box_width_cm,
        heatmap_show_gene_counts = heatmap_show_gene_counts,
        overall_plot_scale = overall_plot_scale,
        height_limits = c(8.8, 24.0),
        height_extra_mm = 46,
        width_limits = c(10.0, 38.0),
        width_extra_mm = 42
    )
    pdf_width <- part$pdf_width
    pdf_height <- part$pdf_height
    part <- NULL

    panel_export_files <- .hc_export_single_page_plot(
        file = panel_file,
        width = resolve_pdf_device_dim(pdf_width_input, pdf_width),
        height = resolve_pdf_device_dim(pdf_height_input, pdf_height),
        pointsize = pdf_pointsize,
        res = 300,
        draw_fun = function() {
            .hc_fe_draw_with_body_borders(
                cp,
                sig_legend = sig_legend,
                panel_border_gp = panel_border_gp,
                overall_plot_scale = overall_plot_scale,
                font_title = font_title,
                panel_title = base::paste0(i_title, " enrichment"),
                panel_title_target = "enrichment",
                panel_title_slice = 1L,
                padding = draw_padding
            )
        }
    )
    cp_w_lgd <- .hc_fe_draw_with_body_borders(
        cp,
        sig_legend = sig_legend,
        panel_border_gp = panel_border_gp,
        overall_plot_scale = overall_plot_scale,
        font_title = font_title,
        panel_title = base::paste0(i_title, " enrichment"),
        panel_title_target = "enrichment",
        panel_title_slice = 1L,
        padding = draw_padding
    )
    list(
        row_color_by_name = row_color_by_name,
        enrichment_ht = enrichment_ht,
        cp_w_lgd = cp_w_lgd,
        panel_export_files = panel_export_files
    )
}

#' Helper of .hc_fe_one_gene_set()
#'
#' Result entry `top_<database>` of a database with a drawn panel.
#' @noRd
.hc_fe_single_db_output <- function(
    store_panel_objects,
    deep_clone,
    cp_w_lgd,
    enrichment_ht,
    hc_ht,
    module_label_map_current,
    top_enr_out,
    res,
    all_summary,
    selected_summary,
    significant_summary,
    panel_export_files
) {
    output <- list()
    if (identical(store_panel_objects, "always")) {
        output[["p"]] <- deep_clone(
            cp_w_lgd,
            context = "functional enrichment combined plot"
        )
        output[["enrichment_plot"]] <- deep_clone(
            enrichment_ht,
            context = "functional enrichment panel heatmap"
        )
        output[["hc_heatmap"]] <- deep_clone(
            hc_ht,
            context = "functional enrichment module heatmap"
        )
    } else {
        output[["p"]] <- NULL
        output[["enrichment_plot"]] <- NULL
        output[["hc_heatmap"]] <- NULL
    }
    output[["panel_objects_stored"]] <- identical(
        store_panel_objects,
        "always"
    )
    output[["panel_storage_mode"]] <- store_panel_objects
    output[["module_label_map"]] <- module_label_map_current
    output[["result"]] <- top_enr_out
    output[["enrichment"]] <- res
    output[["all_enrichments"]] <- all_summary
    output[["selected_enrichments"]] <- selected_summary
    output[["significant_enrichments"]] <- significant_summary
    output[["files"]] <- panel_export_files
    output
}

#' Enrichment, tables and panel for one gene-set database
#' Part of .hc_functional_enrichment_driver(); called once per database.
#' @noRd
.hc_fe_one_gene_set <- function(
    i,
    supplementary_data,
    clusters,
    cluster_info,
    padj,
    universe,
    module_label_map_current,
    qval,
    cluster_order,
    top,
    consistent_terms,
    normalize_enrichment_summary,
    all_summary_all_dbs,
    selected_summary_all_dbs,
    significant_summary_all_dbs,
    hcobject,
    build_enrichment_export,
    module_gene_list_tbl,
    interleaved_mixed_term_order,
    maybe_wrap_labels,
    visual_max_label_chars,
    compute_term_label_fontsize,
    enrichment_label_fontsize,
    estimate_rotated_label_height_cm,
    heatmap_mat,
    q_to_sig_score,
    overall_plot_scale,
    label_fontsize,
    legend_fontsize,
    enrichment_column_spacing_scale,
    wrap_width_factor,
    enrichment_panel_compact_scale,
    enrichment_line_width_scale,
    hc_body_h_mm,
    enrichment_vertical_line_mode,
    heatmap_side,
    hc_ht,
    shared_heatmap_line_lwd,
    font_title,
    module_box_width_cm,
    heatmap_show_gene_counts,
    hc_body_w_mm,
    resolve_pdf_device_dim,
    pdf_width_input,
    pdf_height_input,
    pdf_pointsize,
    store_panel_objects,
    deep_clone
) {
    on.exit(base::rm(hcobject), add = TRUE)
    i_title <- base::as.character(i)
    if (i_title %in% base::names(supplementary_data)) {
        plot_cluster_order <- cluster_order
        part <- .hc_fe_db_enrichment_tables(
            i_title = i_title,
            term2gene = supplementary_data[[i_title]],
            clusters = clusters,
            cluster_info = cluster_info,
            padj = padj,
            universe = universe,
            module_label_map_current = module_label_map_current,
            qval = qval,
            plot_cluster_order = plot_cluster_order,
            top = top,
            consistent_terms = consistent_terms,
            normalize_enrichment_summary = normalize_enrichment_summary
        )
        res <- part$res
        selected_rows <- part$selected_rows
        top_enr <- part$top_enr
        all_summary <- part$all_summary
        selected_summary <- part$selected_summary
        significant_summary <- part$significant_summary
        part <- NULL
        all_summary_all_dbs[[i_title]] <- all_summary
        selected_summary_all_dbs[[i_title]] <- selected_summary
        significant_summary_all_dbs[[i_title]] <- significant_summary
        out_prefix <- base::paste0(
            hcobject[["working_directory"]][["dir_output"]],
            hcobject[["global_settings"]][["save_folder"]]
        )
        xlsx_file <- base::paste0(out_prefix, "/Enrichment_", i_title, ".xlsx")

        if (base::length(top_enr) == 0) {
            hcobject <- .hc_fe_store_db_without_panel(
                hcobject = hcobject,
                i = i,
                result = base::data.frame(),
                res = res,
                all_summary = all_summary,
                selected_summary = selected_summary,
                significant_summary = significant_summary,
                xlsx_file = xlsx_file,
                build_enrichment_export = build_enrichment_export,
                top = top,
                module_gene_list_tbl = module_gene_list_tbl
            )
            warning(
                "No significant enriched terms found for database: ",
                i_title,
                ". Exported all enrichment terms to Excel."
            )
            return(
                base::mget(
                    c(
                        "all_summary_all_dbs",
                        "selected_summary_all_dbs",
                        "significant_summary_all_dbs",
                        "hcobject",
                        "row_color_by_name"
                    ),
                    ifnotfound = list(NULL)
                )
            )
        }

        part <- .hc_fe_top_term_tables(top_enr, plot_cluster_order)
        top_enr_out <- part$top_enr_out
        ggplot_df <- part$ggplot_df
        part <- NULL

        if (base::is.null(ggplot_df) || base::nrow(ggplot_df) == 0) {
            hcobject <- .hc_fe_store_db_without_panel(
                hcobject = hcobject,
                i = i,
                result = top_enr_out,
                res = res,
                all_summary = all_summary,
                selected_summary = selected_summary,
                significant_summary = significant_summary,
                xlsx_file = xlsx_file,
                build_enrichment_export = build_enrichment_export,
                top = top,
                module_gene_list_tbl = module_gene_list_tbl
            )
            return(
                base::mget(
                    c(
                        "all_summary_all_dbs",
                        "selected_summary_all_dbs",
                        "significant_summary_all_dbs",
                        "hcobject",
                        "row_color_by_name"
                    ),
                    ifnotfound = list(NULL)
                )
            )
        }

        part <- .hc_fe_single_db_panel(
            ggplot_df = ggplot_df,
            selected_summary = selected_summary,
            selected_rows = selected_rows,
            plot_cluster_order = plot_cluster_order,
            cluster_order = cluster_order,
            interleaved_mixed_term_order = interleaved_mixed_term_order,
            maybe_wrap_labels = maybe_wrap_labels,
            visual_max_label_chars = visual_max_label_chars,
            compute_term_label_fontsize = compute_term_label_fontsize,
            enrichment_label_fontsize = enrichment_label_fontsize,
            estimate_rotated_label_height_cm = estimate_rotated_label_height_cm,
            heatmap_mat = heatmap_mat,
            qval = qval,
            q_to_sig_score = q_to_sig_score,
            overall_plot_scale = overall_plot_scale,
            label_fontsize = label_fontsize,
            legend_fontsize = legend_fontsize,
            enrichment_column_spacing_scale = enrichment_column_spacing_scale,
            wrap_width_factor = wrap_width_factor,
            enrichment_panel_compact_scale = enrichment_panel_compact_scale,
            enrichment_line_width_scale = enrichment_line_width_scale,
            hc_body_h_mm = hc_body_h_mm,
            enrichment_vertical_line_mode = enrichment_vertical_line_mode,
            heatmap_side = heatmap_side,
            hc_ht = hc_ht,
            shared_heatmap_line_lwd = shared_heatmap_line_lwd,
            font_title = font_title,
            module_box_width_cm = module_box_width_cm,
            heatmap_show_gene_counts = heatmap_show_gene_counts,
            hc_body_w_mm = hc_body_w_mm,
            resolve_pdf_device_dim = resolve_pdf_device_dim,
            pdf_width_input = pdf_width_input,
            pdf_height_input = pdf_height_input,
            pdf_pointsize = pdf_pointsize,
            panel_file = base::paste0(
                out_prefix,
                "/Enrichment_",
                i_title,
                "_top_",
                top,
                ".pdf"
            ),
            i_title = i_title
        )
        row_color_by_name <- part$row_color_by_name
        enrichment_ht <- part$enrichment_ht
        cp_w_lgd <- part$cp_w_lgd
        panel_export_files <- part$panel_export_files
        part <- NULL

        .hc_fe_write_db_xlsx(
            file = xlsx_file,
            build_enrichment_export = build_enrichment_export,
            res = res,
            all_summary = all_summary,
            selected_summary = selected_summary,
            significant_summary = significant_summary,
            top = top,
            module_gene_list_tbl = module_gene_list_tbl
        )

        output <- .hc_fe_single_db_output(
            store_panel_objects = store_panel_objects,
            deep_clone = deep_clone,
            cp_w_lgd = cp_w_lgd,
            enrichment_ht = enrichment_ht,
            hc_ht = hc_ht,
            module_label_map_current = module_label_map_current,
            top_enr_out = top_enr_out,
            res = res,
            all_summary = all_summary,
            selected_summary = selected_summary,
            significant_summary = significant_summary,
            panel_export_files = panel_export_files
        )
        hcobject <- .hc_set_hcobject_slot(
            hcobject,
            c("satellite_outputs", "enrichments", base::paste0("top_", i)),
            output
        )
    } else {
        warning("invalid database: ", i, call. = FALSE)
    }
    # all_summary_all_dbs, selected_summary_all_dbs,
    # significant_summary_all_dbs, hcobject, row_color_by_name may not be set;
    # they are NULL then.
    base::mget(
        c(
            "all_summary_all_dbs",
            "selected_summary_all_dbs",
            "significant_summary_all_dbs",
            "hcobject",
            "row_color_by_name"
        ),
        ifnotfound = list(NULL)
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Keeps the plottable rows of the combined selection; when rows remain,
#' coerces the columns, sorts and adds `term_with_db` ("[database] term").
#' @noRd
.hc_fe_prepare_combined_plot_df <- function(
    combined_selected_summary,
    cluster_order
) {
    combined_plot_df <- combined_selected_summary
    combined_plot_df <- combined_plot_df[
        !base::is.na(combined_plot_df$cluster) &
            !base::is.na(combined_plot_df$term) &
            combined_plot_df$term != "" &
            combined_plot_df$cluster %in% cluster_order, ,
        drop = FALSE
    ]
    if (base::nrow(combined_plot_df) == 0) {
        return(combined_plot_df)
    }
    combined_plot_df$database <- base::as.character(
        combined_plot_df$database
    )
    combined_plot_df$cluster <- base::as.character(
        combined_plot_df$cluster
    )
    combined_plot_df$term <- base::as.character(combined_plot_df$term)
    combined_plot_df$rank <- .hc_as_numeric_safely(
        combined_plot_df$rank
    )
    combined_plot_df$qvalue <- .hc_as_numeric_safely(
        combined_plot_df$qvalue
    )

    combined_plot_df <- combined_plot_df[
        base::order(
            combined_plot_df$database,
            combined_plot_df$rank,
            combined_plot_df$cluster,
            combined_plot_df$term
        ), ,
        drop = FALSE
    ]
    combined_plot_df$term_with_db <- base::paste0(
        "[",
        combined_plot_df$database,
        "] ",
        combined_plot_df$term
    )
    combined_plot_df
}

#' Helper of .hc_fe_combined_panels()
#'
#' Term order, module x term hit matrix and q-value matrix (lowest q per
#' cell) of the all-database panel.
#' @noRd
.hc_fe_combined_hit_matrices <- function(
    combined_plot_df,
    cluster_order,
    interleaved_mixed_term_order,
    heatmap_mat
) {
    term_levels_all <- interleaved_mixed_term_order(
        plot_df = combined_plot_df,
        cluster_levels = cluster_order
    )
    raw_term_levels_all <- base::unique(combined_plot_df$term_with_db)
    term_levels_all <- term_levels_all[
        term_levels_all %in% raw_term_levels_all
    ]
    term_levels_all <- base::c(
        term_levels_all,
        base::setdiff(raw_term_levels_all, term_levels_all)
    )
    row_names_for_enrichment <- base::rownames(heatmap_mat)
    row_name_by_cluster <- stats::setNames(
        row_names_for_enrichment,
        cluster_order
    )
    row_color_by_name <- stats::setNames(
        cluster_order,
        row_names_for_enrichment
    )
    enrich_mat_all <- base::matrix(
        NA_real_,
        nrow = base::length(row_names_for_enrichment),
        ncol = base::length(term_levels_all),
        dimnames = list(row_names_for_enrichment, term_levels_all)
    )
    enrich_q_mat_all <- base::matrix(
        NA_real_,
        nrow = base::length(row_names_for_enrichment),
        ncol = base::length(term_levels_all),
        dimnames = list(row_names_for_enrichment, term_levels_all)
    )

    for (r in base::seq_len(base::nrow(combined_plot_df))) {
        cl <- combined_plot_df$cluster[r]
        tr <- combined_plot_df$term_with_db[r]
        rn <- row_name_by_cluster[[cl]]
        if (!base::is.null(rn) &&
            !base::is.na(rn) &&
            rn %in% base::rownames(enrich_mat_all) &&
            tr %in% base::colnames(enrich_mat_all)) {
            enrich_mat_all[rn, tr] <- 1
            qv <- combined_plot_df$qvalue[r]
            cur_qv <- enrich_q_mat_all[rn, tr]
            if (base::is.na(cur_qv) ||
                (!base::is.na(qv) && qv < cur_qv)) {
                enrich_q_mat_all[rn, tr] <- qv
            }
        }
    }

    part <- .hc_fe_term_line_colors(enrich_mat_all, row_color_by_name)
    list(
        term_levels_all = term_levels_all,
        row_color_by_name = row_color_by_name,
        enrich_mat_all = enrich_mat_all,
        enrich_q_mat_all = enrich_q_mat_all,
        row_has_hits_map_all = part$row_has_hits_map,
        col_has_hits_all = part$col_has_hits,
        term_line_color_all = part$term_line_color
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Database of each term column (column split of the all-database panel),
#' the slices that get a border and the slice that carries the title.
#' @noRd
.hc_fe_term_db_split <- function(combined_plot_df, enrich_mat_all) {
    term_db_map <- stats::setNames(
        combined_plot_df$database,
        combined_plot_df$term_with_db
    )
    term_db_levels <- base::as.character(
        term_db_map[base::colnames(enrich_mat_all)]
    )
    db_order <- base::unique(
        base::as.character(combined_plot_df$database)
    )
    term_db_levels <- base::factor(term_db_levels, levels = db_order)
    panel_border_slices_all <- base::seq_len(
        base::nlevels(term_db_levels)
    )
    all_db_title_slice <- base::max(
        1L,
        base::as.integer(
            base::ceiling(
                base::length(base::levels(term_db_levels)) / 2
            )
        )
    )
    list(
        term_db_levels = term_db_levels,
        panel_border_slices_all = panel_border_slices_all,
        all_db_title_slice = all_db_title_slice
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Enrichment panel heatmap of all databases, split by database.
#' @noRd
.hc_fe_all_db_enrichment_heatmap <- function(
    enrich_mat_all,
    term_levels_all_display,
    term_label_fontsize_all,
    enrichment_colname_max_cm_all,
    enrichment_body_w_mm_all,
    hc_body_h_mm,
    term_db_levels,
    db_header_fontsize,
    shared_heatmap_line_lwd,
    cell_fun
) {
    ComplexHeatmap::Heatmap(
        enrich_mat_all,
        name = "enrichment_all",
        col = c("1" = "white"),
        na_col = "white",
        show_heatmap_legend = FALSE,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        border = TRUE,
        border_gp = grid::gpar(
            col = "black",
            lwd = shared_heatmap_line_lwd
        ),
        show_row_names = FALSE,
        show_column_names = TRUE,
        column_names_rot = 90,
        column_labels = term_levels_all_display,
        column_names_gp = grid::gpar(
            fontsize = term_label_fontsize_all
        ),
        column_names_max_height = grid::unit(
            enrichment_colname_max_cm_all,
            "cm"
        ),
        width = grid::unit(enrichment_body_w_mm_all, "mm"),
        height = grid::unit(hc_body_h_mm, "mm"),
        column_split = term_db_levels,
        column_title_gp = grid::gpar(
            fontsize = db_header_fontsize,
            fontface = "bold"
        ),
        rect_gp = grid::gpar(col = NA),
        cell_fun = cell_fun
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Legend width, title offsets and draw padding of the all-database panels.
#' @noRd
.hc_fe_combined_panel_padding <- function(
    sig_legend_all,
    overall_plot_scale,
    db_header_fontsize,
    font_title
) {
    sig_legend_width_mm_all <- grid::convertWidth(
        grid::grobWidth(sig_legend_all@grob),
        "mm",
        valueOnly = TRUE
    )
    panel_title_default_offset_mm_all <- 2.8 * overall_plot_scale
    db_header_height_mm_all <- db_header_fontsize * 25.4 / 72
    panel_title_height_mm_all <- font_title * 25.4 / 72
    panel_title_header_offset_mm_all <- base::max(
        panel_title_default_offset_mm_all,
        db_header_height_mm_all + (4.2 * overall_plot_scale)
    )
    panel_title_top_padding_mm_all <- base::max(
        6 * overall_plot_scale,
        panel_title_header_offset_mm_all +
            panel_title_height_mm_all +
            (2.0 * overall_plot_scale)
    )
    draw_padding_mm_all <- c(
        16 * overall_plot_scale,
        6 * overall_plot_scale,
        panel_title_top_padding_mm_all,
        base::max(22, sig_legend_width_mm_all + 20) * overall_plot_scale
    )
    draw_padding_all <- grid::unit(draw_padding_mm_all, "mm")
    list(
        sig_legend_width_mm_all = sig_legend_width_mm_all,
        panel_title_default_offset_mm_all = panel_title_default_offset_mm_all,
        panel_title_header_offset_mm_all = panel_title_header_offset_mm_all,
        draw_padding_all = draw_padding_all
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Draws an all-database panel with legends, per-slice body borders and
#' title.
#' @noRd
.hc_fe_draw_with_body_borders_all <- function(
    ht_obj,
    sig_legend_all,
    panel_border_gp_all,
    panel_title_default_offset_mm_all,
    font_title,
    panel_title = NULL,
    panel_title_target = "enrichment_all",
    panel_title_slice = 1L,
    panel_border_slices = NULL,
    panel_title_offset_mm = panel_title_default_offset_mm_all,
    ...
) {
    drawn_ht <- ComplexHeatmap::draw(
        ht_obj,
        newpage = TRUE,
        merge_legends = TRUE,
        annotation_legend_list = list(sig_legend_all),
        annotation_legend_side = "right",
        heatmap_legend_side = "right",
        show_annotation_legend = TRUE,
        show_heatmap_legend = TRUE,
        ...
    )
    border_targets <- if (base::is.null(panel_border_slices) ||
        base::length(panel_border_slices) == 0) {
        base::unique(base::c("enrichment_all", panel_title_target))
    } else {
        base::character(0)
    }
    slices_use <- panel_border_slices
    if (base::is.null(slices_use) ||
        base::length(slices_use) == 0) {
        slices_use <- 1L
    }
    slices_use <- .hc_as_integer_safely(slices_use)
    slices_use <- base::unique(
        slices_use[base::is.finite(slices_use) & slices_use >= 1L]
    )
    if (base::length(slices_use) == 0) {
        slices_use <- 1L
    }
    first_slice_use <- base::min(slices_use)
    last_slice_use <- base::max(slices_use)
    for (nm in border_targets) {
        for (slice_idx in slices_use) {
            try(
                ComplexHeatmap::decorate_heatmap_body(nm,
                    slice = slice_idx,
                    {
                        grid::grid.lines(
                            x = base::c(
                                grid::unit(0, "npc"),
                                grid::unit(1, "npc")
                            ),
                            y = base::c(
                                grid::unit(1, "npc"),
                                grid::unit(1, "npc")
                            ),
                            gp = panel_border_gp_all
                        )
                        grid::grid.lines(
                            x = base::c(
                                grid::unit(0, "npc"),
                                grid::unit(1, "npc")
                            ),
                            y = base::c(
                                grid::unit(0, "npc"),
                                grid::unit(0, "npc")
                            ),
                            gp = panel_border_gp_all
                        )
                        if (identical(slice_idx, first_slice_use)) {
                            grid::grid.lines(
                                x = base::c(
                                    grid::unit(0, "npc"),
                                    grid::unit(0, "npc")
                                ),
                                y = base::c(
                                    grid::unit(0, "npc"),
                                    grid::unit(1, "npc")
                                ),
                                gp = panel_border_gp_all
                            )
                        }
                        if (identical(slice_idx, last_slice_use)) {
                            grid::grid.lines(
                                x = base::c(
                                    grid::unit(1, "npc"),
                                    grid::unit(1, "npc")
                                ),
                                y = base::c(
                                    grid::unit(0, "npc"),
                                    grid::unit(1, "npc")
                                ),
                                gp = panel_border_gp_all
                            )
                        }
                    }
                ),
                silent = TRUE
            )
        }
    }
    if (!base::is.null(panel_title) &&
        base::is.character(panel_title) &&
        base::length(panel_title) == 1 &&
        !base::is.na(panel_title) &&
        base::nzchar(panel_title)) {
        panel_title_slice <- .hc_first_numeric_value(
            .hc_as_integer_safely(panel_title_slice)
        )
        if (!base::is.finite(panel_title_slice) ||
            panel_title_slice < 1) {
            panel_title_slice <- 1L
        }
        panel_title_offset_mm <- .hc_first_numeric_value(
            panel_title_offset_mm
        )
        if (!base::is.finite(panel_title_offset_mm) ||
            panel_title_offset_mm <= 0) {
            panel_title_offset_mm <- panel_title_default_offset_mm_all
        }
        try(
            ComplexHeatmap::decorate_heatmap_body(panel_title_target,
                slice = panel_title_slice,
                {
                    grid::grid.text(
                        label = panel_title,
                        x = grid::unit(0.5, "npc"),
                        y = grid::unit(1, "npc") + grid::unit(
                            panel_title_offset_mm,
                            "mm"
                        ),
                        just = c("center", "bottom"),
                        gp = grid::gpar(
                            fontsize = font_title,
                            fontface = "bold"
                        )
                    )
                }
            ),
            silent = TRUE
        )
    }
    invisible(drawn_ht)
}

#' Helper of .hc_fe_combined_panels()
#'
#' Result entry `top_all_dbs` / `top_all_dbs_mixed`; `contexts` are the
#' deep-clone contexts of the combined plot, the enrichment panel and the
#' module heatmap.
#' @noRd
.hc_fe_combined_panel_entry <- function(
    store_panel_objects,
    deep_clone,
    p,
    enrichment_plot,
    hc_heatmap,
    contexts,
    module_label_map_current,
    result,
    files
) {
    if (identical(store_panel_objects, "always")) {
        list(
            p = deep_clone(
                p,
                context = contexts[[1]]
            ),
            enrichment_plot = deep_clone(
                enrichment_plot,
                context = contexts[[2]]
            ),
            hc_heatmap = deep_clone(
                hc_heatmap,
                context = contexts[[3]]
            ),
            panel_objects_stored = TRUE,
            panel_storage_mode = store_panel_objects,
            module_label_map = module_label_map_current,
            result = result,
            files = files
        )
    } else {
        list(
            p = NULL,
            enrichment_plot = NULL,
            hc_heatmap = NULL,
            panel_objects_stored = FALSE,
            panel_storage_mode = store_panel_objects,
            module_label_map = module_label_map_current,
            result = result,
            files = files
        )
    }
}

#' Helper of .hc_fe_combined_panels()
#'
#' Builds, exports (PDF/PNG) and draws the all-database panel (terms grouped
#' by database). Also returns the matrices, legend and layout values that the
#' mixed panel reuses.
#' @noRd
.hc_fe_all_db_panel <- function(
    combined_plot_df,
    cluster_order,
    interleaved_mixed_term_order,
    heatmap_mat,
    maybe_wrap_labels,
    visual_max_label_chars,
    compute_term_label_fontsize,
    enrichment_label_fontsize,
    estimate_rotated_label_height_cm,
    qval,
    q_to_sig_score,
    overall_plot_scale,
    label_fontsize,
    legend_fontsize,
    enrichment_column_spacing_scale,
    wrap_width_factor,
    enrichment_panel_compact_scale,
    enrichment_line_width_scale,
    shared_heatmap_line_lwd,
    hc_body_h_mm,
    db_header_fontsize,
    enrichment_vertical_line_mode,
    heatmap_side,
    hc_ht,
    font_title,
    module_box_width_cm,
    heatmap_show_gene_counts,
    hc_body_w_mm,
    resolve_pdf_device_dim,
    pdf_width_input,
    pdf_height_input,
    pdf_pointsize,
    panel_file
) {
    part <- .hc_fe_combined_hit_matrices(
        combined_plot_df = combined_plot_df,
        cluster_order = cluster_order,
        interleaved_mixed_term_order = interleaved_mixed_term_order,
        heatmap_mat = heatmap_mat
    )
    term_levels_all <- part$term_levels_all
    row_color_by_name <- part$row_color_by_name
    enrich_mat_all <- part$enrich_mat_all
    enrich_q_mat_all <- part$enrich_q_mat_all
    row_has_hits_map_all <- part$row_has_hits_map_all
    col_has_hits_all <- part$col_has_hits_all
    term_line_color_all <- part$term_line_color_all
    part <- NULL

    part <- .hc_fe_term_label_layout(
        term_levels = term_levels_all,
        maybe_wrap_labels = maybe_wrap_labels,
        visual_max_label_chars = visual_max_label_chars,
        compute_term_label_fontsize = compute_term_label_fontsize,
        enrichment_label_fontsize = enrichment_label_fontsize,
        estimate_rotated_label_height_cm = estimate_rotated_label_height_cm,
        max_cm = 11.2
    )
    term_levels_all_display <- part$term_levels_display
    term_label_fontsize_all <- part$term_label_fontsize
    enrichment_colname_max_cm_all <- part$enrichment_colname_max_cm
    part <- NULL

    sig_legend_all <- .hc_fe_significance_legend(
        qval = qval,
        q_to_sig_score = q_to_sig_score,
        overall_plot_scale = overall_plot_scale,
        label_fontsize = label_fontsize,
        legend_fontsize = legend_fontsize
    )

    enrichment_body_w_mm_all <- .hc_fe_enrichment_body_width(
        n_enrich_cols = base::ncol(enrich_mat_all),
        term_levels_display = term_levels_all_display,
        enrichment_column_spacing_scale = enrichment_column_spacing_scale,
        wrap_width_factor = wrap_width_factor,
        overall_plot_scale = overall_plot_scale,
        enrichment_panel_compact_scale = enrichment_panel_compact_scale
    )
    line_width_scale_all <- base::max(
        0.2,
        base::min(4, enrichment_line_width_scale)
    )
    lwd_row_all <- 1.1 * line_width_scale_all
    lwd_vertical_all <- 0.9 * line_width_scale_all

    part <- .hc_fe_term_db_split(combined_plot_df, enrich_mat_all)
    term_db_levels <- part$term_db_levels
    panel_border_slices_all <- part$panel_border_slices_all
    all_db_title_slice <- part$all_db_title_slice
    part <- NULL

    enrichment_ht_all <- .hc_fe_all_db_enrichment_heatmap(
        enrich_mat_all = enrich_mat_all,
        term_levels_all_display = term_levels_all_display,
        term_label_fontsize_all = term_label_fontsize_all,
        enrichment_colname_max_cm_all = enrichment_colname_max_cm_all,
        enrichment_body_w_mm_all = enrichment_body_w_mm_all,
        hc_body_h_mm = hc_body_h_mm,
        term_db_levels = term_db_levels,
        db_header_fontsize = db_header_fontsize,
        shared_heatmap_line_lwd = shared_heatmap_line_lwd,
        cell_fun = .hc_fe_enrichment_cell_fun(
            enrich_mat = enrich_mat_all,
            enrich_q_mat = enrich_q_mat_all,
            enrichment_vertical_line_mode = enrichment_vertical_line_mode,
            col_has_hits = col_has_hits_all,
            term_line_color = term_line_color_all,
            row_color_by_name = row_color_by_name,
            row_has_hits_map = row_has_hits_map_all,
            lwd_row = lwd_row_all,
            lwd_vertical = lwd_vertical_all,
            q_to_sig_score = q_to_sig_score,
            overall_plot_scale = overall_plot_scale
        )
    )

    cp_all <- if (heatmap_side == "left") {
        hc_ht + enrichment_ht_all
    } else {
        enrichment_ht_all + hc_ht
    }
    panel_border_gp_all <- grid::gpar(
        col = "black",
        fill = NA,
        lwd = shared_heatmap_line_lwd
    )
    part <- .hc_fe_combined_panel_padding(
        sig_legend_all = sig_legend_all,
        overall_plot_scale = overall_plot_scale,
        db_header_fontsize = db_header_fontsize,
        font_title = font_title
    )
    sig_legend_width_mm_all <- part$sig_legend_width_mm_all
    panel_title_default_offset_mm_all <- part$panel_title_default_offset_mm_all
    panel_title_header_offset_mm_all <- part$panel_title_header_offset_mm_all
    draw_padding_all <- part$draw_padding_all
    part <- NULL

    part <- .hc_fe_panel_pdf_dims(
        hc_body_h_mm = hc_body_h_mm,
        hc_body_w_mm = hc_body_w_mm,
        enrichment_colname_max_cm = enrichment_colname_max_cm_all,
        enrichment_body_w_mm = enrichment_body_w_mm_all,
        sig_legend_width_mm = sig_legend_width_mm_all,
        module_box_width_cm = module_box_width_cm,
        heatmap_show_gene_counts = heatmap_show_gene_counts,
        overall_plot_scale = overall_plot_scale,
        height_limits = c(9.2, 24.0),
        height_extra_mm = 54,
        width_limits = c(11.0, 42.0),
        width_extra_mm = 46
    )
    pdf_width_all <- part$pdf_width
    pdf_height_all <- part$pdf_height
    part <- NULL

    all_db_export_files <- .hc_export_single_page_plot(
        file = panel_file,
        width = resolve_pdf_device_dim(pdf_width_input, pdf_width_all),
        height = resolve_pdf_device_dim(
            pdf_height_input,
            pdf_height_all
        ),
        pointsize = pdf_pointsize,
        res = 300,
        draw_fun = function() {
            .hc_fe_draw_with_body_borders_all(
                cp_all,
                sig_legend_all = sig_legend_all,
                panel_border_gp_all = panel_border_gp_all,
                panel_title_default_offset_mm_all =
                    panel_title_default_offset_mm_all,
                font_title = font_title,
                panel_title = "Combined enrichment (all DBs)",
                panel_title_target = "enrichment_all",
                panel_title_slice = all_db_title_slice,
                panel_border_slices = panel_border_slices_all,
                panel_title_offset_mm = panel_title_header_offset_mm_all,
                padding = draw_padding_all
            )
        }
    )
    cp_all_w_lgd <- .hc_fe_draw_with_body_borders_all(
        cp_all,
        sig_legend_all = sig_legend_all,
        panel_border_gp_all = panel_border_gp_all,
        panel_title_default_offset_mm_all = panel_title_default_offset_mm_all,
        font_title = font_title,
        panel_title = "Combined enrichment (all DBs)",
        panel_title_target = "enrichment_all",
        panel_title_slice = all_db_title_slice,
        panel_border_slices = panel_border_slices_all,
        panel_title_offset_mm = panel_title_header_offset_mm_all,
        padding = draw_padding_all
    )
    list(
        row_color_by_name = row_color_by_name,
        cp_all_w_lgd = cp_all_w_lgd,
        enrichment_ht_all = enrichment_ht_all,
        all_db_export_files = all_db_export_files,
        enrich_mat_all = enrich_mat_all,
        enrich_q_mat_all = enrich_q_mat_all,
        row_has_hits_map_all = row_has_hits_map_all,
        term_line_color_all = term_line_color_all,
        lwd_row_all = lwd_row_all,
        lwd_vertical_all = lwd_vertical_all,
        sig_legend_all = sig_legend_all,
        sig_legend_width_mm_all = sig_legend_width_mm_all,
        panel_border_gp_all = panel_border_gp_all,
        panel_title_default_offset_mm_all = panel_title_default_offset_mm_all,
        draw_padding_all = draw_padding_all
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Builds, exports (PDF/PNG) and draws the mixed all-database panel (terms
#' of all databases interleaved).
#' @noRd
.hc_fe_all_db_mixed_panel <- function(
    combined_plot_df,
    cluster_order,
    interleaved_mixed_term_order,
    enrich_mat_all,
    enrich_q_mat_all,
    term_line_color_all,
    row_color_by_name,
    row_has_hits_map_all,
    lwd_row_all,
    lwd_vertical_all,
    sig_legend_all,
    sig_legend_width_mm_all,
    panel_border_gp_all,
    panel_title_default_offset_mm_all,
    draw_padding_all,
    maybe_wrap_labels,
    visual_max_label_chars,
    compute_term_label_fontsize,
    enrichment_label_fontsize,
    estimate_rotated_label_height_cm,
    q_to_sig_score,
    overall_plot_scale,
    enrichment_column_spacing_scale,
    wrap_width_factor,
    enrichment_panel_compact_scale,
    hc_body_h_mm,
    enrichment_vertical_line_mode,
    heatmap_side,
    hc_ht,
    font_title,
    module_box_width_cm,
    heatmap_show_gene_counts,
    hc_body_w_mm,
    resolve_pdf_device_dim,
    pdf_width_input,
    pdf_height_input,
    pdf_pointsize,
    panel_file
) {
    # Additional mixed all-DB plot: keep terms interleaved across DBs.
    # This ordering lets GO/KEGG/Hallmark terms sit next to each other.
    term_levels_mixed <- interleaved_mixed_term_order(
        plot_df = combined_plot_df,
        cluster_levels = cluster_order
    )
    term_levels_mixed <- term_levels_mixed[
        term_levels_mixed %in% base::colnames(enrich_mat_all)
    ]
    term_levels_mixed <- base::c(
        term_levels_mixed,
        base::setdiff(base::colnames(enrich_mat_all), term_levels_mixed)
    )
    enrich_mat_all_mixed <- enrich_mat_all[, term_levels_mixed, drop = FALSE]
    enrich_q_mat_all_mixed <- enrich_q_mat_all[,
        term_levels_mixed,
        drop = FALSE
    ]
    col_has_hits_all_mixed <- base::colSums(
        !base::is.na(enrich_mat_all_mixed)
    ) > 0
    term_line_color_all_mixed <- term_line_color_all[term_levels_mixed]

    part <- .hc_fe_term_label_layout(
        term_levels = term_levels_mixed,
        maybe_wrap_labels = maybe_wrap_labels,
        visual_max_label_chars = visual_max_label_chars,
        compute_term_label_fontsize = compute_term_label_fontsize,
        enrichment_label_fontsize = enrichment_label_fontsize,
        estimate_rotated_label_height_cm = estimate_rotated_label_height_cm,
        max_cm = 11.2
    )
    term_levels_mixed_display <- part$term_levels_display
    term_label_fontsize_all_mixed <- part$term_label_fontsize
    enrichment_colname_max_cm_all_mixed <- part$enrichment_colname_max_cm
    part <- NULL
    enrichment_body_w_mm_all_mixed <- .hc_fe_enrichment_body_width(
        n_enrich_cols = base::ncol(enrich_mat_all_mixed),
        term_levels_display = term_levels_mixed_display,
        enrichment_column_spacing_scale = enrichment_column_spacing_scale,
        wrap_width_factor = wrap_width_factor,
        overall_plot_scale = overall_plot_scale,
        enrichment_panel_compact_scale = enrichment_panel_compact_scale
    )

    enrichment_ht_all_mixed <- .hc_fe_enrichment_panel_heatmap(
        enrich_mat = enrich_mat_all_mixed,
        name = "enrichment_all_mixed",
        term_levels_display = term_levels_mixed_display,
        term_label_fontsize = term_label_fontsize_all_mixed,
        enrichment_colname_max_cm = enrichment_colname_max_cm_all_mixed,
        enrichment_body_w_mm = enrichment_body_w_mm_all_mixed,
        hc_body_h_mm = hc_body_h_mm,
        cell_fun = .hc_fe_enrichment_cell_fun(
            enrich_mat = enrich_mat_all_mixed,
            enrich_q_mat = enrich_q_mat_all_mixed,
            enrichment_vertical_line_mode = enrichment_vertical_line_mode,
            col_has_hits = col_has_hits_all_mixed,
            term_line_color = term_line_color_all_mixed,
            row_color_by_name = row_color_by_name,
            row_has_hits_map = row_has_hits_map_all,
            lwd_row = lwd_row_all,
            lwd_vertical = lwd_vertical_all,
            q_to_sig_score = q_to_sig_score,
            overall_plot_scale = overall_plot_scale
        )
    )

    cp_all_mixed <- if (heatmap_side == "left") {
        hc_ht + enrichment_ht_all_mixed
    } else {
        enrichment_ht_all_mixed + hc_ht
    }
    part <- .hc_fe_panel_pdf_dims(
        hc_body_h_mm = hc_body_h_mm,
        hc_body_w_mm = hc_body_w_mm,
        enrichment_colname_max_cm = enrichment_colname_max_cm_all_mixed,
        enrichment_body_w_mm = enrichment_body_w_mm_all_mixed,
        sig_legend_width_mm = sig_legend_width_mm_all,
        module_box_width_cm = module_box_width_cm,
        heatmap_show_gene_counts = heatmap_show_gene_counts,
        overall_plot_scale = overall_plot_scale,
        height_limits = c(9.2, 24.0),
        height_extra_mm = 54,
        width_limits = c(11.5, 44.0),
        width_extra_mm = 48
    )
    pdf_width_all_mixed <- part$pdf_width
    pdf_height_all_mixed <- part$pdf_height
    part <- NULL

    all_db_mixed_export_files <- .hc_export_single_page_plot(
        file = panel_file,
        width = resolve_pdf_device_dim(
            pdf_width_input,
            pdf_width_all_mixed
        ),
        height = resolve_pdf_device_dim(
            pdf_height_input,
            pdf_height_all_mixed
        ),
        pointsize = pdf_pointsize,
        res = 300,
        draw_fun = function() {
            .hc_fe_draw_with_body_borders_all(
                cp_all_mixed,
                sig_legend_all = sig_legend_all,
                panel_border_gp_all = panel_border_gp_all,
                panel_title_default_offset_mm_all =
                    panel_title_default_offset_mm_all,
                font_title = font_title,
                panel_title = "Combined enrichment (all DBs, mixed)",
                panel_title_target = "enrichment_all_mixed",
                panel_title_slice = 1L,
                padding = draw_padding_all
            )
        }
    )
    cp_all_mixed_w_lgd <- .hc_fe_draw_with_body_borders_all(
        cp_all_mixed,
        sig_legend_all = sig_legend_all,
        panel_border_gp_all = panel_border_gp_all,
        panel_title_default_offset_mm_all = panel_title_default_offset_mm_all,
        font_title = font_title,
        panel_title = "Combined enrichment (all DBs, mixed)",
        panel_title_target = "enrichment_all_mixed",
        panel_title_slice = 1L,
        padding = draw_padding_all
    )
    list(
        cp_all_mixed_w_lgd = cp_all_mixed_w_lgd,
        enrichment_ht_all_mixed = enrichment_ht_all_mixed,
        all_db_mixed_export_files = all_db_mixed_export_files
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Writes the all-database selection workbook and the module gene list.
#' @noRd
.hc_fe_write_all_db_tables <- function(
    top,
    combined_all_summary,
    combined_significant_summary,
    combined_selected_summary,
    module_gene_list_tbl,
    module_label_map_current,
    out_prefix,
    split_history
) {
    top_all_sheet_name <- base::paste0("top_", top, "_enrichments_all_dbs")
    xlsx_tables_all_dbs <- list(
        all_enrichments_all_dbs = combined_all_summary,
        significant_enrichments_all_dbs = combined_significant_summary,
        module_gene_list = module_gene_list_tbl
    )
    xlsx_tables_all_dbs[[top_all_sheet_name]] <- combined_selected_summary
    .hc_write_xlsx_atomic(
        x = xlsx_tables_all_dbs,
        file = base::paste0(
            out_prefix,
            "/Enrichment_Selected_All_DBs.xlsx"
        ),
        overwrite = TRUE
    )
    .hc_write_xlsx_atomic(
        x = list(module_gene_list = module_gene_list_tbl),
        file = base::paste0(
            out_prefix,
            "/",
            .hc_module_gene_list_filename(
                module_label_map = module_label_map_current,
                split_history = split_history
            )
        ),
        overwrite = TRUE
    )
}

#' Helper of .hc_fe_combined_panels()
#'
#' Stores the all-database summary tables and the module gene list in the
#' object.
#' @noRd
.hc_fe_set_all_db_slots <- function(
    hcobject,
    combined_all_summary,
    combined_selected_summary,
    combined_significant_summary,
    module_gene_list_tbl
) {
    on.exit(base::rm(hcobject), add = TRUE)
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("satellite_outputs", "enrichments", "all_enrichments_all_dbs"),
        combined_all_summary
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("satellite_outputs", "enrichments", "selected_enrichments_all_dbs"),
        combined_selected_summary
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c(
            "satellite_outputs",
            "enrichments",
            "significant_enrichments_all_dbs"
        ),
        combined_significant_summary
    )
    hcobject <- .hc_set_hcobject_slot(
        hcobject,
        c("satellite_outputs", "module_gene_list"),
        module_gene_list_tbl
    )
    hcobject
}

#' Combined enrichment panels across all databases (top_all_dbs,
#' top_all_dbs_mixed)
#' Part of .hc_functional_enrichment_driver().
#' @noRd
.hc_fe_combined_panels <- function(
    combined_selected_summary,
    cluster_order,
    interleaved_mixed_term_order,
    heatmap_mat,
    maybe_wrap_labels,
    visual_max_label_chars,
    compute_term_label_fontsize,
    enrichment_label_fontsize,
    estimate_rotated_label_height_cm,
    qval,
    q_to_sig_score,
    overall_plot_scale,
    label_fontsize,
    legend_fontsize,
    enrichment_column_spacing_scale,
    wrap_width_factor,
    enrichment_panel_compact_scale,
    enrichment_line_width_scale,
    shared_heatmap_line_lwd,
    hc_body_h_mm,
    db_header_fontsize,
    enrichment_vertical_line_mode,
    heatmap_side,
    hc_ht,
    font_title,
    module_box_width_cm,
    heatmap_show_gene_counts,
    hc_body_w_mm,
    hcobject,
    top,
    resolve_pdf_device_dim,
    pdf_width_input,
    pdf_height_input,
    pdf_pointsize,
    store_panel_objects,
    deep_clone,
    module_label_map_current,
    combined_all_summary,
    combined_significant_summary,
    module_gene_list_tbl,
    row_color_by_name
) {
    on.exit(base::rm(hcobject), add = TRUE)
    out_prefix <- base::paste0(
        hcobject[["working_directory"]][["dir_output"]],
        hcobject[["global_settings"]][["save_folder"]]
    )
    if (base::nrow(combined_selected_summary) > 0) {
        combined_plot_df <- .hc_fe_prepare_combined_plot_df(
            combined_selected_summary,
            cluster_order
        )
        if (base::nrow(combined_plot_df) > 0) {
            part <- .hc_fe_all_db_panel(
                combined_plot_df = combined_plot_df,
                cluster_order = cluster_order,
                interleaved_mixed_term_order = interleaved_mixed_term_order,
                heatmap_mat = heatmap_mat,
                maybe_wrap_labels = maybe_wrap_labels,
                visual_max_label_chars = visual_max_label_chars,
                compute_term_label_fontsize = compute_term_label_fontsize,
                enrichment_label_fontsize = enrichment_label_fontsize,
                estimate_rotated_label_height_cm =
                    estimate_rotated_label_height_cm,
                qval = qval,
                q_to_sig_score = q_to_sig_score,
                overall_plot_scale = overall_plot_scale,
                label_fontsize = label_fontsize,
                legend_fontsize = legend_fontsize,
                enrichment_column_spacing_scale =
                    enrichment_column_spacing_scale,
                wrap_width_factor = wrap_width_factor,
                enrichment_panel_compact_scale = enrichment_panel_compact_scale,
                enrichment_line_width_scale = enrichment_line_width_scale,
                shared_heatmap_line_lwd = shared_heatmap_line_lwd,
                hc_body_h_mm = hc_body_h_mm,
                db_header_fontsize = db_header_fontsize,
                enrichment_vertical_line_mode = enrichment_vertical_line_mode,
                heatmap_side = heatmap_side,
                hc_ht = hc_ht,
                font_title = font_title,
                module_box_width_cm = module_box_width_cm,
                heatmap_show_gene_counts = heatmap_show_gene_counts,
                hc_body_w_mm = hc_body_w_mm,
                resolve_pdf_device_dim = resolve_pdf_device_dim,
                pdf_width_input = pdf_width_input,
                pdf_height_input = pdf_height_input,
                pdf_pointsize = pdf_pointsize,
                panel_file = base::paste0(
                    out_prefix,
                    "/Enrichment_All_DBs_top_",
                    top,
                    ".pdf"
                )
            )
            row_color_by_name <- part$row_color_by_name
            cp_all_w_lgd <- part$cp_all_w_lgd
            enrichment_ht_all <- part$enrichment_ht_all
            all_db_export_files <- part$all_db_export_files
            enrich_mat_all <- part$enrich_mat_all
            enrich_q_mat_all <- part$enrich_q_mat_all
            row_has_hits_map_all <- part$row_has_hits_map_all
            term_line_color_all <- part$term_line_color_all
            lwd_row_all <- part$lwd_row_all
            lwd_vertical_all <- part$lwd_vertical_all
            sig_legend_all <- part$sig_legend_all
            sig_legend_width_mm_all <- part$sig_legend_width_mm_all
            panel_border_gp_all <- part$panel_border_gp_all
            panel_title_default_offset_mm_all <-
                part$panel_title_default_offset_mm_all
            draw_padding_all <- part$draw_padding_all
            part <- NULL

            hcobject <- .hc_set_hcobject_slot(hcobject, c(
                "satellite_outputs",
                "enrichments",
                "top_all_dbs"
            ), .hc_fe_combined_panel_entry(
                store_panel_objects = store_panel_objects,
                deep_clone = deep_clone,
                p = cp_all_w_lgd,
                enrichment_plot = enrichment_ht_all,
                hc_heatmap = hc_ht,
                contexts = c(
                    "functional enrichment all-db combined plot",
                    "functional enrichment all-db panel heatmap",
                    "functional enrichment all-db module heatmap"
                ),
                module_label_map_current = module_label_map_current,
                result = combined_selected_summary,
                files = all_db_export_files
            ))

            part <- .hc_fe_all_db_mixed_panel(
                combined_plot_df = combined_plot_df,
                cluster_order = cluster_order,
                interleaved_mixed_term_order = interleaved_mixed_term_order,
                enrich_mat_all = enrich_mat_all,
                enrich_q_mat_all = enrich_q_mat_all,
                term_line_color_all = term_line_color_all,
                row_color_by_name = row_color_by_name,
                row_has_hits_map_all = row_has_hits_map_all,
                lwd_row_all = lwd_row_all,
                lwd_vertical_all = lwd_vertical_all,
                sig_legend_all = sig_legend_all,
                sig_legend_width_mm_all = sig_legend_width_mm_all,
                panel_border_gp_all = panel_border_gp_all,
                panel_title_default_offset_mm_all =
                    panel_title_default_offset_mm_all,
                draw_padding_all = draw_padding_all,
                maybe_wrap_labels = maybe_wrap_labels,
                visual_max_label_chars = visual_max_label_chars,
                compute_term_label_fontsize = compute_term_label_fontsize,
                enrichment_label_fontsize = enrichment_label_fontsize,
                estimate_rotated_label_height_cm =
                    estimate_rotated_label_height_cm,
                q_to_sig_score = q_to_sig_score,
                overall_plot_scale = overall_plot_scale,
                enrichment_column_spacing_scale =
                    enrichment_column_spacing_scale,
                wrap_width_factor = wrap_width_factor,
                enrichment_panel_compact_scale = enrichment_panel_compact_scale,
                hc_body_h_mm = hc_body_h_mm,
                enrichment_vertical_line_mode = enrichment_vertical_line_mode,
                heatmap_side = heatmap_side,
                hc_ht = hc_ht,
                font_title = font_title,
                module_box_width_cm = module_box_width_cm,
                heatmap_show_gene_counts = heatmap_show_gene_counts,
                hc_body_w_mm = hc_body_w_mm,
                resolve_pdf_device_dim = resolve_pdf_device_dim,
                pdf_width_input = pdf_width_input,
                pdf_height_input = pdf_height_input,
                pdf_pointsize = pdf_pointsize,
                panel_file = base::paste0(
                    out_prefix,
                    "/Enrichment_All_DBs_mixed_top_",
                    top,
                    ".pdf"
                )
            )
            cp_all_mixed_w_lgd <- part$cp_all_mixed_w_lgd
            enrichment_ht_all_mixed <- part$enrichment_ht_all_mixed
            all_db_mixed_export_files <- part$all_db_mixed_export_files
            part <- NULL

            hcobject <- .hc_set_hcobject_slot(hcobject, c(
                "satellite_outputs",
                "enrichments",
                "top_all_dbs_mixed"
            ), .hc_fe_combined_panel_entry(
                store_panel_objects = store_panel_objects,
                deep_clone = deep_clone,
                p = cp_all_mixed_w_lgd,
                enrichment_plot = enrichment_ht_all_mixed,
                hc_heatmap = hc_ht,
                contexts = c(
                    "functional enrichment mixed all-db combined plot",
                    "functional enrichment mixed all-db panel heatmap",
                    "functional enrichment mixed all-db module heatmap"
                ),
                module_label_map_current = module_label_map_current,
                result = combined_selected_summary,
                files = all_db_mixed_export_files
            ))
        }
    }

    .hc_fe_write_all_db_tables(
        top = top,
        combined_all_summary = combined_all_summary,
        combined_significant_summary = combined_significant_summary,
        combined_selected_summary = combined_selected_summary,
        module_gene_list_tbl = module_gene_list_tbl,
        module_label_map_current = module_label_map_current,
        out_prefix = out_prefix,
        split_history = hcobject[["satellite_outputs"]][[
            "module_split_history"
        ]]
    )
    hcobject <- .hc_fe_set_all_db_slots(
        hcobject = hcobject,
        combined_all_summary = combined_all_summary,
        combined_selected_summary = combined_selected_summary,
        combined_significant_summary = combined_significant_summary,
        module_gene_list_tbl = module_gene_list_tbl
    )
    list(
        row_color_by_name = row_color_by_name,
        hcobject = hcobject
    )
}
