#' Plot donor-level module trajectories (faint donors + mean line)
#'
#' Uses outputs from [hc_longitudinal_module_means()] to visualize donor
#' trajectories per module. Individual donors are shown in a light stroke, with
#' a highlighted module mean trajectory on top.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot containing results from
#'   `hc_longitudinal_module_means()`.
#' @param save_pdf Logical. If `TRUE`, save PDF output.
#' @param file_prefix Prefix used for saved PDF file names.
#' @param donor_alpha Alpha for individual donor trajectories.
#' @param donor_linewidth Line width for individual donor trajectories.
#' @param mean_linewidth Line width for mean trajectories.
#' @param mean_point_size Point size for mean trajectory markers.
#' @param facet_ncol Number of facet columns.
#' @param free_y Logical. If `TRUE`, use free y-axis scales per module.
#' @param square_panels Logical. If `TRUE`, force square panel aspect ratio.
#' @param save_width,save_height Optional PDF width/height in inches. If
#'   `NULL`, defaults are chosen automatically.
#'
#' @return A list with one ggplot object (`module_means`).
#' @examples
#' hc <- hc_example_data("clustered")
#' long <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )
#' hc <- long$hc
#' p <- hc_plot_longitudinal_module_means(hc, save_pdf = FALSE)
#' @export
hc_plot_longitudinal_module_means <- function(
    hc,
    slot_name = "longitudinal_module_means",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_ModuleMeans",
    donor_alpha = 0.16,
    donor_linewidth = 0.35,
    mean_linewidth = 1.1,
    mean_point_size = 1.8,
    facet_ncol = 4,
    free_y = TRUE,
    square_panels = FALSE,
    save_width = NULL,
    save_height = NULL
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }

    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) ||
        is.null(obj$donor_time_module) ||
        is.null(obj$module_lookup)) {
        stop("Slot `", slot_name, "` does not contain module trajectory data.")
    }

    df <- base::as.data.frame(obj$donor_time_module, stringsAsFactors = FALSE)
    module_lookup <- base::as.data.frame(
        obj$module_lookup,
        stringsAsFactors = FALSE
    )
    module_lookup <- .hc_reorder_module_lookup_natural(module_lookup)
    module_levels <- base::as.character(module_lookup$module)
    mod_col <- .hc_module_color_map(
        module_lookup = module_lookup,
        module_levels = module_levels
    )

    if (!is.null(obj$time_levels)) {
        df$time <- base::factor(
            base::as.character(df$time),
            levels = base::as.character(obj$time_levels),
            ordered = TRUE
        )
    }
    df$module <- base::factor(
        base::as.character(df$module),
        levels = module_levels
    )
    df$donor <- base::as.character(df$donor)

    mean_df <- stats::aggregate(
        value ~ module + time,
        data = df,
        FUN = base::mean
    )
    y_lab <- if (!is.null(obj$value_label) && base::nzchar(
        as.character(obj$value_label[[1]])
    )) {
        as.character(obj$value_label[[1]])
    } else {
        "Module mean expression"
    }

    p_mod <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = time, y = value, group = donor, color = module)
    ) +
        ggplot2::geom_line(
            alpha = donor_alpha,
            linewidth = donor_linewidth,
            show.legend = FALSE
        ) +
        ggplot2::geom_line(
            data = mean_df,
            mapping = ggplot2::aes(group = module),
            linewidth = mean_linewidth,
            show.legend = FALSE
        ) +
        ggplot2::geom_point(
            data = mean_df,
            mapping = ggplot2::aes(group = module),
            size = mean_point_size,
            show.legend = FALSE
        ) +
        .hc_module_facet_wrap(
            module_levels = module_levels,
            mod_col = mod_col,
            ncol = facet_ncol,
            scales = if (isTRUE(free_y)) "free_y" else "fixed",
            facets = ~module
        ) +
        ggplot2::scale_color_manual(values = mod_col, drop = FALSE) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::theme(
            aspect.ratio = if (isTRUE(square_panels)) 1 else NULL,
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        ) +
        ggplot2::labs(
            title = "Module trajectories across time (donors + module mean)",
            x = "Timepoint",
            y = y_lab
        )
    p_mod <- .hc_colorize_module_strips(
        p = p_mod,
        module_levels = module_levels,
        mod_col = mod_col
    )

    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)
        w <- if (is.null(save_width)) {
            if (isTRUE(square_panels)) 10 else 12
        } else {
            as.numeric(save_width[[1]])
        }
        h <- if (is.null(save_height)) {
            if (isTRUE(square_panels)) w else 8
        } else {
            as.numeric(save_height[[1]])
        }
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, ".pdf")
            ),
            plot = p_mod,
            width = w,
            height = h,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }

    list(module_means = p_mod)
}

#' Plot module-wise trajectory clusters and cluster heatmap
#'
#' Uses module-wise clustering results from
#' [hc_longitudinal_endotype_clustering()]
#' and produces:
#' \enumerate{
#'   \item donor trajectories with module-cluster means per module
#'   \item a module-by-donor cluster heatmap
#' }
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot containing results from
#'   `hc_longitudinal_endotype_clustering()`.
#' @param save_pdf Logical. If `TRUE`, save PDF outputs.
#' @param file_prefix Prefix used for saved PDF file names.
#' @param donor_alpha Alpha for donor trajectories.
#' @param donor_linewidth Line width for donor trajectories.
#' @param mean_linewidth Line width for cluster mean trajectories.
#' @param mean_point_size Point size for cluster mean markers.
#' @param facet_ncol Number of facet columns.
#' @param free_y Logical. If `TRUE`, use free y-axis scales per module.
#' @param show_heatmap_numbers Logical. If `TRUE`, overlay cluster IDs as text.
#' @param square_panels Logical. If `TRUE`, force square panel aspect ratio for
#'   trajectory facets.
#' @param save_waves_width,save_waves_height Optional PDF size for trajectory
#'   plot in inches.
#' @param save_heatmap_width,save_heatmap_height Optional PDF size for CAP
#'   heatmap in inches.
#'
#' @return A list with ggplot objects: `module_cluster_waves` and
#'   `module_cluster_heatmap`.
#' @examples
#' hc <- hc_example_data("clustered")
#' long <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )
#' hc <- long$hc
#' p <- hc_plot_longitudinal_module_clusters(hc, save_pdf = FALSE)
#' @export
hc_plot_longitudinal_module_clusters <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_ModuleClusters",
    donor_alpha = 0.14,
    donor_linewidth = 0.28,
    mean_linewidth = 1.15,
    mean_point_size = 1.9,
    facet_ncol = 4,
    free_y = TRUE,
    show_heatmap_numbers = TRUE,
    square_panels = FALSE,
    save_waves_width = NULL,
    save_waves_height = NULL,
    save_heatmap_width = NULL,
    save_heatmap_height = NULL
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }

    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    req <- c(
        "module_cluster_assignments",
        "donor_time_module_with_module_clusters",
        "module_cluster_trajectory_mean",
        "module_cluster_palette",
        "module_cluster_matrix",
        "module_lookup"
    )
    if (is.null(obj) || !base::all(req %in% base::names(obj))) {
        stop(
            "Slot `",
            slot_name,
            "` does not contain module-wise clustering outputs."
        )
    }

    pal <- obj$module_cluster_palette
    if (is.null(pal) || base::length(pal) == 0) {
        stop("No module-cluster palette found in slot `", slot_name, "`.")
    }

    module_lookup <- base::as.data.frame(
        obj$module_lookup,
        stringsAsFactors = FALSE
    )
    module_lookup <- .hc_reorder_module_lookup_natural(module_lookup)
    mod_levels <- base::as.character(module_lookup$module)
    mod_col <- .hc_module_color_map(
        module_lookup = module_lookup,
        module_levels = mod_levels
    )

    t_levels <- if (!is.null(obj$time_levels)) {
        base::as.character(obj$time_levels)
    } else {
        NULL
    }

    traj_df <- base::as.data.frame(
        obj$donor_time_module_with_module_clusters,
        stringsAsFactors = FALSE
    )
    mean_df <- base::as.data.frame(
        obj$module_cluster_trajectory_mean,
        stringsAsFactors = FALSE
    )
    y_lab <- if (!is.null(obj$value_label) && base::nzchar(
        as.character(obj$value_label[[1]])
    )) {
        as.character(obj$value_label[[1]])
    } else {
        "Module mean expression"
    }
    if (!is.null(t_levels)) {
        traj_df$time <- base::factor(
            base::as.character(traj_df$time),
            levels = t_levels,
            ordered = TRUE
        )
        mean_df$time <- base::factor(
            base::as.character(mean_df$time),
            levels = t_levels,
            ordered = TRUE
        )
    }

    traj_df <- traj_df[!base::is.na(traj_df$module_cluster_key), , drop = FALSE]
    traj_df$module <- base::factor(
        base::as.character(traj_df$module),
        levels = mod_levels
    )
    mean_df$module <- base::factor(
        base::as.character(mean_df$module),
        levels = mod_levels
    )

    p_waves <- ggplot2::ggplot(
        traj_df,
        ggplot2::aes(
            x = time,
            y = value,
            group = donor,
            color = module_cluster_key
        )
    ) +
        ggplot2::geom_line(
            alpha = donor_alpha,
            linewidth = donor_linewidth,
            show.legend = FALSE
        ) +
        ggplot2::geom_line(
            data = mean_df,
            mapping = ggplot2::aes(group = module_cluster_key),
            linewidth = mean_linewidth,
            show.legend = FALSE
        ) +
        ggplot2::geom_point(
            data = mean_df,
            mapping = ggplot2::aes(group = module_cluster_key),
            size = mean_point_size,
            show.legend = FALSE
        ) +
        .hc_module_facet_wrap(
            module_levels = mod_levels,
            mod_col = mod_col,
            ncol = facet_ncol,
            scales = if (isTRUE(free_y)) "free_y" else "fixed",
            facets = ~module
        ) +
        ggplot2::scale_color_manual(values = pal, drop = FALSE) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::theme(
            aspect.ratio = if (isTRUE(square_panels)) 1 else NULL,
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        ) +
        ggplot2::labs(
            title = "Module-wise trajectory clusters",
            x = "Timepoint",
            y = y_lab
        )
    p_waves <- .hc_colorize_module_strips(
        p = p_waves,
        module_levels = mod_levels,
        mod_col = mod_col
    )

    cl_mat <- base::as.matrix(obj$module_cluster_matrix)
    cl_mat_num <- cl_mat
    for (cc in base::seq_len(base::ncol(cl_mat_num))) {
        v <- as.numeric(cl_mat_num[, cc])
        if (base::any(base::is.na(v))) {
            med <- stats::median(v, na.rm = TRUE)
            if (!is.finite(med)) {
                med <- 0
            }
            v[base::is.na(v)] <- med
            cl_mat_num[, cc] <- v
        }
    }
    donor_order <- base::rownames(cl_mat_num)
    if (!base::is.null(obj$master_donors)) {
        stored_order <- base::as.character(obj$master_donors)
        stored_order <- stored_order[stored_order %in% base::rownames(
            cl_mat_num
        )]
        donor_order <- base::c(
            stored_order,
            base::setdiff(base::rownames(cl_mat_num), stored_order)
        )
    } else if (base::nrow(cl_mat_num) > 1) {
        donor_order <- base::rownames(cl_mat_num)[stats::hclust(
            stats::dist(cl_mat_num),
            method = "ward.D2"
        )$order]
    }
    module_order <- base::colnames(cl_mat)
    if (base::length(mod_levels) > 0) {
        module_order <- mod_levels[mod_levels %in% module_order]
    }

    hm_df <- base::as.data.frame(
        base::as.table(cl_mat),
        stringsAsFactors = FALSE
    )
    base::colnames(hm_df) <- c("donor", "module", "cluster")
    hm_df$cluster <- .hc_as_integer_safely(hm_df$cluster)
    hm_df$module_cluster_key <- ifelse(
        base::is.na(hm_df$cluster),
        NA_character_,
        base::paste0(hm_df$module, "__", hm_df$cluster)
    )
    hm_fill_cols <- pal[base::as.character(hm_df$module_cluster_key)]
    hm_fill_cols[base::is.na(hm_fill_cols)] <- "#F2F2F2"
    hm_rgb <- grDevices::col2rgb(hm_fill_cols) / 255
    hm_lum <- 0.2126 * hm_rgb[1, ] + 0.7152 * hm_rgb[2, ] + 0.0722 * hm_rgb[3, ]
    hm_df$text_color <- ifelse(hm_lum < 0.55, "white", "black")
    hm_df$donor <- base::factor(
        base::as.character(hm_df$donor),
        levels = donor_order
    )
    hm_df$module <- base::factor(
        base::as.character(hm_df$module),
        levels = module_order
    )

    p_heat <- ggplot2::ggplot(
        hm_df,
        ggplot2::aes(x = donor, y = module, fill = module_cluster_key)
    ) +
        ggplot2::geom_tile(color = "grey95", linewidth = 0.25) +
        ggplot2::scale_fill_manual(
            values = pal,
            na.value = "grey90",
            guide = "none"
        ) +
        .hc_theme_pub(base_size = 10) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(
                angle = 90,
                vjust = 0.5,
                hjust = 1,
                size = 7
            ),
            axis.text.y = ggplot2::element_text(face = "bold"),
            axis.title = ggplot2::element_text(face = "bold")
        ) +
        ggplot2::labs(
            title = "Module cluster membership heatmap",
            x = "Donor",
            y = "Module"
        )

    if (isTRUE(show_heatmap_numbers)) {
        p_heat <- p_heat +
            ggplot2::geom_text(
                ggplot2::aes(
                    label = ifelse(base::is.na(cluster), "", cluster),
                    color = text_color
                ),
                size = 2.4,
                show.legend = FALSE
            ) +
            ggplot2::scale_color_identity()
    }

    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)
        w_waves <- if (is.null(save_waves_width)) {
            if (isTRUE(square_panels)) 10 else 12
        } else {
            as.numeric(save_waves_width[[1]])
        }
        h_waves <- if (is.null(save_waves_height)) {
            if (isTRUE(square_panels)) w_waves else 8
        } else {
            as.numeric(save_waves_height[[1]])
        }
        w_heat <- if (is.null(save_heatmap_width)) {
            13
        } else {
            as.numeric(
                save_heatmap_width[[1]]
            )
        }
        h_heat <- if (is.null(save_heatmap_height)) {
            6.5
        } else {
            as.numeric(
                save_heatmap_height[[1]]
            )
        }
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_Waves.pdf")
            ),
            plot = p_waves,
            width = w_waves,
            height = h_waves,
            units = "in",
            device = grDevices::cairo_pdf
        )
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_Heatmap.pdf")
            ),
            plot = p_heat,
            width = w_heat,
            height = h_heat,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }

    list(
        module_cluster_waves = p_waves,
        module_cluster_heatmap = p_heat
    )
}

#' Plot longitudinal endotype results
#'
#' Creates a PCA donor plot and a module-wave plot (mean module value over time
#' per endotype) from `hc_longitudinal_endotype_clustering()` outputs.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot containing endotype clustering output.
#' @param save_pdf Logical. If `TRUE`, save PDFs into the configured output
#'   folder.
#' @param file_prefix Prefix for generated PDF names.
#' @param pca_width,pca_height PDF size for PCA plot.
#' @param waves_width,waves_height PDF size for trajectory plot.
#'
#' @return A named list with `pca` and `waves` ggplot objects.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_module_means(hc, donor_col = "donor", time_col = "timepoint")
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2)
#' p <- hc_plot_longitudinal_endotypes(hc, save_pdf = FALSE)
#' @export
hc_plot_longitudinal_endotypes <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_Endotypes",
    pca_width = 7,
    pca_height = 5,
    waves_width = 12,
    waves_height = 8
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }

    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) || is.null(obj$pca) || is.null(obj$trajectory_mean)) {
        stop("Slot `", slot_name, "` does not contain endotype plotting data.")
    }

    pca_df <- base::as.data.frame(obj$pca, stringsAsFactors = FALSE)
    pca_df$endotype <- base::factor(
        pca_df$endotype,
        levels = base::sort(base::unique(pca_df$endotype))
    )
    endo_lv <- base::levels(pca_df$endotype)
    endo_pal <- .hc_distinct_palette(
        base::max(3L, base::length(endo_lv))
    )[base::seq_along(endo_lv)]
    endo_pal <- stats::setNames(endo_pal, endo_lv)
    pca_ell <- .hc_filter_groups_for_ellipse(
        pca_df,
        group_col = "endotype",
        min_points = 4L,
        x_col = "PC1",
        y_col = "PC2",
        min_unique = 3L
    )
    pca_groups_all <- base::sort(
        base::unique(base::as.character(stats::na.omit(pca_df$endotype)))
    )
    pca_groups_ell <- if (base::nrow(pca_ell) > 0) {
        base::sort(base::unique(base::as.character(pca_ell$endotype)))
    } else {
        character(0)
    }
    show_pca_ell <- base::length(pca_groups_all) > 0 && base::identical(
        pca_groups_all,
        pca_groups_ell
    )
    if (!isTRUE(show_pca_ell)) {
        pca_ell <- pca_ell[0, , drop = FALSE]
    }
    pca_ctr <- .hc_cluster_centers_2d(
        pca_df,
        x_col = "PC1",
        y_col = "PC2",
        group_col = "endotype"
    )
    pca_axis_lab <- .hc_pca_axis_labels(obj$pca_variance)

    p_pca <- ggplot2::ggplot(
        pca_df,
        ggplot2::aes(x = PC1, y = PC2)
    ) +
        ggplot2::geom_point(
            ggplot2::aes(color = endotype),
            shape = 16,
            size = 3.1,
            alpha = 0.95
        ) +
        ggplot2::scale_fill_manual(values = endo_pal, drop = FALSE) +
        ggplot2::scale_color_manual(values = endo_pal, drop = FALSE) +
        ggplot2::coord_equal() +
        .hc_theme_pub(base_size = 11.5) +
        ggplot2::theme(
            panel.border = ggplot2::element_rect(
                color = "grey35",
                linewidth = 0.55,
                fill = NA
            )
        ) +
        ggplot2::guides(
            fill = "none",
            color = ggplot2::guide_legend(
                override.aes = list(shape = 16, size = 4, alpha = 1)
            )
        ) +
        ggplot2::labs(
            title = "Longitudinal endotypes (PCA)",
            x = pca_axis_lab$x,
            y = pca_axis_lab$y,
            color = "Endotype"
        )
    if (base::nrow(pca_ell) > 0) {
        p_pca <- p_pca +
            ggplot2::stat_ellipse(
                data = pca_ell,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    fill = endotype,
                    group = endotype
                ),
                geom = "polygon",
                type = "norm",
                level = 0.72,
                alpha = 0.10,
                color = NA,
                inherit.aes = FALSE,
                show.legend = FALSE
            ) +
            ggplot2::stat_ellipse(
                data = pca_ell,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    color = endotype,
                    group = endotype
                ),
                type = "norm",
                level = 0.72,
                alpha = 0.85,
                linewidth = 0.8,
                inherit.aes = FALSE,
                show.legend = FALSE
            )
    }
    if (base::nrow(pca_ctr) > 0) {
        p_pca <- p_pca +
            ggplot2::geom_label(
                data = pca_ctr,
                mapping = ggplot2::aes(
                    x = x,
                    y = y,
                    label = group,
                    fill = group
                ),
                color = "black",
                fontface = "bold",
                size = 3.1,
                label.padding = grid::unit(0.12, "lines"),
                label.r = grid::unit(0.08, "lines"),
                label.size = 0.25,
                alpha = 0.9,
                inherit.aes = FALSE,
                show.legend = FALSE
            )
    }

    tr <- base::as.data.frame(obj$trajectory_mean, stringsAsFactors = FALSE)
    y_lab <- if (!is.null(obj$value_label) && base::nzchar(
        as.character(obj$value_label[[1]])
    )) {
        as.character(obj$value_label[[1]])
    } else {
        "Module mean"
    }
    module_levels <- base::sort(base::unique(base::as.character(tr$module)))
    module_lookup <- NULL
    if (!is.null(obj$module_lookup) &&
        "module" %in% base::colnames(obj$module_lookup)) {
        module_lookup <- base::as.data.frame(
            obj$module_lookup,
            stringsAsFactors = FALSE
        )
        module_lookup <- .hc_reorder_module_lookup_natural(module_lookup)
        ml <- base::as.character(module_lookup$module)
        module_levels <- ml[ml %in% module_levels]
        if (base::length(module_levels) == 0) {
            module_levels <- .hc_natural_module_order(
                base::unique(base::as.character(tr$module))
            )
        }
    }
    if (is.null(module_lookup) || base::nrow(module_lookup) == 0) {
        module_lookup <- base::data.frame(
            module = module_levels,
            module_color = "grey60",
            stringsAsFactors = FALSE
        )
    }
    mod_col <- .hc_module_color_map(
        module_lookup = module_lookup,
        module_levels = module_levels
    )
    time_levels <- obj$time_levels
    if (!is.null(time_levels)) {
        tr$time <- base::factor(
            tr$time,
            levels = base::as.character(time_levels),
            ordered = TRUE
        )
    }
    tr$endotype <- base::factor(
        tr$endotype,
        levels = base::sort(base::unique(tr$endotype))
    )
    tr$module <- base::factor(
        base::as.character(tr$module),
        levels = module_levels
    )

    p_waves <- ggplot2::ggplot(
        tr,
        ggplot2::aes(
            x = time,
            y = value,
            color = endotype,
            group = endotype
        )
    ) +
        ggplot2::geom_line(linewidth = 0.9) +
        ggplot2::geom_point(size = 2) +
        .hc_module_facet_wrap(
            module_levels = module_levels,
            mod_col = mod_col,
            ncol = 4,
            scales = "free_y",
            facets = ~module
        ) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        ) +
        ggplot2::labs(
            title = "Module trajectories per endotype",
            x = "Timepoint",
            y = y_lab,
            color = "Endotype"
        )
    p_waves <- .hc_colorize_module_strips(
        p = p_waves,
        module_levels = module_levels,
        mod_col = mod_col
    )

    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)

        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_PCA.pdf")
            ),
            plot = p_pca,
            width = pca_width,
            height = pca_height,
            units = "in",
            device = grDevices::cairo_pdf
        )
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_ModuleWaves.pdf")
            ),
            plot = p_waves,
            width = waves_width,
            height = waves_height,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }

    list(pca = p_pca, waves = p_waves)
}

#' Plot k-criterion diagnostics for longitudinal clustering
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with longitudinal clustering outputs.
#' @param save_pdf Logical. If `TRUE`, save PDFs.
#' @param file_prefix Prefix for output files.
#' @param facet_ncol Number of facet columns for module-wise diagnostics.
#' @param global_scope One of `"auto"`, `"meta"`, `"endotype"`.
#'   Controls which global k-selection table is shown.
#'
#' @return List with ggplots `global_k` and `module_k`.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )$hc
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2, nstart = 1, seed = 1)
#' hc <- hc_longitudinal_meta_clustering(
#'     hc,
#'     feature_source = "feature_matrix_used",
#'     k = 2:3,
#'     method = "kmeans",
#'     consensus = TRUE,
#'     seed = 1
#' )
#' p <- hc_plot_longitudinal_k_criterion(hc, save_pdf = FALSE)
#' @export
hc_plot_longitudinal_k_criterion <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_KCriterion",
    facet_ncol = 4,
    global_scope = c(
        "auto",
        "meta",
        "endotype"
    )
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    global_scope <- base::match.arg(global_scope)
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) ||
        is.null(obj$score_table) ||
        is.null(obj$module_cluster_score_table)) {
        stop("Slot `", slot_name, "` does not contain k-criterion tables.")
    }

    use_meta <- FALSE
    if (identical(global_scope, "meta")) {
        use_meta <- TRUE
    } else if (identical(global_scope, "auto")) {
        use_meta <- !is.null(obj$meta_score_table) && !is.null(obj$meta_best_k)
    }

    if (use_meta) {
        if (is.null(obj$meta_score_table) || is.null(obj$meta_best_k)) {
            stop(
                "Meta score table missing. Run ",
                "`hc_longitudinal_meta_clustering()` first or use ",
                "`global_scope = \"endotype\"`."
            )
        }
        gl <- base::as.data.frame(
            obj$meta_score_table,
            stringsAsFactors = FALSE
        )
        best_k_global <- as.integer(obj$meta_best_k)
    } else {
        gl <- base::as.data.frame(obj$score_table, stringsAsFactors = FALSE)
        best_k_global <- as.integer(obj$best_k)
    }
    gl$selected <- gl$k == best_k_global

    is_consensus_global <- use_meta && isTRUE(obj$meta_consensus) && "consensus_delta" %in% base::colnames(gl)
    y_lab_global <- if (is_consensus_global) {
        "Consensus separation (within - between)"
    } else {
        "Calinski-Harabasz"
    }
    title_global <- if (is_consensus_global) {
        "Global meta-cluster k selection (consensus)"
    } else {
        "Global meta-cluster k selection (CH index)"
    }

    p_global <- ggplot2::ggplot(gl, ggplot2::aes(x = k, y = ch_index)) +
        ggplot2::geom_line(color = "#2F4F4F", linewidth = 0.8) +
        ggplot2::geom_point(
            ggplot2::aes(size = selected, color = selected),
            show.legend = FALSE
        ) +
        ggplot2::geom_vline(
            xintercept = as.numeric(best_k_global),
            linetype = "dashed",
            color = "#B22222",
            linewidth = 0.7
        ) +
        ggplot2::scale_color_manual(
            values = c("FALSE" = "#2F4F4F", "TRUE" = "#B22222")
        ) +
        ggplot2::scale_size_manual(values = c("FALSE" = 2.3, "TRUE" = 3.3)) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::labs(
            title = title_global,
            x = "k",
            y = y_lab_global
        )

    ms <- base::as.data.frame(
        obj$module_cluster_score_table,
        stringsAsFactors = FALSE
    )
    mb <- base::as.data.frame(
        obj$module_cluster_best_k,
        stringsAsFactors = FALSE
    )
    lookup <- base::as.data.frame(obj$module_lookup, stringsAsFactors = FALSE)
    module_levels <- base::as.character(lookup$module)
    mod_col <- .hc_module_color_map(
        module_lookup = lookup,
        module_levels = module_levels
    )
    ms$module <- base::factor(
        base::as.character(ms$module),
        levels = module_levels
    )
    ms$best_k <- mb$best_k[base::match(
        base::as.character(ms$module),
        mb$module
    )]
    ms$selected <- ms$k == ms$best_k

    p_module <- ggplot2::ggplot(
        ms,
        ggplot2::aes(x = k, y = ch_index, group = module, color = module)
    ) +
        ggplot2::geom_line(alpha = 0.4, linewidth = 0.5, show.legend = FALSE) +
        ggplot2::geom_point(
            ggplot2::aes(size = selected),
            show.legend = FALSE
        ) +
        .hc_module_facet_wrap(
            module_levels = module_levels,
            mod_col = mod_col,
            ncol = facet_ncol,
            scales = "free_y",
            facets = ~module
        ) +
        ggplot2::scale_color_manual(values = mod_col, drop = FALSE) +
        ggplot2::scale_size_manual(values = c("FALSE" = 1.5, "TRUE" = 2.6)) +
        .hc_theme_pub(base_size = 10) +
        ggplot2::labs(
            title = "Module-wise trajectory k selection (CH index)",
            x = "k",
            y = "Calinski-Harabasz"
        )
    p_module <- .hc_colorize_module_strips(
        p = p_module,
        module_levels = module_levels,
        mod_col = mod_col
    )

    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_Global.pdf")
            ),
            plot = p_global,
            width = 7,
            height = 5,
            units = "in",
            device = grDevices::cairo_pdf
        )
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_Modules.pdf")
            ),
            plot = p_module,
            width = 12,
            height = 8,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }

    list(global_k = p_global, module_k = p_module)
}

#' Plot CAP heatmap (donor x module-cluster proportions)
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with CAP outputs.
#' @param save_pdf Logical. If `TRUE`, save PDF.
#' @param file_prefix Prefix for output filename.
#' @param show_values Logical. If `TRUE`, show proportions as text.
#' @param min_label_prop Minimum proportion threshold for text labels.
#' @param donor_order Optional donor order for x-axis. If `NULL`, donors are
#'   ordered by hierarchical clustering on the CAP matrix.
#'
#' @return List with `cap_heatmap` ggplot.
#' @examples
#' hc <- hc_example_data("clustered")
#' long <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )
#' hc <- long$hc
#' p <- hc_plot_longitudinal_cap(hc, save_pdf = FALSE)
#' @export
hc_plot_longitudinal_cap <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_CAP",
    show_values = FALSE,
    min_label_prop = 0.5,
    donor_order = NULL
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) || is.null(obj$cap_matrix) || is.null(obj$module_lookup)) {
        stop(
            "Slot `",
            slot_name,
            "` does not contain CAP outputs. Run ",
            "`hc_longitudinal_module_cap()` first."
        )
    }

    cap_mat <- base::as.matrix(obj$cap_matrix)
    if (base::nrow(cap_mat) == 0 || base::ncol(cap_mat) == 0) {
        stop("CAP matrix is empty.")
    }

    donor_order_auto <- base::rownames(cap_mat)
    if (base::nrow(cap_mat) > 1) {
        donor_order_auto <- base::rownames(cap_mat)[stats::hclust(
            stats::dist(cap_mat),
            method = "ward.D2"
        )$order]
    }
    if (base::is.null(donor_order)) {
        donor_order <- donor_order_auto
    } else {
        donor_order <- base::as.character(donor_order)
        donor_order <- donor_order[!base::is.na(
            donor_order
        ) & base::nzchar(donor_order)]
        donor_order <- donor_order[donor_order %in% base::rownames(cap_mat)]
        donor_order <- base::unique(donor_order)
        if (base::length(donor_order) == 0) {
            donor_order <- donor_order_auto
        } else {
            donor_order <- base::c(
                donor_order,
                base::setdiff(base::rownames(cap_mat), donor_order)
            )
        }
    }

    module_lookup <- base::as.data.frame(
        obj$module_lookup,
        stringsAsFactors = FALSE
    )
    module_lookup <- .hc_reorder_module_lookup_natural(module_lookup)
    module_lookup$module_color <- ifelse(
        base::is.na(
            module_lookup$module_color
        ) | !base::nzchar(module_lookup$module_color),
        "grey60",
        module_lookup$module_color
    )
    module_levels <- base::as.character(module_lookup$module)
    mod_col <- stats::setNames(
        base::as.character(module_lookup$module_color),
        module_levels
    )

    key_df <- base::data.frame(
        module_cluster_key = base::colnames(cap_mat),
        stringsAsFactors = FALSE
    )
    key_df$module <- sub("__.*$", "", key_df$module_cluster_key)
    key_df$cluster <- .hc_as_integer_safely(
        sub("^.*__", "", key_df$module_cluster_key)
    )
    key_df$cluster[base::is.na(key_df$cluster)] <- 1L
    key_df <- key_df[base::order(
        base::match(key_df$module, module_levels),
        key_df$cluster
    ), , drop = FALSE]
    key_order <- key_df$module_cluster_key

    hm_df <- base::as.data.frame(
        base::as.table(cap_mat),
        stringsAsFactors = FALSE
    )
    base::colnames(hm_df) <- c("donor", "module_cluster_key", "proportion")
    hm_df$donor <- base::factor(
        base::as.character(hm_df$donor),
        levels = donor_order
    )
    hm_df$module_cluster_key <- base::factor(
        base::as.character(hm_df$module_cluster_key),
        levels = key_order
    )
    hm_df$module <- sub(
        "__.*$",
        "",
        base::as.character(hm_df$module_cluster_key)
    )
    hm_df$base_color <- mod_col[base::match(hm_df$module, base::names(mod_col))]
    hm_df$base_color[base::is.na(hm_df$base_color)] <- "grey60"
    hm_df$proportion <- as.numeric(hm_df$proportion)
    hm_df$fill_color <- base::mapply(
        FUN = .hc_mix_with_white,
        base_color = hm_df$base_color,
        p = hm_df$proportion,
        USE.NAMES = FALSE
    )
    hm_rgb <- grDevices::col2rgb(hm_df$fill_color) / 255
    hm_lum <- 0.2126 * hm_rgb[1, ] + 0.7152 * hm_rgb[2, ] + 0.0722 * hm_rgb[3, ]
    hm_df$text_color <- ifelse(hm_lum < 0.55, "white", "black")

    p_cap <- ggplot2::ggplot(
        hm_df,
        ggplot2::aes(x = donor, y = module_cluster_key, fill = fill_color)
    ) +
        ggplot2::geom_tile(color = "grey95", linewidth = 0.2) +
        ggplot2::scale_fill_identity() +
        .hc_theme_pub(base_size = 10) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(
                angle = 90,
                vjust = 0.5,
                hjust = 1,
                size = 7
            ),
            axis.text.y = ggplot2::element_text(size = 7),
            axis.title = ggplot2::element_text(face = "bold")
        ) +
        ggplot2::labs(
            title = "Cluster assignment proportions (CAP) per donor and module",
            x = "Donor",
            y = "Module cluster"
        )

    if (isTRUE(show_values)) {
        p_cap <- p_cap +
            ggplot2::geom_text(
                data = hm_df[hm_df$proportion >= min_label_prop, , drop = FALSE],
                ggplot2::aes(
                    label = base::sprintf("%.2f", proportion),
                    color = text_color
                ),
                size = 2.1,
                show.legend = FALSE
            ) +
            ggplot2::scale_color_identity()
    }

    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_Heatmap.pdf")
            ),
            plot = p_cap,
            width = 13,
            height = 7,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }

    list(cap_heatmap = p_cap)
}

#' Plot meta-clustering embeddings and endotype cross-tab
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with meta-clustering outputs.
#' @param save_pdf Logical. If `TRUE`, save plots as PDFs.
#' @param file_prefix Output filename prefix.
#' @param show_endotype_crosstab Logical. If `TRUE`, include an
#'   endotype-vs-meta-cluster overlap heatmap when endotype labels are present.
#' @param show_cluster_labels Logical. If `TRUE`, label cluster centers in PCA
#'   and UMAP.
#' @param save_tables Logical. If `TRUE`, export meta-clustering summary tables.
#' @param table_file_prefix Optional prefix for summary tables. Defaults to
#'   `file_prefix`.
#' @param table_format One of `"xlsx"` or `"csv"` for summary tables.
#' @param table_detail One of `"simple"` or `"full"`. `"simple"` exports only
#'   method-wise meta-cluster counts plus consensus decision summary.
#'
#' @return List with `pca`, optional `umap`, optional `cross_tab`, and `tables`.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )$hc
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2, nstart = 1, seed = 1)
#' hc <- hc_longitudinal_meta_clustering(
#'     hc,
#'     feature_source = "feature_matrix_used",
#'     k = 2:3,
#'     method = "kmeans",
#'     consensus = TRUE,
#'     seed = 1
#' )
#' p <- hc_plot_longitudinal_meta_embeddings(
#'     hc,
#'     save_pdf = FALSE,
#'     save_tables = FALSE
#' )
#' @export
hc_plot_longitudinal_meta_embeddings <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_Meta",
    show_endotype_crosstab = FALSE,
    show_cluster_labels = TRUE,
    save_tables = TRUE,
    table_file_prefix = NULL,
    table_format = c(
        "xlsx",
        "csv"
    ),
    table_detail = c(
        "simple",
        "full"
    )
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    table_format <- base::match.arg(table_format)
    table_detail <- base::match.arg(table_detail)
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) || is.null(obj$meta_cluster) || is.null(obj$meta_pca)) {
        stop(
            "Slot `",
            slot_name,
            "` does not contain meta-clustering outputs. Run ",
            "`hc_longitudinal_meta_clustering()` first."
        )
    }

    mc <- base::as.data.frame(obj$meta_cluster, stringsAsFactors = FALSE)
    lv <- base::sort(base::unique(base::as.character(mc$meta_cluster)))
    lv <- lv[!base::is.na(lv) & base::nzchar(lv)]
    if (base::length(lv) == 0L) {
        stop(
            "No non-missing meta-cluster labels found in slot `",
            slot_name,
            "`."
        )
    }
    pal <- .hc_distinct_palette(
        base::max(3L, base::length(lv))
    )[base::seq_along(lv)]
    pal <- stats::setNames(pal, lv)

    pca_df <- base::as.data.frame(obj$meta_pca, stringsAsFactors = FALSE)
    pca_df$meta_cluster <- base::factor(pca_df$meta_cluster, levels = lv)
    pca_axis_lab <- .hc_pca_axis_labels(obj$meta_pca_variance)
    pca_ell <- .hc_filter_groups_for_ellipse(
        pca_df,
        group_col = "meta_cluster",
        min_points = 4L,
        x_col = "PC1",
        y_col = "PC2",
        min_unique = 3L
    )
    pca_groups_all <- base::sort(
        base::unique(base::as.character(stats::na.omit(pca_df$meta_cluster)))
    )
    pca_groups_ell <- if (base::nrow(pca_ell) > 0) {
        base::sort(base::unique(base::as.character(pca_ell$meta_cluster)))
    } else {
        character(0)
    }
    show_pca_ell <- base::length(pca_groups_all) > 0 && base::identical(
        pca_groups_all,
        pca_groups_ell
    )
    if (!isTRUE(show_pca_ell)) {
        pca_ell <- pca_ell[0, , drop = FALSE]
    }
    pca_ctr <- .hc_cluster_centers_2d(
        pca_df,
        x_col = "PC1",
        y_col = "PC2",
        group_col = "meta_cluster"
    )
    pca_lim <- .hc_square_limits_2d(pca_df, x_col = "PC1", y_col = "PC2")
    p_pca <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2)) +
        ggplot2::geom_point(
            ggplot2::aes(color = meta_cluster),
            shape = 16,
            size = 3.1,
            alpha = 0.95
        ) +
        ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
        ggplot2::scale_color_manual(values = pal, drop = FALSE) +
        ggplot2::coord_equal(xlim = pca_lim$x, ylim = pca_lim$y) +
        .hc_theme_pub(base_size = 11.5) +
        ggplot2::theme(
            legend.position = "right",
            aspect.ratio = 1,
            panel.border = ggplot2::element_rect(
                color = "grey35",
                linewidth = 0.55,
                fill = NA
            )
        ) +
        ggplot2::guides(
            fill = "none",
            color = ggplot2::guide_legend(
                override.aes = list(shape = 16, size = 4, alpha = 1)
            )
        ) +
        ggplot2::labs(
            title = "Meta-clusters on CAP space (PCA)",
            x = pca_axis_lab$x,
            y = pca_axis_lab$y,
            color = "Meta cluster"
        )
    if (base::nrow(pca_ell) > 0) {
        p_pca <- p_pca +
            ggplot2::stat_ellipse(
                data = pca_ell,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    fill = meta_cluster,
                    group = meta_cluster
                ),
                geom = "polygon",
                type = "norm",
                level = 0.72,
                alpha = 0.08,
                color = NA,
                inherit.aes = FALSE,
                show.legend = FALSE
            ) +
            ggplot2::stat_ellipse(
                data = pca_ell,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    color = meta_cluster,
                    group = meta_cluster
                ),
                type = "norm",
                level = 0.72,
                alpha = 0.95,
                linewidth = 0.9,
                inherit.aes = FALSE,
                show.legend = FALSE
            )
    }
    if (isTRUE(show_cluster_labels) && base::nrow(pca_ctr) > 0) {
        p_pca <- p_pca +
            ggplot2::geom_label(
                data = pca_ctr,
                mapping = ggplot2::aes(
                    x = x,
                    y = y,
                    label = group,
                    fill = group
                ),
                color = "black",
                fontface = "bold",
                size = 3.3,
                label.padding = grid::unit(0.12, "lines"),
                label.r = grid::unit(0.08, "lines"),
                label.size = 0.25,
                alpha = 0.9,
                inherit.aes = FALSE,
                show.legend = FALSE
            )
    }
    p_pca <- .hc_attach_right_legend(p_pca)

    p_umap <- NULL
    if (!is.null(obj$meta_umap)) {
        um_df <- base::as.data.frame(obj$meta_umap, stringsAsFactors = FALSE)
        um_df$meta_cluster <- base::factor(um_df$meta_cluster, levels = lv)
        um_ell <- .hc_filter_groups_for_ellipse(
            um_df,
            group_col = "meta_cluster",
            min_points = 4L,
            x_col = "UMAP1",
            y_col = "UMAP2",
            min_unique = 3L
        )
        um_groups_all <- base::sort(
            base::unique(base::as.character(stats::na.omit(um_df$meta_cluster)))
        )
        um_groups_ell <- if (base::nrow(um_ell) > 0) {
            base::sort(base::unique(base::as.character(um_ell$meta_cluster)))
        } else {
            character(0)
        }
        show_um_ell <- base::length(um_groups_all) > 0 && base::identical(
            um_groups_all,
            um_groups_ell
        )
        if (!isTRUE(show_um_ell)) {
            um_ell <- um_ell[0, , drop = FALSE]
        }
        um_ctr <- .hc_cluster_centers_2d(
            um_df,
            x_col = "UMAP1",
            y_col = "UMAP2",
            group_col = "meta_cluster"
        )
        um_lim <- .hc_square_limits_2d(um_df, x_col = "UMAP1", y_col = "UMAP2")
        p_umap <- ggplot2::ggplot(um_df, ggplot2::aes(x = UMAP1, y = UMAP2)) +
            ggplot2::geom_point(
                ggplot2::aes(color = meta_cluster),
                shape = 16,
                size = 3.1,
                alpha = 0.95
            ) +
            ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
            ggplot2::scale_color_manual(values = pal, drop = FALSE) +
            ggplot2::coord_equal(xlim = um_lim$x, ylim = um_lim$y) +
            .hc_theme_pub(base_size = 11.5) +
            ggplot2::theme(
                legend.position = "right",
                aspect.ratio = 1,
                panel.border = ggplot2::element_rect(
                    color = "grey35",
                    linewidth = 0.55,
                    fill = NA
                )
            ) +
            ggplot2::guides(
                fill = "none",
                color = ggplot2::guide_legend(
                    override.aes = list(shape = 16, size = 4, alpha = 1)
                )
            ) +
            ggplot2::labs(
                title = "Meta-clusters on CAP space (UMAP)",
                x = "UMAP1",
                y = "UMAP2",
                color = "Meta cluster"
            )
        if (base::nrow(um_ell) > 0) {
            p_umap <- p_umap +
                ggplot2::stat_ellipse(
                    data = um_ell,
                    mapping = ggplot2::aes(
                        x = UMAP1,
                        y = UMAP2,
                        fill = meta_cluster,
                        group = meta_cluster
                    ),
                    geom = "polygon",
                    type = "norm",
                    level = 0.72,
                    alpha = 0.08,
                    color = NA,
                    inherit.aes = FALSE,
                    show.legend = FALSE
                ) +
                ggplot2::stat_ellipse(
                    data = um_ell,
                    mapping = ggplot2::aes(
                        x = UMAP1,
                        y = UMAP2,
                        color = meta_cluster,
                        group = meta_cluster
                    ),
                    type = "norm",
                    level = 0.72,
                    alpha = 0.95,
                    linewidth = 0.9,
                    inherit.aes = FALSE,
                    show.legend = FALSE
                )
        }
        if (isTRUE(show_cluster_labels) && base::nrow(um_ctr) > 0) {
            p_umap <- p_umap +
                ggplot2::geom_label(
                    data = um_ctr,
                    mapping = ggplot2::aes(
                        x = x,
                        y = y,
                        label = group,
                        fill = group
                    ),
                    color = "black",
                    fontface = "bold",
                    size = 3.3,
                    label.padding = grid::unit(0.12, "lines"),
                    label.r = grid::unit(0.08, "lines"),
                    label.size = 0.25,
                    alpha = 0.9,
                    inherit.aes = FALSE,
                    show.legend = FALSE
                )
        }
        p_umap <- .hc_attach_right_legend(p_umap)
    }

    p_cross <- NULL
    if (isTRUE(show_endotype_crosstab) &&
        !is.null(obj$donor_cluster) &&
        "endotype" %in% base::colnames(obj$donor_cluster)) {
        tmp <- base::merge(
            obj$donor_cluster[, c("donor", "endotype"), drop = FALSE],
            mc[, c("donor", "meta_cluster"), drop = FALSE],
            by = "donor",
            all = FALSE,
            sort = FALSE
        )
        if (base::nrow(tmp) > 0) {
            tab <- base::as.data.frame(
                base::table(tmp$endotype, tmp$meta_cluster),
                stringsAsFactors = FALSE
            )
            base::colnames(tab) <- c("endotype", "meta_cluster", "n")
            p_cross <- ggplot2::ggplot(
                tab,
                ggplot2::aes(x = endotype, y = meta_cluster, fill = n)
            ) +
                ggplot2::geom_tile(color = "white", linewidth = 0.3) +
                ggplot2::geom_text(ggplot2::aes(label = n), size = 3) +
                ggplot2::scale_fill_gradient(low = "grey95", high = "#1B9E77") +
                .hc_theme_pub(base_size = 11) +
                ggplot2::labs(
                    title = "Endotype vs meta-cluster overlap",
                    x = "Endotype",
                    y = "Meta cluster",
                    fill = "Donors"
                )
        }
    }

    meta_tables <- .hc_meta_report_tables(obj, detail = table_detail)
    meta_tables <- meta_tables[
        base::vapply(
            meta_tables,
            function(x) base::is.data.frame(x) && !base::is.null(x),
            logical(1)
        )
    ]

    out_dir <- NULL
    if (isTRUE(save_pdf) || isTRUE(save_tables)) {
        out_dir <- .hc_resolve_output_dir(hc)
    }

    if (isTRUE(save_pdf)) {
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_PCA.pdf")
            ),
            plot = p_pca,
            width = 7,
            height = 5,
            units = "in",
            device = grDevices::cairo_pdf
        )
        if (!is.null(p_umap)) {
            .hc_ggsave_pdf_png(
                filename = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, "_UMAP.pdf")
                ),
                plot = p_umap,
                width = 7,
                height = 5,
                units = "in",
                device = grDevices::cairo_pdf
            )
        }
        if (!is.null(p_cross)) {
            .hc_ggsave_pdf_png(
                filename = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, "_CrossTab.pdf")
                ),
                plot = p_cross,
                width = 6.5,
                height = 4.8,
                units = "in",
                device = grDevices::cairo_pdf
            )
        }
    }

    if (isTRUE(save_tables) && base::length(meta_tables) > 0) {
        if (is.null(out_dir)) {
            out_dir <- .hc_resolve_output_dir(hc)
        }
        tbl_prefix <- if (base::is.null(table_file_prefix) || !base::nzchar(
            base::as.character(table_file_prefix[[1]])
        )) {
            file_prefix
        } else {
            base::as.character(table_file_prefix[[1]])
        }
        if (identical(table_format, "xlsx") &&
            requireNamespace("openxlsx", quietly = TRUE)) {
            .hc_write_xlsx_atomic(
                x = meta_tables,
                file = base::file.path(
                    out_dir,
                    base::paste0(tbl_prefix, "_Meta_Clustering_Summary.xlsx")
                ),
                overwrite = TRUE
            )
        } else {
            if (identical(table_format, "xlsx") &&
                !requireNamespace("openxlsx", quietly = TRUE)) {
                warning(
                    "Package `openxlsx` not installed. Falling back to CSV for ",
                    "meta summary tables."
                )
            }
            for (nm in base::names(meta_tables)) {
                utils::write.csv(
                    x = meta_tables[[nm]],
                    file = base::file.path(
                        out_dir,
                        base::paste0(tbl_prefix, "_", nm, ".csv")
                    ),
                    row.names = FALSE
                )
            }
        }
    }

    list(pca = p_pca, umap = p_umap, cross_tab = p_cross, tables = meta_tables)
}

#' Plot consensus diagnostics for longitudinal meta-clustering
#'
#' Creates three consensus diagnostics:
#' 1) donor-by-donor consensus matrix heatmap (selected `k`)
#' 2) consensus metric trajectories across tested `k` (delta/PAC/coverage)
#' 3) donor stability distribution per meta-cluster.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with meta-clustering outputs.
#' @param save_pdf Logical. If `TRUE`, save plots as PDFs.
#' @param file_prefix Output filename prefix.
#' @param show_donor_labels Logical. If `TRUE`, print donor IDs on consensus
#'   heatmap axes.
#' @param save_table Logical. If `TRUE`, export consensus score table.
#' @param table_format One of `"xlsx"` or `"csv"`.
#'
#' @return A list with `consensus_heatmap`, optional `consensus_k`,
#'   optional `stability`, and optional `summary_table`.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )$hc
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2, nstart = 1, seed = 1)
#' hc <- hc_longitudinal_meta_clustering(
#'     hc,
#'     feature_source = "feature_matrix_used",
#'     k = 2:3,
#'     method = "kmeans",
#'     consensus = TRUE,
#'     seed = 1
#' )
#' p <- hc_plot_longitudinal_meta_consensus(
#'     hc,
#'     save_pdf = FALSE,
#'     save_table = FALSE
#' )
#' @export
hc_plot_longitudinal_meta_consensus <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_Meta_Consensus",
    show_donor_labels = FALSE,
    save_table = TRUE,
    table_format = c(
        "xlsx",
        "csv"
    )
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    table_format <- base::match.arg(table_format)
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) ||
        !isTRUE(obj$meta_consensus) ||
        is.null(obj$meta_consensus_matrix)) {
        stop(
            "Slot `",
            slot_name,
            "` has no consensus matrix. Run ",
            "`hc_longitudinal_meta_clustering(..., consensus = TRUE)` ",
            "first."
        )
    }
    if (is.null(obj$meta_cluster)) {
        stop("Slot `", slot_name, "` has no `meta_cluster` table.")
    }

    cons <- base::as.matrix(obj$meta_consensus_matrix)
    if (base::nrow(cons) == 0 || base::ncol(cons) == 0) {
        stop("Consensus matrix is empty.")
    }

    meta_cluster <- base::as.data.frame(
        obj$meta_cluster,
        stringsAsFactors = FALSE
    )
    if (!"donor" %in% base::colnames(meta_cluster)) {
        stop("`meta_cluster` table must contain a `donor` column.")
    }
    meta_cluster$donor <- base::as.character(meta_cluster$donor)
    meta_cluster <- meta_cluster[!base::is.na(meta_cluster$donor) & base::nzchar(meta_cluster$donor), , drop = FALSE]
    meta_cluster <- meta_cluster[!base::duplicated(
        meta_cluster$donor
    ), , drop = FALSE]
    donors_meta <- base::as.character(meta_cluster$donor)

    if (base::is.null(base::rownames(cons)) ||
        base::is.null(base::colnames(cons))) {
        if (base::length(donors_meta) == base::nrow(cons)) {
            base::rownames(cons) <- donors_meta
            base::colnames(cons) <- donors_meta
        } else {
            auto_ids <- base::paste0("D", base::seq_len(base::nrow(cons)))
            base::rownames(cons) <- auto_ids
            base::colnames(cons) <- auto_ids
        }
    }

    # Defensive clean-up for duplicate or mismatched row/column donor IDs.
    if (base::is.null(base::rownames(cons)) ||
        base::is.null(base::colnames(cons))) {
        stop("Consensus matrix must have row and column names.")
    }
    cons <- cons[!base::duplicated(base::rownames(cons)), , drop = FALSE]
    cons <- cons[, !base::duplicated(base::colnames(cons)), drop = FALSE]
    donors_cons <- base::intersect(base::rownames(cons), base::colnames(cons))
    donors <- base::intersect(donors_cons, donors_meta)
    if (base::length(donors) < 3) {
        stop(
            "Too few overlapping donors between consensus matrix and ",
            "meta-cluster table."
        )
    }

    cons <- cons[donors, donors, drop = FALSE]
    cons[!base::is.finite(cons)] <- 0
    cons <- (cons + base::t(cons)) / 2
    diag(cons) <- 1

    meta_cluster <- meta_cluster[base::match(
        donors,
        meta_cluster$donor
    ), , drop = FALSE]
    meta_cluster$meta_cluster <- base::as.character(meta_cluster$meta_cluster)
    lv <- base::sort(base::unique(meta_cluster$meta_cluster))
    pal <- .hc_distinct_palette(
        base::max(3L, base::length(lv))
    )[base::seq_along(lv)]
    pal <- stats::setNames(pal, lv)

    ord_idx <- integer(0)
    for (cl in lv) {
        idx <- base::which(meta_cluster$meta_cluster == cl)
        if (base::length(idx) <= 2) {
            ord_idx <- base::c(ord_idx, idx)
        } else {
            subc <- cons[idx, idx, drop = FALSE]
            subc[!base::is.finite(subc)] <- 0
            subc <- (subc + base::t(subc)) / 2
            dmat <- base::pmax(1 - subc, 0)
            dmat <- base::as.matrix(dmat)
            diag(dmat) <- 0
            local_order <- tryCatch(
                {
                    d <- stats::as.dist(dmat)
                    expected_len <- (base::nrow(
                        dmat
                    ) * (base::nrow(dmat) - 1)) / 2
                    if (base::length(d) != expected_len) {
                        stop("Invalid dist length for within-cluster ordering.")
                    }
                    stats::hclust(d, method = "average")$order
                },
                error = function(e) base::seq_len(base::length(idx))
            )
            ord_idx <- base::c(ord_idx, idx[local_order])
        }
    }
    if (base::length(ord_idx) == 0) {
        ord_idx <- base::seq_along(donors)
    }
    donor_order <- donors[ord_idx]
    cons_ord <- cons[donor_order, donor_order, drop = FALSE]
    cluster_order <- meta_cluster$meta_cluster[base::match(
        donor_order,
        meta_cluster$donor
    )]

    hm_df <- base::as.data.frame(
        base::as.table(cons_ord),
        stringsAsFactors = FALSE
    )
    base::colnames(hm_df) <- c("donor_row", "donor_col", "consensus")
    hm_df$donor_row <- base::factor(
        base::as.character(hm_df$donor_row),
        levels = donor_order
    )
    hm_df$donor_col <- base::factor(
        base::as.character(hm_df$donor_col),
        levels = donor_order
    )
    hm_df$consensus <- as.numeric(hm_df$consensus)

    p_heat <- ggplot2::ggplot(
        hm_df,
        ggplot2::aes(x = donor_col, y = donor_row, fill = consensus)
    ) +
        ggplot2::geom_tile(color = NA) +
        ggplot2::coord_fixed() +
        ggplot2::scale_fill_gradientn(
            colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
            limits = c(0, 1),
            oob = function(x, ...) base::pmin(base::pmax(x, 0), 1)
        ) +
        .hc_theme_pub(base_size = 10.5) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.title = ggplot2::element_blank(),
            axis.text.x = if (isTRUE(show_donor_labels)) ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5) else ggplot2::element_blank(),
            axis.text.y = if (isTRUE(show_donor_labels)) ggplot2::element_text(size = 5) else ggplot2::element_blank(),
            axis.ticks = if (isTRUE(show_donor_labels)) ggplot2::element_line() else ggplot2::element_blank(),
            legend.position = "right"
        ) +
        ggplot2::labs(
            title = "Consensus co-assignment matrix (selected meta-k)",
            subtitle = base::paste0(
                "k = ", as.integer(obj$meta_best_k[[1]]),
                " | runs = ", as.integer(obj$meta_consensus_runs[[1]]),
                " | sample frac = ", base::formatC(
                    as.numeric(obj$meta_consensus_sample_fraction[[1]]),
                    format = "f",
                    digits = 2
                ),
                " | feature frac = ", base::formatC(
                    as.numeric(obj$meta_consensus_feature_fraction[[1]]),
                    format = "f",
                    digits = 2
                )
            ),
            fill = "Consensus"
        )

    rl <- base::rle(cluster_order)
    if (base::length(rl$lengths) > 1) {
        b <- base::cumsum(rl$lengths)
        b <- b[-base::length(b)]
        if (base::length(b) > 0) {
            p_heat <- p_heat +
                ggplot2::geom_vline(
                    xintercept = b + 0.5,
                    color = "white",
                    linewidth = 0.45
                ) +
                ggplot2::geom_hline(
                    yintercept = b + 0.5,
                    color = "white",
                    linewidth = 0.45
                )
        }
    }

    p_k <- NULL
    summary_tbl <- NULL
    if (!is.null(obj$meta_score_table)) {
        sc <- base::as.data.frame(
            obj$meta_score_table,
            stringsAsFactors = FALSE
        )
        if ("k" %in% base::colnames(sc)) {
            sc$selected <- as.integer(sc$k) == as.integer(obj$meta_best_k[[1]])
            summary_tbl <- sc

            metric_cols <- c("consensus_delta", "pac", "observed_pair_fraction")
            metric_cols <- metric_cols[metric_cols %in% base::colnames(sc)]
            if (base::length(metric_cols) > 0) {
                long_list <- base::lapply(
                    metric_cols,
                    function(m) {
                        base::data.frame(
                            k = as.numeric(sc$k),
                            metric = m,
                            value = as.numeric(sc[[m]]),
                            selected = sc$selected,
                            stringsAsFactors = FALSE
                        )
                    }
                )
                k_long <- base::do.call(base::rbind, long_list)
                metric_labels <- c(
                    consensus_delta = "Delta (within - between, higher better)",
                    pac = "PAC (lower better)",
                    observed_pair_fraction = "Observed pair fraction (higher better)"
                )
                k_long$metric <- base::factor(
                    k_long$metric,
                    levels = metric_cols,
                    labels = metric_labels[metric_cols]
                )

                p_k <- ggplot2::ggplot(k_long, ggplot2::aes(x = k, y = value)) +
                    ggplot2::geom_line(color = "#2F4F4F", linewidth = 0.85) +
                    ggplot2::geom_point(
                        ggplot2::aes(color = selected, size = selected),
                        show.legend = FALSE
                    ) +
                    ggplot2::geom_vline(
                        xintercept = as.numeric(obj$meta_best_k[[1]]),
                        linetype = "dashed",
                        color = "#B22222",
                        linewidth = 0.7
                    ) +
                    ggplot2::scale_color_manual(
                        values = c("FALSE" = "#2F4F4F", "TRUE" = "#B22222")
                    ) +
                    ggplot2::scale_size_manual(
                        values = c("FALSE" = 2.1, "TRUE" = 3.1)
                    ) +
                    ggplot2::facet_wrap(~metric, ncol = 1, scales = "free_y") +
                    .hc_theme_pub(base_size = 10.5) +
                    ggplot2::labs(
                        title = "Consensus diagnostics across candidate k",
                        x = "k",
                        y = NULL
                    )
            }
        }
    }

    p_stability <- NULL
    if ("stability" %in% base::colnames(meta_cluster)) {
        stb <- base::data.frame(
            donor = base::as.character(meta_cluster$donor),
            meta_cluster = base::factor(
                base::as.character(meta_cluster$meta_cluster),
                levels = lv
            ),
            stability = .hc_as_numeric_safely(meta_cluster$stability),
            stringsAsFactors = FALSE
        )
        stb <- stb[base::is.finite(stb$stability), , drop = FALSE]
        if (base::nrow(stb) > 0) {
            p_stability <- ggplot2::ggplot(
                stb,
                ggplot2::aes(
                    x = meta_cluster,
                    y = stability,
                    fill = meta_cluster
                )
            ) +
                ggplot2::geom_boxplot(
                    width = 0.62,
                    alpha = 0.40,
                    outlier.shape = NA,
                    color = "black",
                    linewidth = 0.45
                ) +
                ggplot2::geom_jitter(
                    shape = 21,
                    color = "black",
                    size = 2.2,
                    alpha = 0.90,
                    width = 0.12,
                    height = 0
                ) +
                ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
                .hc_theme_pub(base_size = 11) +
                ggplot2::theme(legend.position = "none") +
                ggplot2::labs(
                    title = "Donor consensus stability by meta-cluster",
                    x = "Meta cluster",
                    y = "Stability"
                )
        }
    }

    out_dir <- NULL
    if (isTRUE(save_pdf) || isTRUE(save_table)) {
        out_dir <- .hc_resolve_output_dir(hc)
    }

    if (isTRUE(save_pdf)) {
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_Matrix.pdf")
            ),
            plot = p_heat,
            width = 7.5,
            height = 6.5,
            units = "in",
            device = grDevices::cairo_pdf
        )
        if (!is.null(p_k)) {
            .hc_ggsave_pdf_png(
                filename = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, "_KDiagnostics.pdf")
                ),
                plot = p_k,
                width = 7.2,
                height = 7.2,
                units = "in",
                device = grDevices::cairo_pdf
            )
        }
        if (!is.null(p_stability)) {
            .hc_ggsave_pdf_png(
                filename = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, "_Stability.pdf")
                ),
                plot = p_stability,
                width = 6.4,
                height = 4.8,
                units = "in",
                device = grDevices::cairo_pdf
            )
        }
    }

    if (isTRUE(save_table) && !is.null(summary_tbl)) {
        if (is.null(out_dir)) {
            out_dir <- .hc_resolve_output_dir(hc)
        }
        if (identical(table_format, "xlsx") &&
            requireNamespace("openxlsx", quietly = TRUE)) {
            .hc_write_xlsx_atomic(
                x = list(Consensus_K_Table = summary_tbl),
                file = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, "_Summary.xlsx")
                ),
                overwrite = TRUE
            )
        } else {
            if (identical(table_format, "xlsx") &&
                !requireNamespace("openxlsx", quietly = TRUE)) {
                warning(
                    "Package `openxlsx` not installed. Falling back to CSV for ",
                    "consensus summary table."
                )
            }
            utils::write.csv(
                x = summary_tbl,
                file = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, "_Summary.csv")
                ),
                row.names = FALSE
            )
        }
    }

    list(
        consensus_heatmap = p_heat,
        consensus_k = p_k,
        stability = p_stability,
        summary_table = summary_tbl
    )
}

#' Plot module trajectories by donor meta-cluster
#'
#' Creates module-wise wave plots after meta-clustering: faint donor
#' trajectories
#' plus bold meta-cluster mean trajectories.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with meta-clustering outputs.
#' @param save_pdf Logical. If `TRUE`, save PDF.
#' @param file_prefix Output filename prefix.
#' @param donor_alpha Alpha for donor-level trajectories.
#' @param donor_linewidth Line width for donor-level trajectories.
#' @param mean_linewidth Line width for meta-cluster mean lines.
#' @param mean_point_size Point size for meta-cluster mean points.
#' @param facet_ncol Number of facet columns.
#' @param free_y Logical. If `TRUE`, use free y-axis scales per module.
#' @param square_panels Logical. If `TRUE`, use square facet panels.
#' @param value_mode One of `"scaled_mean_vst"` or `"expression"`. The default
#'   scales module values within each module before plotting.
#' @param value_range Optional numeric vector of length 2 giving the y-axis
#'   range for `value_mode = "scaled_mean_vst"`. Defaults to `c(-2, 2)`. Use
#'   `NULL` to keep the automatic range.
#' @param save_width,save_height Optional PDF width/height in inches.
#'
#' @return A list with one ggplot object (`meta_module_waves`).
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )$hc
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2, nstart = 1, seed = 1)
#' hc <- hc_longitudinal_meta_clustering(
#'     hc,
#'     feature_source = "feature_matrix_used",
#'     k = 2:3,
#'     method = "kmeans",
#'     consensus = TRUE,
#'     seed = 1
#' )
#' p <- hc_plot_longitudinal_meta_module_waves(hc, save_pdf = FALSE)
#' @export
hc_plot_longitudinal_meta_module_waves <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_pdf = TRUE,
    file_prefix = "Longitudinal_Meta_ModuleWaves",
    donor_alpha = 0.13,
    donor_linewidth = 0.28,
    mean_linewidth = 1.2,
    mean_point_size = 1.9,
    facet_ncol = 4,
    free_y = TRUE,
    square_panels = TRUE,
    value_mode = c(
        "scaled_mean_vst",
        "expression"
    ),
    value_range = c(-2, 2),
    save_width = NULL,
    save_height = NULL
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    value_mode <- base::match.arg(value_mode)
    if (!is.null(value_range)) {
        value_range <- .hc_as_numeric_safely(value_range)
        if (base::length(value_range) != 2 ||
            !base::all(base::is.finite(value_range))) {
            stop("`value_range` must be NULL or a numeric vector of length 2.")
        }
        value_range <- sort(value_range)
    }
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) ||
        is.null(obj$meta_cluster) ||
        is.null(obj$donor_time_module)) {
        stop(
            "Slot `",
            slot_name,
            "` does not contain required meta-clustering trajectory data."
        )
    }

    tr <- base::as.data.frame(obj$donor_time_module, stringsAsFactors = FALSE)
    mc <- base::as.data.frame(obj$meta_cluster, stringsAsFactors = FALSE)
    tr <- base::merge(
        tr,
        mc[, c("donor", "meta_cluster"), drop = FALSE],
        by = "donor",
        all = FALSE,
        sort = FALSE
    )
    if (base::nrow(tr) == 0) {
        stop("No overlap between trajectory donors and meta-cluster donors.")
    }

    if (!is.null(obj$time_levels)) {
        tr$time <- base::factor(
            base::as.character(tr$time),
            levels = base::as.character(obj$time_levels),
            ordered = TRUE
        )
    }

    module_levels <- base::sort(base::unique(base::as.character(tr$module)))
    module_lookup <- NULL
    if (!is.null(obj$module_lookup) &&
        "module" %in% base::colnames(obj$module_lookup)) {
        module_lookup <- base::as.data.frame(
            obj$module_lookup,
            stringsAsFactors = FALSE
        )
        module_lookup <- .hc_reorder_module_lookup_natural(module_lookup)
        ml <- base::as.character(module_lookup$module)
        module_levels <- ml[ml %in% module_levels]
    }
    if (is.null(module_lookup) || base::nrow(module_lookup) == 0) {
        module_lookup <- base::data.frame(
            module = module_levels,
            module_color = "grey60",
            stringsAsFactors = FALSE
        )
    }
    mod_col <- .hc_module_color_map(
        module_lookup = module_lookup,
        module_levels = module_levels
    )

    tr$module <- base::factor(
        base::as.character(tr$module),
        levels = module_levels
    )
    tr$meta_cluster <- base::as.character(tr$meta_cluster)
    tr$donor <- base::as.character(tr$donor)

    tr$value_plot <- as.numeric(tr$value)
    if (identical(value_mode, "scaled_mean_vst")) {
        split_idx <- base::split(
            base::seq_len(base::nrow(tr)),
            base::as.character(tr$module)
        )
        for (idx in split_idx) {
            vv <- .hc_as_numeric_safely(tr$value_plot[idx])
            if (base::length(vv) == 0) {
                next
            }
            sd_v <- stats::sd(vv, na.rm = TRUE)
            if (is.finite(sd_v) && sd_v > 0) {
                tr$value_plot[idx] <- as.numeric(base::scale(vv))
            } else {
                tr$value_plot[idx] <- 0
            }
        }
    }

    mean_df <- stats::aggregate(
        value_plot ~ module + time + meta_cluster,
        data = tr,
        FUN = base::mean
    )
    mc_levels <- base::sort(base::unique(base::as.character(tr$meta_cluster)))
    tr$meta_cluster <- base::factor(tr$meta_cluster, levels = mc_levels)
    mean_df$meta_cluster <- base::factor(
        base::as.character(mean_df$meta_cluster),
        levels = mc_levels
    )

    pal <- grDevices::hcl.colors(
        base::max(3, base::length(mc_levels)),
        palette = "Dark 3"
    )[base::seq_along(mc_levels)]
    pal <- stats::setNames(pal, mc_levels)

    y_lab <- if (identical(value_mode, "scaled_mean_vst")) {
        "Scaled mean variance-stabilized expression"
    } else {
        if (!is.null(obj$value_label) &&
            base::nzchar(as.character(obj$value_label[[1]]))) {
            as.character(obj$value_label[[1]])
        } else {
            "Module mean expression"
        }
    }

    p <- ggplot2::ggplot(
        tr,
        ggplot2::aes(
            x = time,
            y = value_plot,
            group = donor,
            color = meta_cluster
        )
    ) +
        ggplot2::geom_line(
            alpha = donor_alpha,
            linewidth = donor_linewidth,
            show.legend = FALSE
        ) +
        ggplot2::geom_line(
            data = mean_df,
            mapping = ggplot2::aes(y = value_plot, group = meta_cluster),
            linewidth = mean_linewidth
        ) +
        ggplot2::geom_point(
            data = mean_df,
            mapping = ggplot2::aes(y = value_plot, group = meta_cluster),
            size = mean_point_size
        ) +
        .hc_module_facet_wrap(
            module_levels = module_levels,
            mod_col = mod_col,
            ncol = facet_ncol,
            scales = if (isTRUE(free_y)) "free_y" else "fixed",
            facets = ~module
        ) +
        ggplot2::scale_color_manual(values = pal, drop = FALSE) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::theme(
            aspect.ratio = if (isTRUE(square_panels)) 1 else NULL,
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        ) +
        ggplot2::labs(
            title = "Module trajectories by meta-cluster",
            x = "Timepoint",
            y = y_lab,
            color = "Meta cluster"
        )
    if (identical(value_mode, "scaled_mean_vst") && !is.null(value_range)) {
        p <- p + ggplot2::coord_cartesian(ylim = value_range)
    }
    p <- .hc_colorize_module_strips(
        p = p,
        module_levels = module_levels,
        mod_col = mod_col
    )

    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)
        w <- if (is.null(save_width)) {
            if (isTRUE(square_panels)) 10 else 12
        } else {
            as.numeric(save_width[[1]])
        }
        h <- if (is.null(save_height)) {
            if (isTRUE(square_panels)) w else 8
        } else {
            as.numeric(save_height[[1]])
        }
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, ".pdf")
            ),
            plot = p,
            width = w,
            height = h,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }

    list(meta_module_waves = p)
}

#' Plot endotype-to-meta-cluster flow as Sankey diagram
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with `donor_cluster` and `meta_cluster`.
#' @param save_html Logical. If `TRUE`, save widget to HTML.
#' @param file_prefix Output filename prefix.
#'
#' @return A list with `sankey` htmlwidget (or `NULL` if unavailable) and
#'   `links` table.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_step1_module_donor(
#'     hc,
#'     donor_col = "donor",
#'     time_col = "timepoint",
#'     time_levels = c("T1", "T2"),
#'     k = 2,
#'     nstart = 1,
#'     cap_runs = 1,
#'     impute = FALSE,
#'     seed = 1
#' )$hc
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2, nstart = 1, seed = 1)
#' hc <- hc_longitudinal_meta_clustering(
#'     hc,
#'     feature_source = "feature_matrix_used",
#'     k = 2:3,
#'     method = "kmeans",
#'     consensus = TRUE,
#'     seed = 1
#' )
#' p <- hc_plot_longitudinal_endotype_meta_flow(hc, save_html = FALSE)
#' @export
hc_plot_longitudinal_endotype_meta_flow <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    save_html = TRUE,
    file_prefix = "Longitudinal_Endotype_Meta_Flow"
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj) ||
        is.null(obj$donor_cluster) ||
        is.null(obj$meta_cluster)) {
        stop(
            "Slot `",
            slot_name,
            "` must contain `donor_cluster` and `meta_cluster`."
        )
    }

    tmp <- base::merge(
        obj$donor_cluster[, c("donor", "endotype"), drop = FALSE],
        obj$meta_cluster[, c("donor", "meta_cluster"), drop = FALSE],
        by = "donor",
        all = FALSE
    )
    if (base::nrow(tmp) == 0) {
        stop("No overlapping donors between endotypes and meta-clusters.")
    }
    links <- stats::aggregate(
        donor ~ endotype + meta_cluster,
        data = tmp,
        FUN = base::length
    )
    base::colnames(links)[base::colnames(links) == "donor"] <- "value"

    sankey <- NULL
    if (requireNamespace("networkD3", quietly = TRUE)) {
        lhs <- base::sort(base::unique(base::as.character(links$endotype)))
        rhs <- base::sort(base::unique(base::as.character(links$meta_cluster)))
        node_names <- base::c(
            base::paste0("Endotype: ", lhs),
            base::paste0("Meta: ", rhs)
        )
        nodes <- base::data.frame(name = node_names, stringsAsFactors = FALSE)
        src <- base::match(
            base::paste0("Endotype: ", links$endotype),
            nodes$name
        ) - 1L
        trg <- base::match(
            base::paste0("Meta: ", links$meta_cluster),
            nodes$name
        ) - 1L
        link_df <- base::data.frame(
            source = as.integer(src),
            target = as.integer(trg),
            value = as.numeric(links$value),
            stringsAsFactors = FALSE
        )
        sankey <- networkD3::sankeyNetwork(
            Links = link_df,
            Nodes = nodes,
            Source = "source",
            Target = "target",
            Value = "value",
            NodeID = "name",
            fontSize = 12,
            nodeWidth = 30
        )

        if (isTRUE(save_html) &&
            requireNamespace("htmlwidgets", quietly = TRUE)) {
            out_dir <- .hc_resolve_output_dir(hc)
            htmlwidgets::saveWidget(
                widget = sankey,
                file = base::file.path(
                    out_dir,
                    base::paste0(file_prefix, ".html")
                ),
                selfcontained = TRUE
            )
        }
    } else {
        warning(
            "Package `networkD3` not installed; Sankey widget was not created."
        )
    }

    list(sankey = sankey, links = links)
}
