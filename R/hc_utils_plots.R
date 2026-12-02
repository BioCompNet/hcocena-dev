#' Helper Function To Plot TF Enrichment
#' @noRd
plot_TF <- function(hubs_df, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    # get column order from module heatmap:
    heatmap_info <- .hc_heatmap_cache_info(
        hcobject[["integrated_output"]][["cluster_calc"]]
    )
    co <- heatmap_info$col_order
    if (is.null(co) || length(co) == 0) {
        co <- base::colnames(
            hcobject[["integrated_output"]][["GFC_all_layers"]][, -base::ncol(hcobject[["integrated_output"]][["GFC_all_layers"]]), drop = FALSE]
        )
    }

    colname_state <- new.env(parent = emptyenv())
    colname_state$final_colnames <- NULL
    hub_exp <- base::apply(hubs_df, 2, function(x) {
        genes <- x[!x == " "]
        if (base::length(genes) == 0) {
            return(NULL)
        }

        out <- base::lapply(base::seq_along(hcobject[["layers"]]), function(l) {
            exp <- hcobject[["data"]][[base::paste0(
                "set",
                l,
                "_counts"
            )]][genes, ]
            mean_exp <- base::lapply(base::unique(
                hcobject[["data"]][[base::paste0("set", l, "_anno")]][[hcobject[["global_settings"]][["voi"]]]]
            ), function(c) {
                samples <- base::rownames(
                    hcobject[["data"]][[base::paste0("set", l, "_anno")]][hcobject[["data"]][[base::paste0("set", l, "_anno")]][[hcobject[["global_settings"]][["voi"]]]] == c, ]
                )
                tmp <- dplyr::select(exp, samples) %>% base::rowMeans()
            }) %>%
                base::do.call(base::cbind, .) %>%
                base::as.data.frame()
            base::colnames(mean_exp) <- base::unique(
                hcobject[["data"]][[base::paste0("set", l, "_anno")]][[hcobject[["global_settings"]][["voi"]]]]
            ) %>% base::as.character()
            l_co <- co[co %in% base::colnames(mean_exp)]
            colname_state$final_colnames <- c(
                colname_state$final_colnames,
                l_co
            )

            mean_exp <- mean_exp[, l_co]

            return(mean_exp)
        }) %>% base::do.call(base::cbind, .)

        return(out)
    })
    title_plot <- base::names(hub_exp)[1]
    hub_exp <- hub_exp[[1]][stats::complete.cases(hub_exp[[1]]), ]
    base::colnames(hub_exp) <- colname_state$final_colnames


    p <- ComplexHeatmap::Heatmap(base::as.matrix(hub_exp),
        show_column_names = TRUE,
        show_row_names = TRUE,
        border = "black",
        col = grDevices::colorRampPalette(
            base::rev(RColorBrewer::brewer.pal(n = 7, name = "BrBG"))
        )(50),
        cluster_columns = FALSE, cluster_rows = FALSE, rect_gp = grid::gpar(
            col = "black"
        ),
        heatmap_legend_param = list(title = ""),
        width = grid::unit(5, "cm"),
        height = grid::unit(7, "cm"),
        row_names_gp = grid::gpar(fontsize = 8),
        column_names_gp = grid::gpar(fontsize = 8), column_title = title_plot
    )
    return(.hc_heatmap_release_env(p))
}

#' Change Colour Transparency
#'
#' @param color String. Name of the colour.
#' @param alpha Integer between 1 and 100, giving the alpha value (saturation)
#'   of the target colour. Default is 100.
#' @noRd
makeTransparent <- function(color, alpha = 100) {
    newColor <- grDevices::col2rgb(color)
    transp <- base::apply(newColor, 2, function(rgbdata) {
        grDevices::rgb(
            red = rgbdata[1], green = rgbdata[2],
            blue = rgbdata[3], alpha = alpha, maxColorValue = 255
        )
    })
    return(transp)
}

#' Plot Boxplots From A List Of Dataframes As Input
#' @noRd
boxplot_from_list <- function(data, log_2, bool_plot, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    plts <- list()

    for (x in base::seq_along(data)) {
        if (methods::is(data[[x]], "DataFrame")) {
            data[[x]] <- base::as.data.frame(data[[x]])
        } else if (base::is.matrix(data[[x]])) {
            data[[x]] <- base::as.data.frame(data[[x]])
        }

        if (!base::is.data.frame(data[[x]])) {
            stop("Your list needs to contain data frames only!")
        }

        plts[[x]] <- boxplot_from_df(
            data[[x]],
            it = hcobject[["layers_names"]][x],
            log_2 = log_2,
            bool_plot = bool_plot,
            hcobject = hcobject
        )
    }
    return(plts)
}

#' Plot Boxplots From A Dataframe As Input
#' @noRd
boxplot_from_df <- function(data, it = NULL, log_2, bool_plot, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    # in case of large data set inform the user about the plots being split:
    if (base::ncol(data) > 50) {
        message(
            "To avoid over-crowded plots, several plots will be created ",
            "with up to 50 samples each."
        )
    }

    if (log_2 == TRUE) {
        data[data < 1] <- NA

        data <- base::log(data, base = 2)
    }

    # if there are less than 50 samples, the data can be plotted in one plot:
    if (base::ncol(data) <= 50) {
        bp_df <- base::data.frame(
            values = base::unlist(data),
            sample = base::rep(base::colnames(data), each = base::nrow(data))
        )

        p <- ggplot2::ggplot(bp_df, ggplot2::aes(x = sample, y = values)) +
            ggplot2::geom_boxplot(fill = "gray90", color = "deepskyblue4") +
            ggplot2::theme_bw() +
            ggplot2::ggtitle(it) +
            ggplot2::theme(
                axis.text.x = ggplot2::element_text(
                    angle = 90,
                    hjust = 1,
                    vjust = 0.5
                ),
                text = ggplot2::element_text(size = 10)
            )

        .hc_export_ggplot_file(
            file = .hc_output_file(
                base::paste0("Sample_distribution_bp_", it, ".pdf"),
                hcobject = hcobject
            ),
            plot = p,
            width = 17,
            height = 7.8
        )

        return(p)

        # if there are more samples, the plots need to be split up to improve
        # readability
    } else {
        # find the best suitable number of boxplots per plot to make the figures
        # as balanced as possible (e.g. when there are 51 columns, we would not
        # want a figure with 50 boxplots and another figure with just one
        # boxplot but rather one with 26 boxplots and one with 25)
        n <- find_best_mod(nc = base::ncol(data), ref = 50)

        plts <- list()
        # plot each plot:
        for (x in base::seq_len((base::ncol(data) %/% n) + 1)) {
            start <- ((x - 1) * n) + 1

            end <- x * n

            if (start > base::ncol(data)) {
                break()
            }

            if (end > base::ncol(data)) {
                end <- base::ncol(data)
            }

            bp_df <- base::data.frame(
                values = base::unlist(data[, start:end]),
                sample = base::rep(
                    base::colnames(data[, start:end]),
                    each = base::nrow(data)
                )
            )

            p <- ggplot2::ggplot(bp_df, ggplot2::aes(x = sample, y = values)) +
                ggplot2::geom_boxplot(fill = "gray90", color = "deepskyblue4") +
                ggplot2::theme_bw() +
                ggplot2::ggtitle(it) +
                ggplot2::theme(
                    axis.text.x = ggplot2::element_text(
                        angle = 90,
                        hjust = 1,
                        vjust = 0.5
                    ),
                    text = ggplot2::element_text(size = 10)
                )

            .hc_export_ggplot_file(
                file = .hc_output_file(
                    base::paste0("Sample_distribution_bp_", it, "_", x, ".pdf"),
                    hcobject = hcobject
                ),
                plot = p,
                width = 10,
                height = 8
            )

            plts[[x]] <- p
        }
        return(plts)
    }
}

#' Plot Frequency Distributions From A List Of Dataframes As Input
#' @noRd
freqdist_plot_from_list <- function(data, log_2, bool_plot, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    plts <- list()

    for (x in base::seq_along(data)) {
        if (methods::is(data[[x]], "DataFrame")) {
            data[[x]] <- base::as.data.frame(data[[x]])
        } else if (base::is.matrix(data[[x]])) {
            data[[x]] <- base::as.data.frame(data[[x]])
        }

        if (!base::is.data.frame(data[[x]])) {
            stop("Your list needs to contain data frames only!")
        }

        plts[[x]] <- freqdist_plot_from_df(
            data = data[[x]],
            log_2 = log_2,
            it = hcobject[["layers_names"]][x],
            bool_plot = bool_plot,
            hcobject = hcobject
        )
    }

    return(plts)
}

#' Plot Frequency Distributions From A Dataframe As Input
#' @noRd
freqdist_plot_from_df <- function(data, log_2, bool_plot, it = NULL, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (base::ncol(data) > 42) {
        message(
            "A high number of samples was detected. Frequency ",
            "distributions are saved per sample."
        )
    }

    if (log_2 == TRUE) {
        data[data < 1] <- NA

        data <- base::log(data, base = 2)
    }

    plts <- list()
    out_path <- .hc_output_dir(hcobject = hcobject)

    for (x in base::seq_len(base::ncol(data))) {
        sample_name <- base::colnames(data)[x]
        vals <- data[[x]]
        xmax <- .hc_max_finite(vals)
        if (!is.finite(xmax) || xmax <= 0) {
            xmax <- 1
        }

        p <- ggplot2::ggplot(
            data[, x, drop = FALSE],
            ggplot2::aes(x = data[[x]])
        ) +
            ggplot2::geom_density(
                ggplot2::aes(y = ggplot2::after_stat(count)),
                fill = "lightgray"
            ) +
            ggplot2::geom_vline(
                ggplot2::aes(
                    xintercept = base::mean(
                        data[[x]][stats::complete.cases(data[[x]])]
                    )
                ),
                linetype = "dashed",
                linewidth = 0.6,
                color = "#FC4E07"
            ) +
            ggplot2::xlab(sample_name) +
            ggplot2::xlim(base::c(0, xmax)) +
            ggplot2::theme_bw() +
            ggplot2::theme(text = ggplot2::element_text(size = 10)) +
            ggplot2::ggtitle(it)

        safe_sample <- gsub("[^A-Za-z0-9._-]+", "_", sample_name)
        .hc_export_ggplot_file(
            file = base::file.path(
                out_path,
                base::paste0(
                    "Sample_distribution_freq_",
                    it,
                    "_",
                    safe_sample,
                    ".pdf"
                )
            ),
            plot = p,
            width = 7,
            height = 5
        )

        plts[[sample_name]] <- p
    }

    return(plts)
}

#' Plot List Of Plots
#' @noRd
plot_list_of_plots <- function(plts) {
    for (j in base::seq_along(plts)) {
        tmp <- plts[[j]]

        if (inherits(tmp, "ggplot")) {
            graphics::plot(tmp)
        } else {
            if (base::is.list(tmp)) {
                for (k in base::seq_along(tmp)) {
                    if (inherits(tmp[[k]], "ggplot")) {
                        graphics::plot(tmp[[k]])
                    } else {
                        .hc_display_object(patchwork::wrap_plots(tmp[[k]]))
                    }
                }
            } else {
                .hc_display_object(patchwork::wrap_plots(tmp))
            }
        }
    }
}

#' Split A Number In Well-Balanced Way
#' @noRd
find_best_mod <- function(nc, ref) {
    mods <- NULL

    for (x in base::seq_len(ref)) {
        mods <- dplyr::bind_rows(mods, base::data.frame(x = x, mod = nc %% x))
    }

    mods <- mods[!base::duplicated(mods$mod), ]

    mods <- mods[mods$mod == base::max(mods$mod), "x"][1]

    return(mods)
}

#' Filter Integrated Network For Non-White Genes
#' @noRd
network_filt <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    gtc <- .hc_gene_to_cluster_impl(hcobject = hcobject)
    network <- hcobject[["integrated_output"]][["merged_net"]]
    del_v <- igraph::V(network)$name[!igraph::V(network)$name %in% gtc$gene]
    network <- igraph::delete_vertices(network, del_v)
    return(network)
}
