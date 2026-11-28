#' Plot Degree Distribution
#'
#' A function that plot the degree distribution of each network after being cut
#' with the set cutoff values.
#' @noRd

.hc_plot_deg_dist_driver <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    for (x in base::seq_along(hcobject[["layers"]])) {
        if (!hcobject[["cutoff_vec"]][x] %in% hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["cutoff_stats"]][["cutoff"]]) {
            tmp_vec <- hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["cutoff_stats"]][["cutoff"]]
            cutoff_vec <- hcobject[["cutoff_vec"]]
            cutoff_vec[x] <- tmp_vec[base::which.min(
                base::abs(tmp_vec - hcobject[["cutoff_vec"]][x])
            )]
            hcobject <- .hc_set_hcobject_slot(
                hcobject,
                "cutoff_vec",
                cutoff_vec
            )
        }
        stats_calculated_optimal_cutoff <- hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["cutoff_stats"]][hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["cutoff_stats"]][["cutoff"]] == hcobject[["cutoff_vec"]][x], c("degree", "Probs")]

        stats <- hcobject[["layer_specific_outputs"]][[base::paste0("set", x)]][["part1"]][["cutoff_calc_out"]][["cutoff_stats_concise"]]
        stats$cut_off <- base::rownames(stats)
        stats <- stats[stats[["cut_off"]] == hcobject[["cutoff_vec"]][x], ]


        dd_plot_calculated_optimal <- ggplot2::ggplot(
            stats_calculated_optimal_cutoff,
            ggplot2::aes(x = base::log(degree), y = base::log(Probs))
        ) +
            ggplot2::geom_point() +
            ggplot2::geom_smooth(method = "lm") +
            ggplot2::theme_bw() +
            ggplot2::labs(
                x = "log(degree)",
                y = "log(Probs)",
                title = hcobject[["layers_names"]][x],
                subtitle = base::paste0(
                    "Cut-off: ",
                    hcobject[["cutoff_vec"]][x],
                    "; R^2: ",
                    base::round(stats[1], 3),
                    "; no. edges: ",
                    stats[2],
                    "; no. nodes: ",
                    stats[3],
                    "; no. networks: ",
                    stats[4]
                )
            )
        ggplot2::theme(
            plot.title = ggplot2::element_text(size = 14),
            plot.subtitle = ggplot2::element_text(size = 10)
        )

        .hc_display_object(dd_plot_calculated_optimal)
        .hc_export_ggplot_file(
            file = .hc_output_file(
                base::paste0(
                    "Degree_distribution_plot_",
                    hcobject[["layers_names"]][x],
                    "_",
                    hcobject[["cutoff_vec"]][x],
                    ".pdf"
                ),
                hcobject = hcobject
            ),
            plot = dd_plot_calculated_optimal,
            width = 10,
            height = 8
        )
    }
    .hc_legacy_out(hcobject, NULL)
}
