#' Plot PCA of top most variant
#'
#' Subroutine to .hc_PCA_algo_compare_driver().
#' @noRd
plot_PCA_topvar <- function(PCA_save_folder, cols = cols, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    plotlist <- list()
    pca_list <- list()
    for (i in base::seq_along(hcobject[["layers"]])) {
        pca_input <- .hc_pca_prepare_expression(
            hcobject[["layer_specific_outputs"]][[base::paste0("set", i)]][["part1"]][["topvar"]],
            layer_label = hcobject[["layers_names"]][i],
            scale_features = TRUE
        )
        pca <- stats::prcomp(pca_input, scale. = TRUE)
        pca.var <- pca$sdev^2
        pca.var.per <- base::data.frame(
            pc = base::seq_along(pca.var),
            val = base::round(pca.var / base::sum(pca.var) * 100, 1)
        )
        pc2 <- if (base::ncol(pca$x) >= 2) {
            pca$x[, 2]
        } else {
            base::rep(
                0,
                base::nrow(pca$x)
            )
        }
        pc2_var <- if (base::nrow(pca.var.per) >= 2) pca.var.per[2, 2] else 0
        pca.data <- base::data.frame(
            Sample = base::rownames(pca$x),
            X = pca$x[, 1],
            Y = pc2,
            Group = hcobject[["data"]][[base::paste0("set", i, "_anno")]][[hcobject[["global_settings"]][["voi"]]]]
        )

        num_colours <- base::length(
            base::unique(
                dplyr::pull(
                    hcobject[["data"]][[base::paste0("set", i, "_anno")]],
                    hcobject[["global_settings"]][["voi"]]
                )
            )
        )
        my_palette <- ggsci::pal_d3("category20")(20)

        if (base::is.null(cols)) {
            if (base::length(num_colours) > base::length(my_palette)) {
                my_colours <- grDevices::colorRampPalette(
                    my_palette
                )(num_colours)
            } else {
                my_colours <- my_palette[base::seq_len(num_colours)]
            }
        } else {
            my_colours <- cols
        }


        p <- ggplot2::ggplot(
            pca.data,
            ggplot2::aes(x = X, y = Y, col = Group, label = Sample)
        ) +
            ggplot2::geom_point(size = 4) +
            ggplot2::ylab(base::paste0("PC 2", " (", pc2_var, "%)")) +
            ggplot2::xlab(base::paste0("PC 1", " (", pca.var.per[1, 2], "%)")) +
            ggplot2::theme_bw() +
            ggplot2::ggtitle(
                base::paste0(hcobject[["layers_names"]][i], " by topvar")
            ) +
            ggplot2::scale_color_manual(values = my_colours)


        folder <- PCA_save_folder
        .hc_output_dir(folder, hcobject = hcobject)

        .hc_export_ggplot_file(
            file = .hc_output_file(
                base::paste0(
                    "PCA_topvar_",
                    hcobject[["layers_names"]][i],
                    ".pdf"
                ),
                folder,
                hcobject = hcobject
            ),
            plot = p,
            width = 10,
            height = 7
        )
        plotlist[[i]] <- p
        pca_list[[i]] <- pca
    }
    if (base::length(hcobject[["layers"]]) == 1) {
        cp <- cowplot::plot_grid(plotlist = plotlist, ncol = 1)
    } else {
        cp <- cowplot::plot_grid(plotlist = plotlist, ncol = 2, align = "hv")
    }
    graphics::plot(cp)
    return(pca_list)
}

#' Plot PCA based on cluster expressions
#'
#' Subroutine to .hc_PCA_algo_compare_driver().
#' @noRd
plot_PCA_cluster <- function(
    gtc = NULL,
    algo = NULL,
    PCA_save_folder,
    cols = cols,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    plotlist <- list()
    pca_list <- list()
    for (l in base::seq_along(hcobject[["layers"]])) {
        if (base::is.null(gtc)) {
            FC <- intra_sample_FC(l, hcobject = hcobject)
        } else {
            FC <- intra_sample_FC(l, gtc = gtc, hcobject = hcobject)
        }

        pca <- stats::prcomp(base::t(FC), scale = TRUE)
        pca.var <- pca$sdev^2
        pca.var.per <- base::data.frame(
            pc = base::seq_along(pca.var),
            val = base::round(pca.var / base::sum(pca.var) * 100, 1)
        )
        anno <- hcobject[["data"]][[base::paste0("set", l, "_anno")]]
        if (base::ncol(pca$x) == 1) {
            pca.data <- base::data.frame(
                Sample = base::rownames(pca$x),
                X = pca$x[, 1],
                Y = 0,
                Group = dplyr::pull(
                    anno,
                    hcobject[["global_settings"]][["voi"]]
                )
            )
        } else {
            pca.data <- base::data.frame(
                Sample = base::rownames(pca$x),
                X = pca$x[, 1],
                Y = pca$x[, 2],
                Group = dplyr::pull(
                    anno,
                    hcobject[["global_settings"]][["voi"]]
                )
            )
        }
        num_colours <- base::length(
            base::unique(
                dplyr::pull(
                    hcobject[["data"]][[base::paste0("set", l, "_anno")]],
                    hcobject[["global_settings"]][["voi"]]
                )
            )
        )
        my_palette <- ggsci::pal_d3("category20")(20)

        if (base::is.null(cols)) {
            if (base::length(num_colours) > base::length(my_palette)) {
                my_colours <- grDevices::colorRampPalette(
                    my_palette
                )(num_colours)
            } else {
                my_colours <- my_palette[base::seq_len(num_colours)]
            }
        } else {
            my_colours <- cols
        }


        p <- ggplot2::ggplot(
            pca.data,
            ggplot2::aes(x = X, y = Y, label = Sample, color = Group)
        ) +
            ggplot2::geom_point(size = 4) +
            ggplot2::scale_color_manual(values = my_colours) +
            ggplot2::theme_bw() +
            ggplot2::ggtitle(
                base::paste0(
                    hcobject[["layers_names"]][l],
                    " by module - ",
                    algo
                )
            ) +
            ggplot2::ylab(base::paste0("PC 2", " (", pca.var.per[2, 2], "%)")) +
            ggplot2::xlab(base::paste0("PC 1", " (", pca.var.per[1, 2], "%)"))
        plotlist[[l]] <- p
        pca_list[[l]] <- pca

        folder <- PCA_save_folder
        .hc_output_dir(folder, hcobject = hcobject)

        .hc_export_ggplot_file(
            file = .hc_output_file(
                base::paste0(
                    "PCA_module_",
                    hcobject[["layers_names"]][l],
                    "_",
                    algo,
                    ".pdf"
                ),
                folder,
                hcobject = hcobject
            ),
            plot = p,
            width = 10,
            height = 7
        )
    }
    if (base::length(hcobject[["layers"]]) == 1) {
        cp <- cowplot::plot_grid(plotlist = plotlist, ncol = 1)
    } else {
        cp <- cowplot::plot_grid(plotlist = plotlist, ncol = 2, align = "hv")
    }
    graphics::plot(cp)
    return(pca_list)
}

#' Calculate Intra-Sample Fold Changes
#'
#' Mean cluster exression from mean sample expression.
#' Subroutine to .hc_PCA_algo_compare_driver().
#' @noRd
intra_sample_FC <- function(l, gtc = NULL, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (base::is.null(gtc)) {
        gene_to_cluster <- .hc_gene_to_cluster_impl(hcobject = hcobject)
    } else {
        base::colnames(gtc) <- base::c("gene", "cluster")
        gene_to_cluster <- gtc
        gene_to_cluster$gene <- base::as.character(gene_to_cluster$gene)
        gene_to_cluster$cluster <- base::as.character(gene_to_cluster$cluster)
        base::colnames(gene_to_cluster) <- base::c("gene", "color")
    }


    counts <- hcobject[["data"]][[base::paste0("set", l, "_counts")]]

    mean_expression_per_sample <- base::apply(counts, 2, base::mean)

    mean_expression_per_cluster <- NULL

    for (c in base::unique(gene_to_cluster$color)) {
        if (!c == "white") {
            genes <- gene_to_cluster[gene_to_cluster$color == c, ] %>%
                dplyr::pull(., "gene")

            # drop = FALSE: a module with a single gene present in this layer
            # would otherwise collapse to a vector and break apply()
            filt_counts <- counts[base::rownames(
                counts
            ) %in% genes, , drop = FALSE]
            if (base::nrow(filt_counts) == 0) {
                next
            }
            tmp <- base::colMeans(filt_counts) %>%
                base::as.data.frame() %>%
                base::t() %>%
                base::as.data.frame()
            base::rownames(tmp) <- c
            base::colnames(tmp) <- base::colnames(counts)
            mean_expression_per_cluster <- base::rbind(
                mean_expression_per_cluster,
                tmp
            )
        }
    }
    mean_expression_per_cluster <- base::rbind(
        mean_expression_per_cluster,
        mean_expression_per_sample
    )
    FC_from_mean_per_cluster <- base::apply(
        mean_expression_per_cluster,
        2,
        function(x) {
            x / x[base::length(x)]
        }
    ) %>% base::as.data.frame()
    base::colnames(FC_from_mean_per_cluster) <- base::colnames(
        mean_expression_per_cluster
    )
    base::rownames(FC_from_mean_per_cluster) <- base::rownames(
        mean_expression_per_cluster
    )
    FC_from_mean_per_cluster <- FC_from_mean_per_cluster[base::seq_len(
        base::nrow(FC_from_mean_per_cluster) - 1L
    ), ]

    return(FC_from_mean_per_cluster)
}

#' Find New Control
#'
#' Detects sample subset with highest control content. Subroutine to
#' .hc_cut_hclust_impl().
#' @noRd
find_new_ctrl <- function(anno, l, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    ctrl_samples <- anno[base::grepl(
        hcobject[["global_settings"]][["control"]],
        anno[[base::paste0(hcobject[["global_settings"]][["voi"]], "_old")]],
        ignore.case = TRUE
    ), ] %>% base::rownames()
    new_cons <- base::unique(
        dplyr::pull(anno, hcobject[["global_settings"]][["voi"]])
    )

    maxvec <- base::lapply(new_cons, function(x) {
        tmp <- anno[anno[[hcobject[["global_settings"]][["voi"]]]] == x, ]
        l <- base::intersect(
            ctrl_samples,
            base::rownames(tmp)
        ) %>% base::length()
        return(l)
    }) %>% base::unlist()
    new_ctrl <- new_cons[base::which(maxvec == base::max(maxvec))[1]]
    message("New control: ", new_ctrl)
    anno[hcobject[["global_settings"]][["voi"]]][anno[hcobject[["global_settings"]][["voi"]]] == new_ctrl] <- base::paste0(hcobject[["layers_names"]][l], "_", hcobject[["global_settings"]][["control"]])
    return(anno)
}

#' Get Annotation Matrix
#'
#' Subroutine to .hc_col_anno_categorical_driver().
#' @noRd
get_anno_matrix <- function(variables, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    all_mats <- list()
    for (v in base::seq_along(variables)) {
        if (base::is.na(variables[v])) {
            names <- dplyr::pull(
                hcobject[["data"]][[base::paste0("set", v, "_anno")]],
                hcobject[["global_settings"]][["voi"]]
            ) %>% base::unique()
            layer_mat <- base::matrix(
                base::rep(
                    0,
                    base::length(
                        names[names %in% base::colnames(
                            hcobject[["integrated_output"]][["GFC_all_layers"]]
                        )]
                    )
                ),
                ncol = 1
            )
            base::rownames(layer_mat) <- names[names %in% base::colnames(
                hcobject[["integrated_output"]][["GFC_all_layers"]]
            )]
        } else {
            anno <- hcobject[["data"]][[base::paste0("set", v, "_anno")]]
            if (!variables[v] %in% colnames(anno)) {
                stop(
                    variables[v],
                    " is not a column name found in the annotation of dataset ",
                    v,
                    ". Please check the spelling."
                )
            }
            layer_mat <- NULL
            for (i in base::colnames(hcobject[["integrated_output"]][["GFC_all_layers"]])[!base::colnames(hcobject[["integrated_output"]][["GFC_all_layers"]]) == "Gene"]) {
                if (i %in% dplyr::pull(anno, hcobject[["global_settings"]][["voi"]])) {
                    tmp <- dplyr::filter(
                        anno,
                        base::as.vector(
                            anno[hcobject[["global_settings"]][["voi"]]] == i
                        )
                    ) %>%
                        dplyr::pull(., variables[v])

                    tmp <- base::table(tmp) %>%
                        base::t() %>%
                        base::as.data.frame()

                    tmp$Var1 <- NULL
                    base::colnames(tmp) <- c("var", "freq")
                    mat <- base::matrix(tmp$freq, nrow = 1, byrow = TRUE)
                    base::colnames(mat) <- tmp$var
                    base::rownames(mat) <- i
                    layer_mat <- dplyr::bind_rows(
                        base::as.data.frame(layer_mat),
                        base::as.data.frame(mat)
                    )
                }
            }
        }
        layer_mat[base::is.na(layer_mat)] <- 0
        layer_mat <- base::as.matrix(layer_mat)
        all_mats[[v]] <- layer_mat
    }
    return(all_mats)
}

#' Unify Matrices
#'
#' Subroutine to .hc_col_anno_categorical_driver().
#' @noRd
unify_mats <- function(mat_list) {
    merged_mat <- NULL
    new_rn <- NULL
    for (x in mat_list) {
        if (!base::is.null(merged_mat)) {
            if (base::all(base::colnames(merged_mat) %in% base::colnames(x))) {
                new_rn <- base::c(new_rn, base::rownames(x))
                x <- x[, base::colnames(merged_mat)]
                merged_mat <- base::rbind(merged_mat, x)
            } else {
                new_rn <- base::c(new_rn, base::rownames(x))
                merged_mat <- base::merge(
                    merged_mat,
                    x,
                    by = "row.names",
                    all = TRUE
                )
                merged_mat$Row.names <- NULL
            }
        } else {
            new_rn <- base::c(new_rn, base::rownames(x))
            merged_mat <- base::merge(
                merged_mat,
                x,
                by = "row.names",
                all = TRUE
            )
            merged_mat$Row.names <- NULL
        }
    }
    merged_mat[base::is.na(merged_mat)] <- 0
    merged_mat <- merged_mat[, base::colSums(merged_mat) > 0]
    base::rownames(merged_mat) <- new_rn
    return(merged_mat)
}
