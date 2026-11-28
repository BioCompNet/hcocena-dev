#' For each sample calculates the mean expression per cluster
#' @param set An integer. Number of the dataset, for which samples the means
#'   should be calculated.
#' @param standardize A Boolean. If `TRUE`, each module row is z-scored across
#'   samples, so modules are compared on a common scale instead of on their
#'   absolute expression level. Default `FALSE` keeps the raw means.
#' @noRd
sample_wise_cluster_expression <- function(set, standardize = FALSE, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    gtc <- .hc_gene_to_cluster_impl(hcobject = hcobject)
    counts <- hcobject[["data"]][[base::paste0("set", set, "_counts")]]
    modules <- base::unique(gtc$color[!gtc$color == "white"])

    # Modules are built on the *integrated* network, so they routinely contain
    # genes that were not measured in this particular layer. `counts` is a
    # matrix in the S4 pipeline, where indexing by an unknown row name is a hard
    # "subscript out of bounds" error (a data.frame would have yielded NA rows,
    # which is what the complete.cases() guard below was written for). Restrict
    # to the genes actually present, and keep the matrix 2-dimensional so
    # modules with a single remaining gene do not collapse to a vector.
    available <- base::rownames(counts)
    n_samples <- base::ncol(counts)

    cluster_means <- base::lapply(modules, function(c) {
        genes <- dplyr::filter(gtc, color == c) %>% dplyr::pull(., "gene")
        genes <- base::intersect(genes, available)
        if (base::length(genes) == 0) {
            return(base::rep(NA_real_, n_samples))
        }
        tmp <- counts[genes, , drop = FALSE]
        tmp <- tmp[stats::complete.cases(tmp), , drop = FALSE]
        if (base::nrow(tmp) == 0) {
            return(base::rep(NA_real_, n_samples))
        }
        base::colMeans(tmp)
    }) %>%
        base::do.call(base::rbind, .) %>%
        base::as.data.frame()

    base::rownames(cluster_means) <- modules
    base::colnames(cluster_means) <- base::colnames(counts)

    if (isTRUE(standardize)) {
        # Row-wise z-score. Raw module means carry each module's absolute
        # expression level, so a highly expressed module dominates any
        # comparison made across modules. Rows with no variance (or a single
        # sample) are left centred at zero rather than turned into NaN.
        m <- base::as.matrix(cluster_means)
        centre <- base::rowMeans(m, na.rm = TRUE)
        m <- m - centre
        spread <- base::apply(m, 1, stats::sd, na.rm = TRUE)
        spread[!base::is.finite(spread) | spread == 0] <- 1
        m <- m / spread
        cluster_means <- base::as.data.frame(m)
        base::rownames(cluster_means) <- modules
        base::colnames(cluster_means) <- base::colnames(counts)
    }

    return(cluster_means)
}

#' Hub Node Detection
#'
#' Subroutine to .hc_find_hubs_driver().
#' @noRd
hub_node_detection <- function(
    cluster, top, save, tree_layout, TF_only, plot,
    label = NULL, hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    # `cluster` selects the subnetwork by colour; `label` is what the user sees
    # (module label such as "M2.1"). Falls back to the colour when not supplied.
    if (base::is.null(label) || base::length(label) == 0 ||
        base::is.na(label[[1]]) || !base::nzchar(
        base::as.character(label[[1]])
    )) {
        label <- cluster
    }
    label <- base::as.character(label[[1]])
    # extract chosen cluster as an isolated network:
    g <- cluster_to_network(cluster = cluster, hcobject = hcobject)
    # determine hub nodes:
    hub_out <- get_hub_nodes(
        network = g,
        top = top,
        TF_only = TF_only,
        hcobject = hcobject
    )

    # rank_df <- hub_out$rank_df
    if (base::nrow(hub_out$rank_df) == 0) {
        return(hub_out)
    }

    # vertex size: non-hubs small & uniform, hubs scaled by their combined
    # centrality rank so the strongest hub reads as the largest node.
    rank_lookup <- stats::setNames(hub_out$rank_df$sum, hub_out$rank_df$node)
    hub_sums <- rank_lookup[hub_out$hub_nodes]
    hub_sizes <- if (base::length(hub_sums) > 0 &&
        base::diff(base::range(hub_sums, na.rm = TRUE)) > 0) {
        scales::rescale(hub_sums, to = base::c(6, 14))
    } else {
        base::rep(9, base::length(hub_sums))
    }
    base::names(hub_sizes) <- hub_out$hub_nodes
    vertex_size <- base::vapply(igraph::V(g)$name, function(node) {
        if (node %in% hub_out$hub_nodes) hub_sizes[[node]] else 2.5
    }, FUN.VALUE = base::numeric(1))

    # layout:
    if (cluster == "all") {
        l <- hcobject[["integrated_output"]][["cluster_calc"]][["layout"]]
    } else {
        l <- .hc_hub_network_layout(g, tree_layout = tree_layout)
        base::rownames(l) <- igraph::V(g)$name
    }


    # set some new node attributes:
    igraph::V(g)$size <- vertex_size
    igraph::V(g)$label <- NA
    igraph::V(g)$color <- hub_out$colour_df$colour
    # fade the non-hub background so the (fully opaque) hub nodes stand out.
    is_hub <- igraph::V(g)$name %in% hub_out$hub_nodes
    if (base::any(!is_hub)) {
        igraph::V(g)$color[!is_hub] <- grDevices::adjustcolor(
            igraph::V(g)$color[!is_hub],
            alpha.f = 0.5
        )
    }
    # plot network: modern ggplot2 style by default, with a graceful fallback to
    # the classic base-graphics renderer when ggrepel is unavailable or the user
    # opts out via options(hcocena.hub_network_style = "classic").
    use_modern <- !base::identical(
        base::getOption("hcocena.hub_network_style", "modern"), "classic"
    ) && .hc_has_modern_hub_plot_deps()
    if (use_modern) {
        .hc_hub_network_modern_plot(
            network = g,
            hub_nodes = hub_out$hub_nodes,
            gene_ranks = base::seq_along(hub_out$hub_nodes),
            layout = l,
            centrality = stats::setNames(
                hub_out$rank_df$sum,
                hub_out$rank_df$node
            ),
            title = base::c(label, top),
            save = save,
            plot = plot, hcobject = hcobject
        )
    } else {
        network_with_labels(
            network = g,
            gene_labels = hub_out$hub_nodes,
            gene_ranks = base::seq_along(hub_out$hub_nodes),
            l = l,
            label_offset = 10,
            title = base::c(label, top),
            save = save,
            plot = plot, hcobject = hcobject
        )
    }


    return(hub_out)
}

#' Cluster To Network
#'
#' Extracts a cluster as a standalone network.
#' @noRd
cluster_to_network <- function(cluster, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    gtc <- .hc_gene_to_cluster_impl(
        hcobject = hcobject
    ) %>% dplyr::filter(., color == cluster)
    g <- hcobject[["integrated_output"]][["merged_net"]]
    g <- igraph::delete_vertices(
        g,
        igraph::V(g)$name[!igraph::V(g)$name %in% gtc$gene]
    )

    return(g)
}

#' Get Hub Nodes
#'
#' Subroutine to .hc_find_hubs_driver().
#' @noRd
.hc_hub_tf_filter_genes <- function(TF_only = FALSE, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    if (base::identical(TF_only, FALSE)) {
        return(NULL)
    }
    if (!base::is.character(TF_only) ||
        base::length(TF_only) != 1 ||
        base::is.na(TF_only) ||
        !base::nzchar(base::trimws(TF_only))) {
        stop(
            "`TF_only` must be FALSE, \"all\", or one ",
            "transcription-factor category.",
            call. = FALSE
        )
    }
    TF_only <- base::trimws(TF_only)

    tf_table <- hcobject[["supplementary_data"]][["TF"]]
    if (base::is.null(tf_table) ||
        base::length(tf_table) == 0 ||
        base::is.null(base::dim(tf_table)) ||
        base::nrow(tf_table) == 0 ||
        base::ncol(tf_table) == 0) {
        stop(
            "`TF_only = \"",
            TF_only,
            "\"` requires a non-empty transcription-factor reference in ",
            "`hc@supplementary$TF`.",
            call. = FALSE
        )
    }
    tf_table <- base::as.data.frame(tf_table, stringsAsFactors = FALSE)

    organism <- hcobject[["global_settings"]][["organism"]]
    if (base::is.null(organism) ||
        base::length(organism) != 1 ||
        base::is.na(organism[[1]]) ||
        !base::nzchar(base::trimws(base::as.character(organism[[1]])))) {
        stop(
            "A single non-empty organism setting is required for ",
            "`TF_only` filtering.",
            call. = FALSE
        )
    }
    organism <- base::trimws(base::as.character(organism[[1]]))
    organism_columns <- base::grep(
        organism,
        base::colnames(tf_table),
        ignore.case = TRUE,
        value = TRUE
    )
    exact_columns <- base::colnames(tf_table)[
        base::tolower(base::colnames(tf_table)) == base::tolower(organism)
    ]
    if (base::length(exact_columns) == 1) {
        organism_column <- exact_columns[[1]]
    } else if (base::length(organism_columns) == 1) {
        organism_column <- organism_columns[[1]]
    } else if (base::length(organism_columns) == 0) {
        stop(
            "No transcription-factor reference column matches organism `",
            organism,
            "`.",
            call. = FALSE
        )
    } else {
        stop(
            "Multiple transcription-factor reference columns match organism `",
            organism,
            "`: ",
            base::paste(organism_columns, collapse = ", "),
            ".",
            call. = FALSE
        )
    }

    tf_rows <- tf_table
    if (!base::identical(TF_only, "all")) {
        if (base::ncol(tf_table) < 2) {
            stop(
                "A categorized `TF_only` filter requires a category column ",
                "in the ",
                "transcription-factor reference.",
                call. = FALSE
            )
        }
        category_column <- base::colnames(tf_table)[base::ncol(tf_table)]
        available_categories <- base::unique(
            base::as.character(tf_table[[category_column]])
        )
        available_categories <- available_categories[
            !base::is.na(
                available_categories
            ) & base::nzchar(available_categories)
        ]
        if (!(TF_only %in% available_categories)) {
            stop(
                "Unknown `TF_only` category `",
                TF_only,
                "`. Available categories are: ",
                base::paste(base::sort(available_categories), collapse = ", "),
                ".",
                call. = FALSE
            )
        }
        tf_rows <- tf_table[
            base::as.character(tf_table[[category_column]]) == TF_only, ,
            drop = FALSE
        ]
    }

    genes <- base::trimws(base::as.character(tf_rows[[organism_column]]))
    genes <- base::unique(genes[!base::is.na(genes) & base::nzchar(genes)])
    if (base::length(genes) == 0) {
        stop(
            "The requested transcription-factor filter contains no genes ",
            "for organism `",
            organism,
            "`.",
            call. = FALSE
        )
    }
    genes
}

get_hub_nodes <- function(
    network = hcobject[["integrated_output"]][["merged_net"]],
    top = 10,
    TF_only = FALSE, hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    tf_genes <- .hc_hub_tf_filter_genes(TF_only, hcobject = hcobject)
    rank_df <- combined_centrality(network = network)
    if (!"node" %in% base::colnames(rank_df) ||
        base::all(
            base::is.na(rank_df$node) | !base::nzchar(
                base::as.character(rank_df$node)
            )
        )) {
        rank_df$node <- base::rownames(rank_df)
    }

    if (!base::is.null(tf_genes)) {
        rank_df <- dplyr::filter(rank_df, node %in% tf_genes)
    }

    if (top > base::nrow(rank_df)) {
        hub_nodes <- rank_df %>% dplyr::pull(., "node")
    } else {
        hub_nodes <- rank_df[base::seq_len(top), ] %>% dplyr::pull(., "node")
    }

    if (base::nrow(rank_df) == 0) {
        message("No hubs found for this cluster.")
        return(list(rank_df = rank_df, colour_df = NULL, hub_nodes = hub_nodes))
    }
    colour_df <- centrality_colours(rank_df = rank_df, network = network)

    return(
        list(rank_df = rank_df, colour_df = colour_df, hub_nodes = hub_nodes)
    )
}

#' Combined Centrality Measure
#'
#' Subroutine to .hc_find_hubs_driver().
#' @noRd
combined_centrality <- function(network) {
    dc <- weighted_DC(network)
    cc <- weighted_CC(network)
    bc <- weighted_BC(network)
    node_names <- igraph::V(network)$name
    if (base::is.null(node_names) ||
        base::length(node_names) != igraph::vcount(network)) {
        node_names <- igraph::V(network) %>% base::as.character()
    }

    rank_df <- base::data.frame(
        dc = base::rank(base::unname(dc), ties.method = "average"),
        cc = base::rank(base::unname(cc), ties.method = "average"),
        bc = base::rank(base::unname(bc), ties.method = "average"),
        node = base::as.character(node_names),
        stringsAsFactors = FALSE
    )

    rank_df$sum <- base::apply(
        rank_df[, c("dc", "cc", "bc"), drop = FALSE],
        1,
        base::sum
    )
    rank_df$id <- igraph::V(network) %>% base::as.character()

    # order based on highest rank (strongest hub candidates):
    rank_df <- rank_df[base::order(rank_df$sum, decreasing = TRUE), ]
    base::rownames(rank_df) <- rank_df$node
    return(rank_df)
}

.hc_graph_edge_weights <- function(network, default = 1) {
    edge_n <- igraph::ecount(network)
    if (edge_n == 0) {
        return(base::numeric())
    }
    w <- igraph::edge_attr(network, "weight", index = igraph::E(network))
    if (base::is.null(w)) {
        return(base::rep(default, edge_n))
    }
    w <- .hc_as_numeric_safely(w)
    if (base::length(w) != edge_n) {
        w <- base::rep(default, edge_n)
    }
    w[!base::is.finite(w)] <- default
    w
}

.hc_graph_distance_weights <- function(
    network,
    weights = .hc_graph_edge_weights(
        network
    ),
    eps = 1e-8
) {
    if (base::length(weights) == 0) {
        return(NULL)
    }

    if (base::all(weights >= 0, na.rm = TRUE) &&
        base::all(weights <= 1, na.rm = TRUE)) {
        dist_w <- 1 - weights
    } else {
        w_min <- .hc_min_finite(weights)
        w_max <- .hc_max_finite(weights)
        if (!base::is.finite(w_min) ||
            !base::is.finite(w_max) ||
            w_min == w_max) {
            dist_w <- base::rep(1, base::length(weights))
        } else {
            scaled_w <- (weights - w_min) / (w_max - w_min)
            dist_w <- 1 - scaled_w
        }
    }

    dist_w[!base::is.finite(dist_w)] <- 1
    base::pmax(dist_w, eps)
}

#' Hub Network Layout
#'
#' Layout for the per-cluster hub networks. Prefers graphlayouts' stress layout
#' (deterministic, cleanly separates components, avoids the hairball/cutoff
#' issues of `layout.lgl`), falling back to a weighted Fruchterman-Reingold and
#' finally `layout.lgl` so behaviour degrades gracefully when graphlayouts is
#' unavailable or a layout cannot be computed.
#' @noRd
.hc_hub_network_layout <- function(g, tree_layout = FALSE) {
    if (base::isTRUE(tree_layout)) {
        return(igraph::layout_as_tree(g))
    }
    weights <- .hc_graph_edge_weights(g)
    l <- .hc_with_seed(1L, tryCatch(
        {
            if (base::requireNamespace("graphlayouts", quietly = TRUE)) {
                graphlayouts::layout_with_stress(g)
            } else {
                igraph::layout_with_fr(g, weights = weights)
            }
        },
        error = function(e) NULL
    ))
    if (base::is.null(l) ||
        !base::is.matrix(l) ||
        base::nrow(l) != igraph::vcount(g)) {
        l <- igraph::layout.lgl(g)
    }
    l
}

#' Rescale A Network Layout To A Stable Coordinate Range
#'
#' Maps layout coordinates into a `[0, target]` box while preserving the aspect
#' ratio (the larger of the two spans is scaled to `target`). This decouples
#' downstream label placement -- which uses an absolute offset -- from the
#' native coordinate scale of the layout backend, so stress/FR layouts are no
#' longer squished into a thin strip the way a fixed offset against their small
#' coordinate range would cause.
#' @noRd
.hc_rescale_layout <- function(l, target = 100) {
    l <- base::as.matrix(l)
    if (base::nrow(l) == 0) {
        return(l)
    }
    rng_x <- base::range(l[, 1], na.rm = TRUE)
    rng_y <- base::range(l[, 2], na.rm = TRUE)
    span <- base::max(base::diff(rng_x), base::diff(rng_y))
    if (!base::is.finite(span) || span <= 0) {
        return(l)
    }
    scale <- target / span
    l[, 1] <- (l[, 1] - rng_x[1]) * scale
    l[, 2] <- (l[, 2] - rng_y[1]) * scale
    l
}

#' Weighted Degree Centrality
#'
#' Caclulates the weighted degree centrality of a node. Modified to be weighted
#' from https://doi.org/10.1155/2019/9728742.
#' @noRd
weighted_DC <- function(network) {
    message("Calculating weighted degree centrality.")
    if (igraph::vcount(network) == 0) {
        return(base::numeric())
    }

    weights <- .hc_graph_edge_weights(network)
    total_weight <- base::sum(weights)
    if (!base::is.finite(total_weight) || total_weight <= 0) {
        total_weight <- base::max(1, igraph::ecount(network))
        weights <- if (igraph::ecount(network) > 0) base::rep(1, igraph::ecount(network)) else base::numeric()
    }

    strengths <- igraph::strength(
        graph = network,
        vids = igraph::V(network),
        mode = "all",
        loops = FALSE,
        weights = if (base::length(weights) == 0) NULL else weights
    )
    out <- strengths / total_weight
    stats::setNames(
        base::as.numeric(out),
        base::as.character(igraph::V(network))
    )
}

#' Weighted Closeness Centrality
#'
#' Caclulates the weighted closeness centrality of a node. Modified to be
#' weighted from https://doi.org/10.1155/2019/9728742.
#' @noRd
weighted_CC <- function(network) {
    message("Calculating weighted closeness centrality.")
    if (igraph::vcount(network) == 0) {
        return(base::numeric())
    }
    if (igraph::vcount(network) == 1) {
        return(stats::setNames(0, base::as.character(igraph::V(network))))
    }

    if (igraph::count_components(network) > 1) {
        message(
            "Module consists of disconnected components. Closeness is ",
            "computed on reachable vertices only."
        )
    }

    dist_weights <- .hc_graph_distance_weights(network)
    out <- igraph::closeness(
        graph = network,
        vids = igraph::V(network),
        mode = "all",
        weights = dist_weights,
        normalized = FALSE
    )
    out[!base::is.finite(out)] <- 0
    stats::setNames(
        base::as.numeric(out),
        base::as.character(igraph::V(network))
    )
}

#' Weighted Betweenness Centrality
#'
#' Caclulates the weighted betweenness centrality of a node. Modified to be
#' weighted from https://doi.org/10.1155/2019/9728742.
#' @noRd
weighted_BC <- function(network) {
    message("Calculating weighted betweenness centrality.")
    if (igraph::vcount(network) == 0) {
        return(base::numeric())
    }
    if (igraph::ecount(network) == 0 || igraph::vcount(network) <= 2) {
        out <- base::rep(0, igraph::vcount(network))
        return(stats::setNames(out, base::as.character(igraph::V(network))))
    }

    dist_weights <- .hc_graph_distance_weights(network)
    out <- igraph::betweenness(
        graph = network,
        v = igraph::V(network),
        directed = FALSE,
        weights = dist_weights,
        normalized = FALSE
    )
    out[!base::is.finite(out)] <- 0
    stats::setNames(
        base::as.numeric(out),
        base::as.character(igraph::V(network))
    )
}

#' Colours Based On Centrality
#'
#' Subroutine to .hc_find_hubs_driver().
#' @noRd
centrality_colours <- function(rank_df, network) {
    mypalette <- grDevices::colorRampPalette(
        base::c("#FEE8C8", "#FC8D59", "#B30000")
    )
    colour_df <- base::data.frame(
        sum = rank_df$sum,
        id = rank_df$id,
        colour = (mypalette(base::max(rank_df$sum))[rank_df$sum])
    )
    colour_df <- colour_df[base::match(igraph::V(network), colour_df$id), ]
    return(colour_df)
}

#' Modern Hub-Network Renderer Dependencies
#'
#' TRUE when the optional packages for the ggplot2 hub-network style are
#' present.
#' @noRd
.hc_has_modern_hub_plot_deps <- function() {
    base::requireNamespace("ggplot2", quietly = TRUE) &&
        base::requireNamespace("ggrepel", quietly = TRUE)
}

#' Plot A Hub Network (Modern ggplot2 Style)
#'
#' Renders the per-cluster hub network as a clean ggplot2 figure: the full
#' network sits faintly in the background, the hub genes are drawn as bright
#' nodes sized and coloured by their combined centrality, and only the hubs are
#' labelled (directly at the node, with a white halo and short repelled
#' connectors via ggrepel). `coord_equal()` keeps the network undistorted.
#' Falls back to `network_with_labels()` is handled by the caller.
#' @noRd
.hc_hub_network_modern_plot <- function(
    network,
    hub_nodes,
    gene_ranks,
    layout,
    centrality,
    title,
    save,
    plot,
    label_fontsize = 3.6,
    node_size_range = base::c(
        3,
        8
    ), hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    plot_title <- base::paste0(
        "cluster '",
        title[1],
        "' hub genes [top ",
        title[2],
        "]"
    )

    node_names <- igraph::V(network)$name
    coords <- base::as.matrix(layout)
    if (!base::is.null(base::rownames(coords)) &&
        base::all(node_names %in% base::rownames(coords))) {
        coords <- coords[node_names, , drop = FALSE]
    }

    is_hub <- node_names %in% hub_nodes
    nodes_df <- base::data.frame(
        x = coords[, 1],
        y = coords[, 2],
        cent = base::as.numeric(centrality[node_names]),
        is_hub = is_hub,
        label = node_names,
        stringsAsFactors = FALSE
    )
    hubs_df <- nodes_df[nodes_df$is_hub, , drop = FALSE]
    bg_df <- nodes_df[!nodes_df$is_hub, , drop = FALSE]

    el <- igraph::as_edgelist(network, names = FALSE)
    edges_df <- if (base::nrow(el) > 0) {
        base::data.frame(
            x = coords[el[, 1], 1], y = coords[el[, 1], 2],
            xend = coords[el[, 2], 1], yend = coords[el[, 2], 2]
        )
    } else {
        base::data.frame(
            x = base::numeric(0), y = base::numeric(0),
            xend = base::numeric(0), yend = base::numeric(0)
        )
    }

    p <- ggplot2::ggplot()
    if (base::nrow(edges_df) > 0) {
        p <- p + ggplot2::geom_segment(
            data = edges_df,
            ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
            colour = "grey80", alpha = 0.18, linewidth = 0.15
        )
    }
    if (base::nrow(bg_df) > 0) {
        p <- p + ggplot2::geom_point(
            data = bg_df, ggplot2::aes(x = x, y = y),
            colour = "grey75", alpha = 0.45, size = 0.9
        )
    }
    p <- p +
        ggplot2::geom_point(
            data = hubs_df,
            ggplot2::aes(x = x, y = y, fill = cent, size = cent),
            shape = 21, colour = "white", stroke = 0.9
        ) +
        ggplot2::scale_fill_viridis_c(
            option = "rocket",
            direction = -1,
            end = 0.92,
            name = "centrality"
        ) +
        ggplot2::scale_size(range = node_size_range, guide = "none") +
        ggrepel::geom_text_repel(
            data = hubs_df,
            ggplot2::aes(x = x, y = y, label = label),
            fontface = "bold", size = label_fontsize, colour = "grey15",
            bg.color = "white", bg.r = 0.18,
            box.padding = 0.6, point.padding = 0.3, min.segment.length = 0,
            segment.colour = "grey55", segment.size = 0.3,
            max.overlaps = Inf, seed = 7
        ) +
        ggplot2::coord_equal(clip = "off") +
        ggplot2::labs(title = plot_title) +
        ggplot2::theme_void(base_size = 13) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                hjust = 0.5,
                face = "bold",
                size = 15
            ),
            plot.margin = ggplot2::margin(12, 18, 12, 18),
            legend.position = "right"
        )

    if (isTRUE(save)) {
        .hc_ggsave_pdf_png(
            filename = .hc_output_file(
                base::paste0("Hub_genes_", title[1], "_module_network.pdf"),
                hcobject = hcobject
            ),
            plot = p, width = 10, height = 9, bg = "white"
        )
    }
    if (isTRUE(plot)) {
        base::plot(p)
    }
    base::invisible(p)
}

#' Plots A Network With Labels
#'
#' Subroutine to .hc_find_hubs_driver().
#' @noRd
network_with_labels <- function(
    network,
    gene_labels,
    gene_ranks,
    l,
    label_offset,
    title,
    save,
    plot,
    hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    plot_title <- base::paste0(
        "cluster '",
        title[1],
        "' hub genes [top ",
        title[2],
        "]"
    )

    # Normalise the layout to a stable coordinate scale and derive the
    # side-label offset from the node spread. A fixed absolute offset squished
    # small-scale layouts (stress/FR) into a thin vertical strip because it
    # dwarfed the actual network extent; a proportional offset keeps a sensible
    # aspect ratio for any layout backend.
    l <- .hc_rescale_layout(l)
    label_offset <- 0.55 * base::diff(base::range(l[, 1]))

    new_genes_df <- base::data.frame(
        name = base::paste0("label_", base::seq_along(gene_labels)),
        label = gene_labels %>% base::as.character()
    )
    new_indeces <- base::match(
        new_genes_df$label,
        igraph::get.vertex.attribute(network)$name
    )
    new_genes_df$coords_x <- l[new_indeces, 1]
    new_genes_df$coords_y <- l[new_indeces, 2]
    # Split the labels into the left/right (and up/down) columns around the
    # median of the *hub* positions instead of all nodes, so the two columns
    # stay roughly balanced even when the hubs cluster on one side of the
    # layout.
    mean_coord_x <- stats::median(new_genes_df$coords_x, na.rm = TRUE)
    mean_coord_y <- stats::median(new_genes_df$coords_y, na.rm = TRUE)
    left_up <- dplyr::filter(
        new_genes_df,
        coords_x <= mean_coord_x & coords_y >= mean_coord_y
    ) %>% dplyr::pull(., label)
    left_down <- dplyr::filter(
        new_genes_df,
        coords_x <= mean_coord_x & coords_y < mean_coord_y
    ) %>% dplyr::pull(., label)
    right_up <- dplyr::filter(
        new_genes_df,
        coords_x > mean_coord_x & coords_y >= mean_coord_y
    ) %>% dplyr::pull(., label)
    right_down <- dplyr::filter(
        new_genes_df,
        coords_x > mean_coord_x & coords_y < mean_coord_y
    ) %>% dplyr::pull(., label)

    new_position_l <- base::matrix(base::cbind(
        base::rep(
            base::ceiling(base::min(l[, 1])) - label_offset,
            base::length(left_up) + base::length(left_down)
        ),
        base::seq(
            from = base::ceiling(
                base::max(l[, 2])
            ), to = base::ceiling(base::min(l[, 2])),
            length.out = base::length(left_up) + base::length(left_down)
        )
    ), ncol = 2)
    new_position_r <- base::matrix(base::cbind(
        base::rep(
            base::ceiling(base::max(l[, 1])) + label_offset,
            base::length(right_up) + base::length(right_down)
        ),
        base::seq(
            from = base::ceiling(
                base::max(l[, 2])
            ), to = base::ceiling(base::min(l[, 2])),
            length.out = base::length(right_up) + base::length(right_down)
        )
    ), ncol = 2)
    new_position <- base::rbind(new_position_l, new_position_r)

    base::colnames(new_position) <- base::colnames(l)
    l2 <- base::rbind(l, new_position) %>% base::as.matrix()
    new_genes_df_l <- new_genes_df[new_genes_df$label %in% base::c(
        left_up,
        left_down
    ), ]
    new_genes_df_l <- new_genes_df_l[base::order(
        new_genes_df_l$coords_y,
        decreasing = TRUE
    ), ]
    new_genes_df_r <- new_genes_df[new_genes_df$label %in% base::c(
        right_up,
        right_down
    ), ]
    new_genes_df_r <- new_genes_df_r[base::order(
        new_genes_df_r$coords_y,
        decreasing = TRUE
    ), ]
    new_genes_df <- base::rbind(new_genes_df_l, new_genes_df_r)

    network2 <- igraph::add.vertices(network,
        nv = base::length(new_genes_df$name),
        attr = list(name = new_genes_df$name)
    )
    new_labels <- base::lapply(igraph::get.vertex.attribute(
        network2
    )$name, function(x) {
        if (x %in% igraph::get.vertex.attribute(network)$name) {
            NA
        } else {
            tmp_label <- dplyr::filter(new_genes_df, name == x) %>%
                dplyr::pull(., "label")
            tmp_rank <- gene_ranks[base::match(tmp_label, gene_labels)]
            base::paste0(tmp_label, " [", tmp_rank, "]")
        }
    }) %>% base::unlist()

    igraph::V(network2)$label <- new_labels


    name_to_id <- base::data.frame(
        name = igraph::V(network2)$name,
        id = base::seq_along(igraph::V(network2)$name)
    )


    nti1 <- name_to_id[name_to_id$name %in% new_genes_df[, 1], ]
    base::rownames(nti1) <- nti1$name
    nti1 <- nti1[new_genes_df[, 1], ]

    nti2 <- name_to_id[name_to_id$name %in% new_genes_df[, 2], ]
    base::rownames(nti2) <- nti2$name
    nti2 <- nti2[new_genes_df[, 2], ]

    new_edges <- base::matrix(
        base::c(nti1$id, nti2$id),
        ncol = 2,
        byrow = FALSE
    )

    new_edges <- base::as.vector(base::t(new_edges))

    network2 <- igraph::add.edges(network2, new_edges)

    new_edge_color <- base::apply(igraph::get.edgelist(
        network2
    ), 1, function(x) {
        if (x[2] %in% base::as.character(new_genes_df$name)) {
            "black"
        } else {
            "lightgrey"
        }
    })

    # edge aesthetics: thin straight leader lines to the labels, co-expression
    # edges scaled by weight and gently curved to reduce overplotting.
    el <- igraph::get.edgelist(network2)
    is_leader_edge <- el[, 2] %in% base::as.character(new_genes_df$name)
    edge_weights <- .hc_graph_edge_weights(network2, default = NA_real_)
    net_w <- edge_weights[!is_leader_edge]
    new_edge_width <- base::rep(0.6, base::nrow(el))
    if (base::any(!is_leader_edge) &&
        base::diff(base::range(net_w, na.rm = TRUE)) > 0) {
        new_edge_width[!is_leader_edge] <- scales::rescale(
            net_w,
            to = base::c(0.3, 2.2)
        )
    } else if (base::any(!is_leader_edge)) {
        new_edge_width[!is_leader_edge] <- 0.8
    }
    new_edge_curved <- base::ifelse(is_leader_edge, 0, 0.12)

    vertex_shape <- base::lapply(igraph::V(network2)$name, function(x) {
        if (x %in% igraph::V(network)$name) {
            "circle"
        } else {
            "none"
        }
    }) %>% base::unlist()

    new_label_color <- base::lapply(
        igraph::get.vertex.attribute(network2)$name,
        function(x) {
            if (x %in% new_genes_df$name) {
                tmp_gene_n <- dplyr::filter(new_genes_df, name == x) %>%
                    dplyr::pull(., label)
                tfs <- hcobject[["supplementary_data"]][["TF"]][, base::grep(
                    base::colnames(hcobject[["supplementary_data"]][["TF"]]),
                    pattern = hcobject[["global_settings"]][["organism"]],
                    ignore.case = TRUE
                )]
                if (tmp_gene_n %in% tfs) {
                    "black"
                } else {
                    igraph::get.vertex.attribute(
                        network2,
                        name = "color",
                        index = tmp_gene_n
                    )
                }
            } else {
                NA
            }
        }
    ) %>% base::unlist()

    name_to_size <- base::data.frame(
        name = igraph::V(network)$name,
        size = igraph::V(network)$size
    )

    vertex_size <- base::lapply(igraph::V(network2)$name, function(x) {
        if (x %in% igraph::V(network)$name) {
            dplyr::filter(name_to_size, name == x) %>% dplyr::pull(., "size")
        } else {
            0
        }
    }) %>% base::unlist()

    # outline the hub nodes (the labelled genes) so they stand out from the
    # faded background; leave the rest borderless to avoid speckling dense
    # networks.
    is_hub_node <- igraph::V(network2)$name %in% base::as.character(gene_labels)
    vertex_frame_color <- base::ifelse(is_hub_node, "black", NA)

    # Normalise l2 into a centred square and plot with rescale = FALSE / asp =
    # 1. igraph's default per-axis rescale stretches each axis to [-1, 1]
    # independently; because the side labels widen only the x-range, that made
    # the network render roughly twice as tall as wide. Scaling both axes by the
    # same factor preserves the network's true aspect ratio. Centre the frame on
    # the network-node centroid (not the bounding-box midpoint) so the dense
    # core sits in the middle and a few peripheral nodes no longer pull the
    # composition off to one side. Scale both axes by the same factor to keep
    # the network undistorted (plotted with rescale = FALSE / asp = 1 below).
    net_rows <- base::seq_len(igraph::vcount(network))
    l2_cx <- stats::median(l2[net_rows, 1], na.rm = TRUE)
    l2_cy <- stats::median(l2[net_rows, 2], na.rm = TRUE)
    l2_scale <- base::max(
        base::diff(base::range(l2[, 1])),
        base::diff(base::range(l2[, 2]))
    ) / 2
    if (base::is.finite(l2_scale) && l2_scale > 0) {
        l2[, 1] <- (l2[, 1] - l2_cx) / l2_scale
        l2[, 2] <- (l2[, 2] - l2_cy) / l2_scale
    }
    # window reaches the farthest label on each axis (extra horizontal room for
    # the label text) so nothing is clipped while the core stays centred.
    x_reach <- base::max(base::abs(l2[, 1]), na.rm = TRUE)
    y_reach <- base::max(base::abs(l2[, 2]), na.rm = TRUE)
    plot_xlim <- base::c(-x_reach, x_reach) * 1.18
    plot_ylim <- base::c(-y_reach, y_reach) * 1.08
    if (!base::all(base::is.finite(plot_xlim)) || base::diff(plot_xlim) <= 0) {
        plot_xlim <- base::c(-1.2, 1.2)
    }
    if (!base::all(base::is.finite(plot_ylim)) || base::diff(plot_ylim) <= 0) {
        plot_ylim <- base::c(-1.2, 1.2)
    }

    if (save == TRUE) {
        .hc_export_single_page_plot(
            file = .hc_output_file(
                base::paste0("Hub_genes_", title[1], "_module_network.pdf"),
                hcobject = hcobject
            ),
            width = 20,
            height = 15,
            draw_fun = function() {
                igraph::plot.igraph(
                    network2,
                    vertex.size = vertex_size,
                    vertex.label = new_labels,
                    vertex.label.cex = 1.5,
                    layout = l2,
                    rescale = FALSE,
                    xlim = plot_xlim,
                    ylim = plot_ylim,
                    asp = 1,
                    vertex.label.dist = 1,
                    vertex.shape = vertex_shape,
                    vertex.frame.color = vertex_frame_color,
                    edge.color = new_edge_color,
                    edge.width = new_edge_width,
                    edge.curved = new_edge_curved,
                    vertex.label.color = new_label_color
                )
                graphics::title(plot_title, cex.main = 3)
            }
        )
    }
    if (plot) {
        igraph::plot.igraph(network2,
            vertex.size = vertex_size,
            vertex.label = new_labels,
            vertex.label.cex = 0.75,
            layout = l2,
            main = plot_title,
            vertex.label.dist = 1,
            vertex.shape = vertex_shape,
            rescale = FALSE, xlim = plot_xlim, ylim = plot_ylim, asp = 1,
            vertex.frame.color = vertex_frame_color,
            edge.color = new_edge_color,
            edge.width = new_edge_width, edge.curved = new_edge_curved,
            vertex.label.color = new_label_color
        )
    }
}
