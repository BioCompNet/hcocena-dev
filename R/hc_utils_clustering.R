#' Community detection algorithms that return the same partition on every run
#'
#' For these, repeating the clustering `no_of_iterations` times only costs time:
#' every replicate is byte-identical, so the stability vote is a no-op.
#' @noRd
.hc_deterministic_cluster_algos <- function() {
    base::c("cluster_fast_greedy", "cluster_walktrap")
}

#' Align the community labels of one partition to a reference partition
#'
#' Community detection returns arbitrary label *names*: run twice and the same
#' group of genes may be called "3" once and "7" the next time. Comparing the
#' raw labels across iterations - as the stability vote used to do - therefore
#' measures label permutation rather than clustering instability, and discards
#' most genes even when the partitions agree almost perfectly.
#'
#' This relabels `x` onto `reference` by greedily matching the pair of
#' communities with the largest overlap, then the next largest among what is
#' left, and so on. Source communities with no counterpart keep a distinct
#' `unmatched_*` label so genuine disagreement still registers.
#'
#' @param x Vector of community labels to relabel.
#' @param reference Vector of community labels to align to (same length).
#' @return A character vector of `x` expressed in `reference`'s labels.
#' @noRd
.hc_match_partition_labels <- function(x, reference) {
    x <- base::as.character(x)
    reference <- base::as.character(reference)
    if (base::length(x) != base::length(reference) || base::length(x) == 0) {
        return(x)
    }

    overlap <- base::table(x, reference)
    if (base::length(overlap) == 0) {
        return(x)
    }

    map <- stats::setNames(
        base::rep(NA_character_, base::nrow(overlap)),
        base::rownames(overlap)
    )
    remaining <- overlap
    while (base::any(remaining > 0)) {
        idx <- base::which(remaining == base::max(remaining), arr.ind = TRUE)
        r <- idx[1L, 1L]
        cc <- idx[1L, 2L]
        map[[base::rownames(remaining)[[r]]]] <- base::colnames(remaining)[[cc]]
        remaining[r, ] <- 0L
        remaining[, cc] <- 0L
    }

    unmatched <- base::is.na(map)
    if (base::any(unmatched)) {
        map[unmatched] <- base::paste0(
            "unmatched_",
            base::names(map)[unmatched]
        )
    }

    base::unname(map[x])
}

#' Leiden partition as a membership vector
#'
#' Runs the Leiden algorithm and returns a minimal `communities`-like list with
#' a 1-based `membership` vector named by vertex, so it can be used the same way
#' as the return value of the `igraph::cluster_*` functions.
#' @noRd
.hc_leiden_membership <- function(
    g, num_it, resolution, partition_type,
    seed = 168575L
) {
    tmp.partition <- leidenbase::leiden_find_partition(
        igraph = g,
        partition_type = partition_type,
        edge_weights = igraph::E(g)$weight,
        resolution = resolution,
        num_iter = num_it,
        seed = seed
    )

    # leidenbase already enumerates communities from 1 (the comment in the old
    # code claiming 0-based enumeration was wrong). Re-index through a factor so
    # the ids stay a gapless 1..K run even if the backend skips a number.
    membership <- base::as.integer(base::as.factor(tmp.partition$membership))
    base::names(membership) <- igraph::V(g)$name

    base::list(
        membership = membership,
        algorithm = "leiden",
        resolution = resolution,
        n.iter = num_it,
        names = igraph::V(g)$name
    )
}

#' Leiden Clustering
#'
#' Applies the Leiden community detection to the network and returns the
#' finished module table.
#' @param g The network, an igraph object.
#' @param num_it The number of iterations the algorithm is supposed to run.
#' @param resolution The resolution of the leiden clustering, higher values
#'   result in more clusters and vice versa (Default: 0.1).
#' @param partition_type Name of the partition type. Select from
#'   'CPMVertexPartition', 'ModularityVertexPartition',
#'   'RBConfigurationVertexPartition' and 'RBERVertexPartition'
#'   (Default: 'RBConfigurationVertexPartition').
#' @noRd
leiden_clustering <- function(g, num_it, resolution, partition_type, hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    color.cluster <- get_cluster_colours()

    # run Leiden algorithm ion network:
    partition <- .hc_leiden_membership(
        g = g, num_it = num_it, resolution = resolution,
        partition_type = partition_type
    )

    # extract found clusters and the genes belonging to them. NB:
    # `.hc_leiden_membership()` returns gapless 1-based ids. The previous code
    # added 1 on top of the already 1-based factor codes, so module ids started
    # at 2 and the first palette colour (coral) was never used.
    clusters_df <- base::data.frame(
        cluster = base::as.integer(partition$membership),
        gene = partition$names,
        stringsAsFactors = FALSE
    )

    # get gene counts per cluster:
    cluster_frequencies <- base::table(
        clusters_df$cluster
    ) %>% base::as.data.frame()

    # detect clusters large enough to be kept:
    clusters_to_keep <- dplyr::filter(
        cluster_frequencies,
        Freq >= hcobject[["global_settings"]][["min_nodes_number_for_cluster"]]
    ) %>%
        dplyr::pull(., "Var1")

    # define white clusters (those that are too small to be kept):
    clusters_df_white <- dplyr::filter(
        clusters_df,
        !cluster %in% clusters_to_keep
    )

    # remove white clusters:
    clusters_df <- dplyr::filter(clusters_df, cluster %in% clusters_to_keep)

    # inform how many clusters and accordingly how many genes were lost due to
    # insufficient cluster size:
    message(
        base::length(base::unique(clusters_df_white$cluster)),
        " cluster/s was/were smaller than the set minimum cluster ",
        "size and therefore discarded.",
        " This removes ",
        base::nrow(clusters_df_white),
        " genes."
    )


    out <- base::lapply(base::unique(clusters_df$cluster), function(x) {
        # extract genes present in current cluster:
        genes <- dplyr::filter(clusters_df, cluster == x) %>%
            dplyr::pull(., "gene")

        # cluster name:
        col_clusters <- base::paste0("cluster ", x)
        # number of genes in cluster:
        col_gene_no <- dplyr::filter(clusters_df, cluster == x) %>%
            base::nrow()
        # comma separated list of all genes in the cluster:
        col_gene_n <- genes %>% base::paste0(., collapse = ",")
        # is the cluster included in the network (i.e., is it large enough):
        col_cluster_included <- "yes"
        # cluster color:
        col_color <- color.cluster[x]
        # order of conditions for following GFC values:
        col_conditions <- .hc_gfc_condition_names(
            hcobject[["integrated_output"]][["GFC_all_layers"]]
        ) %>%
            base::paste0(., collapse = "#")
        # mean GFCs of the cluster genes per sample group:
        col_grp_means <- .hc_gfc_colmeans_for_genes(
            hcobject[["integrated_output"]][["GFC_all_layers"]],
            genes = genes
        ) %>%
            base::round(., digits = 3) %>%
            base::paste0(., collapse = ",")
        # collect all information:
        out <- base::data.frame(
            clusters = col_clusters,
            gene_no = col_gene_no,
            gene_n = col_gene_n,
            cluster_included = col_cluster_included,
            color = col_color,
            conditions = col_conditions,
            grp_means = col_grp_means,
            vertexsize = 3
        )
        return(out)
    }) %>% base::do.call(base::rbind, .)
    return(out)
}

#' Internal Function Used In cluster_calculation()
#' @noRd
cluster_calculation_internal <- function(
    graph_obj,
    algo,
    case,
    resolution,
    partition_type = "RBConfigurationVertexPartition",
    it = 2L,
    seed_offset = 0L
) {
    # `it` used to default to the free variable `no_of_iterations`, which does
    # not exist in the package namespace. The default is only forced in the
    # Leiden branch, so `cluster_algo = "auto"` ran five algorithms and then
    # died with "object 'no_of_iterations' not found" on cluster_leiden.
    if (algo == "cluster_leiden") {
        # leiden_clustering() returns the finished module *table*, which has no
        # $membership -- modularity() and case = "best" both need a membership
        # vector, so derive one here instead.
        #
        # `seed_offset` makes replicate runs differ. The caller used to vary the
        # *number of Leiden iterations* per replicate instead, which produced
        # runs under systematically different algorithm settings rather than
        # repeats of the same one. Varying the seed keeps replicates comparable
        # and the whole thing reproducible.
        cfg <- .hc_leiden_membership(
            g = graph_obj, num_it = it, resolution = resolution,
            partition_type = partition_type,
            seed = 168575L + base::as.integer(seed_offset)
        )
    } else {
        cfg <- base::getExportedValue("igraph", algo)(graph_obj)
    }

    mod_score <- igraph::modularity(graph_obj, base::as.numeric(cfg$membership))

    mod_df <- base::data.frame(
        modularity_score = mod_score,
        cluster_algorithm = algo,
        stringsAsFactors = FALSE
    )

    # making switch so that in the end when only the best algorithm is to be
    # used then the same function can be used
    output <- base::switch(case,
        best = cfg$membership,
        test = mod_df,
        final = cfg
    )

    message(algo, " algorithm tested")
    return(output)
}

#' Run All Clustering Algorithms
#'
#' Runs all clustering algorithms on the network and returns the clustering.
#' @noRd
run_all_cluster_algos <- function(hcobject) {
    on.exit(base::rm(hcobject), add = TRUE)
    output <- list()

    network <- hcobject[["integrated_output"]][["merged_net"]]

    cluster_algo_list <- base::c(
        "cluster_louvain",
        "cluster_fast_greedy",
        "cluster_infomap",
        "cluster_walktrap",
        "cluster_label_prop",
        "cluster_leiden"
    )


    color.cluster <- get_cluster_colours()


    current_algo <- NULL

    for (c in base::unique(
        hcobject[["integrated_output"]][["cluster_calc"]][["cluster_information"]]$color
    )) {
        genes <- dplyr::filter(
            hcobject[["integrated_output"]][["cluster_calc"]][["cluster_information"]],
            color == c
        ) %>%
            dplyr::pull(., "gene_n") %>%
            base::strsplit(., split = ",") %>%
            base::unlist(.)
        current_algo <- base::rbind(
            current_algo,
            base::data.frame(
                gene = genes,
                cluster = base::rep(c, base::length(genes))
            )
        )
    }

    current_algo$cluster <- base::as.factor(current_algo$cluster)

    output[[hcobject[["global_settings"]][["chosen_clustering_algo"]]]] <- current_algo

    for (a in cluster_algo_list[!cluster_algo_list == hcobject[["global_settings"]][["chosen_clustering_algo"]]]) {
        partition_df <- .hc_with_seed(1L, tryCatch(
            {
                if (a == "cluster_leiden") {
                    partition <- leidenAlg::leiden.community(graph = network)
                    partition_df <- base::data.frame(
                        gene = partition$names,
                        cluster = base::as.numeric(partition$membership)
                    )
                    partition_df$cluster <- partition_df$cluster + 1
                } else {
                    cfg <- base::getExportedValue("igraph", a)(network)
                    partition_df <- base::data.frame(
                        gene = igraph::get.vertex.attribute(network)$name,
                        cluster = cfg$membership
                    )
                }
                partition_df
            },
            error = function(e) {
                warning(
                    "Skipping `", a, "` in `run_all_cluster_algos()`: ",
                    base::conditionMessage(e),
                    call. = FALSE
                )
                NULL
            }
        ))

        if (base::is.null(partition_df) || base::nrow(partition_df) == 0) {
            next
        }

        partition_df$cluster <- base::lapply(partition_df$cluster, function(x) {
            color.cluster[x]
        }) %>% base::unlist()


        partition_df_table <- base::table(partition_df$cluster) %>%
            base::as.data.frame()

        partition_df <- partition_df[partition_df$cluster %in% (dplyr::filter(partition_df_table, Freq >= hcobject[["global_settings"]][["min_nodes_number_for_cluster"]]) %>%
            dplyr::pull(., "Var1")), ]

        partition_df$cluster <- base::as.factor(partition_df$cluster)

        output[[a]] <- partition_df
    }
    if (base::length(output) <= 1) {
        warning(
            "No alternative clustering algorithm completed in ",
            "`run_all_cluster_algos()`.",
            call. = FALSE
        )
    }
    return(output)
}
