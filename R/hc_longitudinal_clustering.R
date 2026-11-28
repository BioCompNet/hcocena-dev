#' Build longitudinal module means per donor and timepoint
#'
#' Computes module-level mean expression trajectories from the clustered modules
#' in an `HCoCenaExperiment`. This creates a donor-by-(module x timepoint)
#' feature matrix that can be used for longitudinal endotype discovery.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param donor_col Annotation column holding donor/patient IDs.
#' @param time_col Annotation column holding ordered timepoint labels.
#' @param layer Layer to use (index, layer id, or layer name). Defaults to the
#'   first available layer.
#' @param group_col Optional annotation column (e.g. outcome group) to carry.
#' @param modules Optional subset of modules (module labels or color names).
#' @param use_module_labels Logical. If `TRUE`, use `M`-style labels from
#'   `hc_plot_cluster_heatmap()` when available; otherwise use color names.
#' @param time_levels Optional explicit timepoint order.
#' @param aggregate_fun Function used to aggregate technical replicates per
#'   donor/timepoint/module (default `mean`).
#' @param value_label Optional y-axis label base (e.g. `"Module mean GFC"`).
#'   If `NULL`, an automatic label is inferred from the selected layer id.
#' @param impute_missing One of `"none"`, `"linear"`, `"locf"` to impute missing
#'   donor-timepoint values within each donor/module trajectory.
#' @param min_genes_per_module Minimum number of overlapping genes required to
#'   keep a module.
#' @param slot_name Name of the satellite slot to store outputs.
#'
#' @return Updated `HCoCenaExperiment` with longitudinal data in
#'   `hc@satellite[[slot_name]]`.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_module_means(hc, donor_col = "donor", time_col = "timepoint")
#' @export
hc_longitudinal_module_means <- function(
    hc,
    donor_col = "donor",
    time_col = "time_point",
    layer = NULL,
    group_col = NULL,
    modules = NULL,
    use_module_labels = TRUE,
    time_levels = NULL,
    aggregate_fun = function(x) base::mean(x, na.rm = TRUE),
    value_label = NULL,
    impute_missing = c(
        "linear",
        "locf",
        "none"
    ),
    min_genes_per_module = 5,
    slot_name = "longitudinal_module_means"
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    impute_missing <- base::match.arg(impute_missing)

    cluster_obj <- as.list(hc@integration@cluster)
    cluster_info <- cluster_obj[["cluster_information"]]
    if (is.null(cluster_info)) {
        stop(
            "No cluster information found. Run ",
            "`hc_cluster_calculation()` first."
        )
    }
    cluster_info <- base::as.data.frame(cluster_info, stringsAsFactors = FALSE)
    if ("cluster_included" %in% base::colnames(cluster_info)) {
        cluster_info <- dplyr::filter(cluster_info, cluster_included == "yes")
    }
    if (base::nrow(cluster_info) == 0) {
        stop("No included modules found in cluster information.")
    }

    layer_id <- .hc_resolve_layer_id(hc = hc, layer = layer)
    se <- MultiAssayExperiment::experiments(hc@mae)[[layer_id]]
    counts <- SummarizedExperiment::assay(se, "counts")
    counts <- base::as.matrix(counts)
    if (!is.numeric(counts)) {
        counts <- base::matrix(
            data = .hc_as_numeric_safely(counts),
            nrow = base::nrow(counts),
            ncol = base::ncol(counts),
            dimnames = base::dimnames(counts)
        )
    }
    if (is.null(base::rownames(counts)) || is.null(base::colnames(counts))) {
        stop("Counts matrix must have gene row names and sample column names.")
    }

    anno <- base::as.data.frame(
        SummarizedExperiment::colData(se),
        stringsAsFactors = FALSE
    )
    if (is.null(base::rownames(anno))) {
        base::rownames(anno) <- base::colnames(counts)
    }
    sample_ids <- base::colnames(counts)
    anno_idx <- base::match(sample_ids, base::rownames(anno))
    if (base::any(base::is.na(anno_idx))) {
        miss <- sample_ids[base::is.na(anno_idx)]
        stop(
            "Annotation rows missing for sample IDs: ",
            base::paste(utils::head(miss, 10), collapse = ", "),
            if (base::length(miss) > 10) " ..."
        )
    }
    anno <- anno[anno_idx, , drop = FALSE]

    req_cols <- c(donor_col, time_col)
    if (!base::is.null(group_col)) {
        req_cols <- base::c(req_cols, group_col)
    }
    missing_cols <- req_cols[!req_cols %in% base::colnames(anno)]
    if (base::length(missing_cols) > 0) {
        stop(
            "Missing annotation columns in selected layer: ",
            base::paste(missing_cols, collapse = ", "),
            "."
        )
    }

    module_genes <- .hc_module_gene_map(cluster_info = cluster_info)
    module_colors <- .hc_module_colors_in_cluster_order(
        cluster_info = cluster_info,
        module_genes = module_genes
    )

    label_map <- cluster_obj[["module_label_map"]]
    label_map <- if (is.null(label_map)) NULL else base::unlist(label_map)
    label_map <- .hc_resolve_module_label_map_for_colors(
        label_map = label_map,
        module_colors = module_colors
    )

    module_labels <- module_colors
    if (isTRUE(use_module_labels) &&
        !is.null(label_map) &&
        base::length(label_map) > 0) {
        idx <- base::match(module_colors, base::names(label_map))
        ok <- !base::is.na(idx)
        module_labels[ok] <- label_map[idx[ok]]
    }
    if (isTRUE(use_module_labels)) {
        module_labels <- .hc_normalize_longitudinal_module_labels(
            module_labels = module_labels,
            module_colors = module_colors
        )
        natural_labels <- .hc_natural_module_order(module_labels)
        ord <- base::match(natural_labels, module_labels)
        ord <- ord[!base::is.na(ord)]
        module_labels <- module_labels[ord]
        module_colors <- module_colors[ord]
    }

    module_lookup <- base::data.frame(
        module_color = module_colors,
        module = module_labels,
        stringsAsFactors = FALSE
    )

    if (!base::is.null(modules)) {
        modules <- base::as.character(modules)
        keep <- module_lookup$module_color %in% modules | module_lookup$module %in% modules
        module_lookup <- module_lookup[keep, , drop = FALSE]
        module_colors <- module_lookup$module_color
        module_labels <- module_lookup$module
        if (base::length(module_colors) == 0) {
            stop("None of the requested `modules` were found.")
        }
    }

    # Compute module means per sample.
    module_sample <- base::matrix(
        NA_real_,
        nrow = base::length(module_colors),
        ncol = base::length(sample_ids),
        dimnames = list(module_labels, sample_ids)
    )
    gene_overlap_n <- base::integer(base::length(module_colors))

    for (i in base::seq_along(module_colors)) {
        mcol <- module_colors[[i]]
        genes <- module_genes[[mcol]]
        genes <- base::intersect(genes, base::rownames(counts))
        gene_overlap_n[[i]] <- base::length(genes)
        if (base::length(genes) < min_genes_per_module) {
            next
        }
        vals <- counts[genes, , drop = FALSE]
        module_sample[i, ] <- base::colMeans(vals, na.rm = TRUE)
    }

    module_lookup$genes_in_counts <- gene_overlap_n
    keep_rows <- gene_overlap_n >= min_genes_per_module
    if (!base::any(keep_rows)) {
        stop(
            "No module passed `min_genes_per_module = ",
            min_genes_per_module,
            "`."
        )
    }
    module_lookup <- module_lookup[keep_rows, , drop = FALSE]
    module_sample <- module_sample[keep_rows, , drop = FALSE]

    donor_vec <- as.character(anno[[donor_col]])
    time_vec <- as.character(anno[[time_col]])
    group_vec <- if (!base::is.null(group_col)) {
        as.character(
            anno[[group_col]]
        )
    } else {
        NULL
    }
    time_vec <- base::trimws(time_vec)
    observed_time_levels <- base::sort(
        base::unique(time_vec[!base::is.na(time_vec) & base::nzchar(time_vec)])
    )

    if (base::is.null(time_levels)) {
        if (base::is.factor(anno[[time_col]])) {
            time_levels <- base::levels(anno[[time_col]])
            time_levels <- time_levels[time_levels %in% base::unique(time_vec)]
        } else {
            time_levels <- base::sort(base::unique(time_vec))
        }
    } else {
        time_levels <- base::trimws(base::as.character(time_levels))
        time_levels <- time_levels[!base::is.na(
            time_levels
        ) & base::nzchar(time_levels)]
    }

    if (base::length(time_levels) == 0) {
        stop("`time_levels` is empty after normalization.")
    }
    overlap_time_levels <- base::intersect(time_levels, observed_time_levels)
    if (base::length(overlap_time_levels) == 0) {
        stop(
            "`time_levels` does not match the observed values in `",
            time_col,
            "`.\n",
            "Provided: ", base::paste(time_levels, collapse = ", "), "\n",
            "Observed: ", base::paste(observed_time_levels, collapse = ", "),
            call. = FALSE
        )
    }

    if (base::is.null(value_label) ||
        !base::nzchar(as.character(value_label[[1]]))) {
        if (grepl("gfc", layer_id, ignore.case = TRUE)) {
            value_label <- "Module mean GFC"
        } else if (grepl("fc", layer_id, ignore.case = TRUE)) {
            value_label <- "Module mean FC"
        } else {
            value_label <- "Module mean expression"
        }
    } else {
        value_label <- as.character(value_label[[1]])
    }

    long_list <- base::lapply(base::seq_len(
        base::nrow(module_sample)
    ), function(i) {
        base::data.frame(
            sample_id = sample_ids,
            donor = donor_vec,
            time = time_vec,
            module = base::rownames(module_sample)[[i]],
            value = as.numeric(module_sample[i, ]),
            stringsAsFactors = FALSE
        )
    })
    long_df <- base::do.call(base::rbind, long_list)
    if (!base::is.null(group_col)) {
        long_df$group <- base::rep(group_vec, times = base::nrow(module_sample))
    }

    # Aggregate per donor/time/module.
    if (!base::is.null(group_col)) {
        agg <- stats::aggregate(
            value ~ donor + time + module + group,
            data = long_df,
            FUN = aggregate_fun
        )
    } else {
        agg <- stats::aggregate(
            value ~ donor + time + module,
            data = long_df,
            FUN = aggregate_fun
        )
    }

    donors <- base::sort(base::unique(agg$donor))
    modules_out <- base::unique(module_lookup$module)
    full_grid <- base::expand.grid(
        donor = donors,
        module = modules_out,
        time = time_levels,
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )

    merge_cols <- c("donor", "module", "time")
    if (!base::is.null(group_col) && "group" %in% base::colnames(agg)) {
        donor_group <- stats::aggregate(
            group ~ donor,
            data = agg,
            FUN = function(z) z[[1]]
        )
        full_grid <- base::merge(
            full_grid,
            donor_group,
            by = "donor",
            all.x = TRUE,
            sort = FALSE
        )
    }

    full_df <- base::merge(
        full_grid,
        agg,
        by = merge_cols,
        all.x = TRUE,
        sort = FALSE
    )
    full_df$time <- base::factor(
        full_df$time,
        levels = time_levels,
        ordered = TRUE
    )
    full_df <- full_df[base::order(
        full_df$donor,
        full_df$module,
        full_df$time
    ), , drop = FALSE]

    if (!identical(impute_missing, "none")) {
        split_idx <- base::split(
            base::seq_len(base::nrow(full_df)),
            base::paste(full_df$donor, full_df$module, sep = "||")
        )
        for (idx in split_idx) {
            full_df$value[idx] <- .hc_impute_series(
                full_df$value[idx],
                method = impute_missing
            )
        }
    }

    feature_order <- base::as.vector(
        base::unlist(
            base::lapply(
                modules_out,
                function(m) base::paste0(m, "__", time_levels)
            ),
            use.names = FALSE
        )
    )
    donor_feature <- base::matrix(
        NA_real_,
        nrow = base::length(donors),
        ncol = base::length(feature_order),
        dimnames = list(donors, feature_order)
    )

    full_df$feature <- base::paste0(
        full_df$module,
        "__",
        base::as.character(full_df$time)
    )
    for (i in base::seq_len(base::nrow(full_df))) {
        d <- full_df$donor[[i]]
        f <- full_df$feature[[i]]
        if (d %in% base::rownames(donor_feature) &&
            f %in% base::colnames(donor_feature)) {
            donor_feature[d, f] <- full_df$value[[i]]
        }
    }

    sat <- as.list(hc@satellite)
    sat[[slot_name]] <- list(
        created_at = as.character(base::Sys.time()),
        layer_id = layer_id,
        donor_col = donor_col,
        time_col = time_col,
        group_col = group_col,
        time_levels = time_levels,
        module_lookup = module_lookup,
        module_sample_means = module_sample,
        donor_time_module = full_df,
        donor_feature_matrix = donor_feature,
        value_label = value_label,
        impute_missing = impute_missing,
        min_genes_per_module = as.integer(min_genes_per_module)
    )
    hc@satellite <- S4Vectors::SimpleList(sat)
    methods::validObject(hc)
    hc
}

#' Cluster donors into longitudinal endotypes
#'
#' Clusters donors based on module-time features produced by
#' [hc_longitudinal_module_means()]. Candidate cluster numbers are scored via
#' the
#' Calinski-Harabasz index.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param input_slot Satellite slot produced by
#'   `hc_longitudinal_module_means()`.
#' @param output_slot Satellite slot to store clustering results.
#' @param k Integer vector of candidate cluster counts.
#' @param method One of `"kmeans"` or `"hclust"`.
#' @param scale_features Logical. If `TRUE`, z-score features before clustering.
#' @param nstart Number of random starts for `kmeans`.
#' @param seed Random seed.
#' @param na_impute One of `"median"` or `"zero"` for feature NA imputation.
#' @param endotype_prefix Prefix for final endotype labels.
#' @param module_k Candidate cluster counts for module-wise trajectory
#'   clustering.
#' @param module_method One of `"kmeans"` or `"hclust"` for module-wise
#'   clustering.
#' @param module_scale_features Logical. If `TRUE`, z-score module trajectory
#'   features before module-wise clustering.
#' @param module_nstart Number of random starts for module-wise `kmeans`.
#' @param module_seed Random seed for module-wise clustering.
#' @param module_na_impute One of `"median"` or `"zero"` for module-wise NA
#'   imputation.
#'
#' @return Updated `HCoCenaExperiment` with endotype clustering in
#'   `hc@satellite[[output_slot]]`.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc <- hc_longitudinal_module_means(hc, donor_col = "donor", time_col = "timepoint")
#' hc <- hc_longitudinal_endotype_clustering(hc, k = 2)
#' @export
hc_longitudinal_endotype_clustering <- function(
    hc,
    input_slot = "longitudinal_module_means",
    output_slot = "longitudinal_endotypes",
    k = 2:6,
    method = c("kmeans", "hclust"),
    scale_features = TRUE,
    nstart = 50,
    seed = 42,
    na_impute = c("median", "zero"),
    endotype_prefix = "E",
    module_k = NULL,
    module_method = c(
        "kmeans",
        "hclust"
    ),
    module_scale_features = TRUE,
    module_nstart = 30,
    module_seed = 42,
    module_na_impute = c(
        "median",
        "zero"
    )
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    method <- base::match.arg(method)
    na_impute <- base::match.arg(na_impute)
    module_method <- base::match.arg(module_method)
    module_na_impute <- base::match.arg(module_na_impute)
    if (base::is.null(module_k)) {
        module_k <- k
    }

    sat <- as.list(hc@satellite)
    inp <- sat[[input_slot]]
    if (is.null(inp) || is.null(inp$donor_feature_matrix)) {
        stop(
            "Input slot `",
            input_slot,
            "` is missing or does not contain `donor_feature_matrix`."
        )
    }

    x <- base::as.matrix(inp$donor_feature_matrix)
    if (base::nrow(x) < 3) {
        stop("Need at least 3 donors for endotype clustering.")
    }

    # Drop unusable features.
    keep_cols <- base::colSums(!base::is.na(x)) > 0
    x <- x[, keep_cols, drop = FALSE]
    if (base::ncol(x) == 0) {
        stop("No usable features left after removing all-NA columns.")
    }

    if (identical(na_impute, "median")) {
        for (j in base::seq_len(base::ncol(x))) {
            v <- x[, j]
            if (base::any(base::is.na(v))) {
                med <- stats::median(v, na.rm = TRUE)
                if (!is.finite(med)) {
                    med <- 0
                }
                v[base::is.na(v)] <- med
                x[, j] <- v
            }
        }
    } else {
        x[base::is.na(x)] <- 0
    }

    # Drop zero-variance features.
    keep_var <- base::apply(x, 2, stats::sd, na.rm = TRUE) > 0
    x <- x[, keep_var, drop = FALSE]
    if (base::ncol(x) == 0) {
        stop("No variable features available for clustering.")
    }

    x_use <- base::as.matrix(x)
    if (isTRUE(scale_features)) {
        x_use <- base::as.matrix(base::scale(x_use))
        x_use[!is.finite(x_use)] <- 0
    }

    global_fit <- .hc_cluster_with_scoring(
        x = x_use,
        k = k,
        method = method,
        nstart = nstart,
        seed = seed
    )

    score_df <- global_fit$score_table
    best_k <- global_fit$best_k
    final_cluster <- global_fit$cluster
    endotype <- base::paste0(endotype_prefix, final_cluster)
    donor_ids <- base::rownames(x_use)

    donor_cluster <- base::data.frame(
        donor = donor_ids,
        cluster = as.integer(final_cluster),
        endotype = endotype,
        stringsAsFactors = FALSE
    )

    pca_fit <- stats::prcomp(x_use, center = TRUE, scale. = FALSE)
    pca_var <- 100 * (pca_fit$sdev^2 / sum(pca_fit$sdev^2))
    pc1 <- pca_fit$x[, 1]
    pc2 <- if (base::ncol(pca_fit$x) >= 2) {
        pca_fit$x[, 2]
    } else {
        base::rep(
            0,
            base::nrow(pca_fit$x)
        )
    }
    pca_df <- base::data.frame(
        donor = donor_ids,
        PC1 = pc1,
        PC2 = pc2,
        endotype = endotype,
        stringsAsFactors = FALSE
    )

    donor_time_module <- inp$donor_time_module
    donor_time_module$endotype <- donor_cluster$endotype[base::match(
        donor_time_module$donor,
        donor_cluster$donor
    )]
    donor_time_module <- donor_time_module[!base::is.na(
        donor_time_module$endotype
    ), , drop = FALSE]

    traj_mean <- stats::aggregate(
        value ~ endotype + module + time,
        data = donor_time_module,
        FUN = base::mean
    )

    # Module-wise trajectory clustering (each module may have a different best
    # k).
    module_lookup <- inp$module_lookup
    if (is.null(module_lookup) || base::nrow(module_lookup) == 0) {
        module_lookup <- base::data.frame(
            module = base::sort(base::unique(donor_time_module$module)),
            module_color = "grey60",
            stringsAsFactors = FALSE
        )
    }
    module_lookup <- .hc_reorder_module_lookup_natural(module_lookup)
    if (!"module_color" %in% base::colnames(module_lookup)) {
        module_lookup$module_color <- "grey60"
    }

    time_levels <- inp$time_levels
    if (is.null(time_levels) || base::length(time_levels) == 0) {
        time_levels <- base::sort(
            base::unique(base::as.character(donor_time_module$time))
        )
    } else {
        time_levels <- base::as.character(time_levels)
    }

    module_ids <- base::unique(base::as.character(module_lookup$module))
    module_score_rows <- list()
    module_best_rows <- list()
    module_assignment_rows <- list()

    for (m in module_ids) {
        m_df <- donor_time_module[donor_time_module$module == m, , drop = FALSE]
        if (base::nrow(m_df) == 0) {
            next
        }

        mat <- base::matrix(
            NA_real_,
            nrow = base::length(donor_ids),
            ncol = base::length(time_levels),
            dimnames = list(donor_ids, time_levels)
        )

        row_idx <- base::match(base::as.character(m_df$donor), donor_ids)
        col_idx <- base::match(base::as.character(m_df$time), time_levels)
        ok <- !base::is.na(row_idx) & !base::is.na(col_idx)
        mat[base::cbind(row_idx[ok], col_idx[ok])] <- as.numeric(m_df$value[ok])

        traj_impute_mode <- inp$impute_missing
        if (is.null(traj_impute_mode) ||
            !traj_impute_mode %in% c("none", "linear", "locf")) {
            traj_impute_mode <- "none"
        }
        for (rr in base::seq_len(base::nrow(mat))) {
            mat[rr, ] <- .hc_impute_series(mat[rr, ], method = traj_impute_mode)
        }

        if (identical(module_na_impute, "median")) {
            for (cc in base::seq_len(base::ncol(mat))) {
                v <- mat[, cc]
                if (base::any(base::is.na(v))) {
                    med <- stats::median(v, na.rm = TRUE)
                    if (!is.finite(med)) {
                        med <- 0
                    }
                    v[base::is.na(v)] <- med
                    mat[, cc] <- v
                }
            }
        } else {
            mat[base::is.na(mat)] <- 0
        }

        keep_cols_mod <- base::apply(mat, 2, stats::sd, na.rm = TRUE) > 0
        mat_use <- mat[, keep_cols_mod, drop = FALSE]
        if (base::ncol(mat_use) == 0) {
            mat_use <- mat
        }

        if (isTRUE(module_scale_features)) {
            mat_use <- base::as.matrix(base::scale(mat_use))
            mat_use[!is.finite(mat_use)] <- 0
        }

        # if rows are completely identical, set one cluster.
        valid_module_k <- base::sort(base::unique(base::as.integer(module_k)))
        valid_module_k <- valid_module_k[base::is.finite(valid_module_k) & valid_module_k >= 2 & valid_module_k < base::nrow(mat_use)]

        if (base::nrow(mat_use) <= 2 ||
            base::all(
                base::apply(
                    mat_use,
                    2,
                    function(v) stats::sd(v, na.rm = TRUE) == 0
                )
            ) ||
            base::length(valid_module_k) == 0) {
            mod_cluster <- base::rep(1L, base::nrow(mat_use))
            mod_score <- base::data.frame(
                k = 1L,
                ch_index = NA_real_,
                tot_withinss = NA_real_,
                stringsAsFactors = FALSE
            )
            mod_best_k <- 1L
        } else {
            mod_fit <- .hc_cluster_with_scoring(
                x = mat_use,
                k = valid_module_k,
                method = module_method,
                nstart = module_nstart,
                seed = module_seed
            )
            mod_cluster <- base::as.integer(mod_fit$cluster)
            mod_score <- mod_fit$score_table
            mod_best_k <- as.integer(mod_fit$best_k)
        }

        mod_score$module <- m
        module_score_rows[[base::length(module_score_rows) + 1]] <- mod_score
        module_best_rows[[base::length(
            module_best_rows
        ) + 1]] <- base::data.frame(
            module = m,
            best_k = mod_best_k,
            stringsAsFactors = FALSE
        )
        module_assignment_rows[[base::length(
            module_assignment_rows
        ) + 1]] <- base::data.frame(
            donor = donor_ids,
            module = m,
            cluster = mod_cluster,
            stringsAsFactors = FALSE
        )
    }

    if (base::length(module_assignment_rows) > 0) {
        module_cluster_assign <- base::do.call(
            base::rbind,
            module_assignment_rows
        )
    } else {
        module_cluster_assign <- base::data.frame(
            donor = character(0),
            module = character(0),
            cluster = integer(0),
            stringsAsFactors = FALSE
        )
    }
    if (base::length(module_score_rows) > 0) {
        module_score_table <- base::do.call(base::rbind, module_score_rows)
    } else {
        module_score_table <- base::data.frame(
            k = integer(0),
            ch_index = numeric(0),
            tot_withinss = numeric(0),
            module = character(0),
            stringsAsFactors = FALSE
        )
    }
    if (base::length(module_best_rows) > 0) {
        module_best_k <- base::do.call(base::rbind, module_best_rows)
    } else {
        module_best_k <- base::data.frame(
            module = character(0),
            best_k = integer(0),
            stringsAsFactors = FALSE
        )
    }

    module_cluster_assign$module_cluster_key <- base::paste0(
        module_cluster_assign$module, "__", module_cluster_assign$cluster
    )

    module_cluster_wide <- base::matrix(
        NA_integer_,
        nrow = base::length(donor_ids),
        ncol = base::length(module_ids),
        dimnames = list(donor_ids, module_ids)
    )
    if (base::nrow(module_cluster_assign) > 0) {
        for (i in base::seq_len(base::nrow(module_cluster_assign))) {
            d <- module_cluster_assign$donor[[i]]
            m <- module_cluster_assign$module[[i]]
            module_cluster_wide[d, m] <- as.integer(
                module_cluster_assign$cluster[[i]]
            )
        }
    }

    donor_time_module_w_clusters <- base::merge(
        donor_time_module,
        module_cluster_assign[, c(
            "donor",
            "module",
            "cluster",
            "module_cluster_key"
        ), drop = FALSE],
        by = c("donor", "module"),
        all.x = TRUE,
        sort = FALSE
    )

    module_cluster_traj_mean <- stats::aggregate(
        value ~ module + time + cluster + module_cluster_key,
        data = donor_time_module_w_clusters,
        FUN = base::mean
    )

    module_cluster_palette <- .hc_module_cluster_palette(
        module_lookup = module_lookup,
        module_best_k = module_best_k
    )

    sat[[output_slot]] <- list(
        created_at = as.character(base::Sys.time()),
        source_slot = input_slot,
        method = method,
        candidate_k = k,
        score_table = score_df,
        best_k = best_k,
        donor_cluster = donor_cluster,
        pca = pca_df,
        pca_variance = pca_var,
        feature_matrix_used = x_use,
        donor_time_module = donor_time_module,
        trajectory_mean = traj_mean,
        time_levels = time_levels,
        module_method = module_method,
        module_k_candidates = module_k,
        module_cluster_score_table = module_score_table,
        module_cluster_best_k = module_best_k,
        module_cluster_assignments = module_cluster_assign,
        module_cluster_matrix = module_cluster_wide,
        donor_time_module_with_module_clusters = donor_time_module_w_clusters,
        module_cluster_trajectory_mean = module_cluster_traj_mean,
        module_cluster_palette = module_cluster_palette,
        module_lookup = module_lookup,
        value_label = inp$value_label
    )

    hc@satellite <- S4Vectors::SimpleList(sat)
    methods::validObject(hc)
    hc
}

#' Compute module-level CAP matrix from repeated trajectory clustering
#'
#' CAP (cluster assignment proportions) quantifies for each donor the
#' proportion of repeated clustering runs assigned to each module-specific
#' cluster. This is the generalized, data-agnostic analogue of the CAP concept
#' used in the legacy longitudinal scripts.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot containing outputs from
#'   `hc_longitudinal_endotype_clustering()`.
#' @param output_slot Satellite slot to write results to. Defaults to
#'   `slot_name` (in-place update).
#' @param runs Number of repeated clustering runs per module (for `kmeans`).
#' @param method One of `"kmeans"` or `"hclust"` for repeated module
#'   clustering.
#' @param nstart `kmeans` random starts per run.
#' @param seed Random seed.
#' @param scale_features Logical. If `TRUE`, z-score module trajectories before
#'   repeated clustering.
#' @param na_impute One of `"median"` or `"zero"` for NA imputation in module
#'   trajectory matrices.
#' @param jitter_sd Optional Gaussian jitter SD added to features per run
#'   (`kmeans` only) to probe local assignment stability.
#'
#' @return Updated `HCoCenaExperiment` with CAP outputs in
#'   `hc@satellite[[output_slot]]`.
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
#' hc <- hc_longitudinal_module_cap(hc, runs = 1)
#' @export
hc_longitudinal_module_cap <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    output_slot = slot_name,
    runs = 50,
    method = c("kmeans", "hclust"),
    nstart = 30,
    seed = 42,
    scale_features = TRUE,
    na_impute = c("median", "zero"),
    jitter_sd = 0
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    method <- base::match.arg(method)
    na_impute <- base::match.arg(na_impute)

    runs <- as.integer(runs)
    if (!base::is.finite(runs) || runs < 1) {
        runs <- 1L
    }
    if (identical(method, "hclust")) {
        runs <- 1L
    }

    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    req <- c(
        "module_cluster_best_k",
        "donor_time_module",
        "module_lookup",
        "time_levels"
    )
    if (is.null(obj) || !base::all(req %in% base::names(obj))) {
        stop(
            "Slot `",
            slot_name,
            "` does not contain required longitudinal clustering outputs."
        )
    }

    donor_time_module <- base::as.data.frame(
        obj$donor_time_module,
        stringsAsFactors = FALSE
    )
    if (base::nrow(donor_time_module) == 0) {
        stop("No `donor_time_module` data found in slot `", slot_name, "`.")
    }
    donors <- if (!is.null(obj$module_cluster_matrix)) {
        base::rownames(base::as.matrix(obj$module_cluster_matrix))
    } else {
        base::sort(base::unique(base::as.character(donor_time_module$donor)))
    }
    donors <- base::as.character(donors)
    time_levels <- base::as.character(obj$time_levels)
    if (base::length(time_levels) == 0) {
        time_levels <- base::sort(
            base::unique(base::as.character(donor_time_module$time))
        )
    }

    module_lookup <- base::as.data.frame(
        obj$module_lookup,
        stringsAsFactors = FALSE
    )
    module_ids <- base::as.character(module_lookup$module)
    module_best_k <- base::as.data.frame(
        obj$module_cluster_best_k,
        stringsAsFactors = FALSE
    )
    if (base::nrow(module_best_k) == 0) {
        stop(
            "No `module_cluster_best_k` values found in slot `",
            slot_name,
            "`."
        )
    }

    traj_impute_mode <- "none"
    if (!is.null(obj$source_slot) && obj$source_slot %in% base::names(sat)) {
        src <- sat[[obj$source_slot]]
        if (!is.null(src$impute_missing) &&
            src$impute_missing %in% c("none", "linear", "locf")) {
            traj_impute_mode <- src$impute_missing
        }
    }

    cap_parts <- list()
    cap_assign_rows <- list()

    for (i in base::seq_along(module_ids)) {
        m <- module_ids[[i]]
        kk <- module_best_k$best_k[base::match(m, module_best_k$module)]
        if (base::length(kk) == 0 || base::is.na(kk) || !base::is.finite(kk)) {
            kk <- 1L
        }
        kk <- base::as.integer(kk[[1]])
        if (kk < 1) {
            kk <- 1L
        }

        mm <- .hc_module_time_matrix(
            donor_time_module = donor_time_module,
            donors = donors,
            module_id = m,
            time_levels = time_levels,
            traj_impute_mode = traj_impute_mode,
            na_impute = na_impute
        )
        x <- mm$use
        if (isTRUE(scale_features)) {
            x <- base::as.matrix(base::scale(x))
            x[!base::is.finite(x)] <- 0
        }

        counts <- base::matrix(
            0,
            nrow = base::length(donors),
            ncol = kk,
            dimnames = list(donors, base::seq_len(kk))
        )

        if (kk == 1L || base::nrow(x) <= 1) {
            counts[, 1] <- runs
        } else {
            ref_labels <- NULL
            if (!is.null(obj$module_cluster_assignments)) {
                ma <- obj$module_cluster_assignments
                ma <- ma[ma$module == m, , drop = FALSE]
                if (base::nrow(ma) > 0) {
                    ref_labels <- ma$cluster[base::match(donors, ma$donor)]
                }
            }
            if (is.null(ref_labels) || base::any(base::is.na(ref_labels))) {
                ref_labels <- .hc_cluster_labels(
                    x = x,
                    k = kk,
                    method = method,
                    seed = seed + i,
                    nstart = nstart
                )
            }
            ref_labels <- base::as.integer(ref_labels)
            ref_centroids <- .hc_cluster_centroids(
                x = x,
                labels = ref_labels,
                k = kk
            )

            for (rr in base::seq_len(runs)) {
                x_run <- x
                if (identical(method, "kmeans") &&
                    base::is.finite(jitter_sd) &&
                    jitter_sd > 0) {
                    x_run <- x_run + stats::rnorm(
                        n = base::length(x_run),
                        mean = 0,
                        sd = jitter_sd
                    )
                }
                lbl <- .hc_cluster_labels(
                    x = x_run,
                    k = kk,
                    method = method,
                    seed = seed + rr + i * 1000,
                    nstart = nstart
                )
                lbl <- .hc_align_labels_to_reference(
                    labels = lbl,
                    x = x_run,
                    ref_centroids = ref_centroids
                )
                for (cl in base::seq_len(kk)) {
                    counts[lbl == cl, cl] <- counts[lbl == cl, cl] + 1
                }
            }
        }

        prop <- counts / runs
        keys <- base::paste0(m, "__", base::seq_len(kk))
        base::colnames(prop) <- keys
        cap_parts[[m]] <- prop

        winner <- base::max.col(prop, ties.method = "first")
        cap_assign_rows[[base::length(
            cap_assign_rows
        ) + 1]] <- base::data.frame(
            donor = donors,
            module = m,
            cluster = base::as.integer(winner),
            module_cluster_key = base::paste0(m, "__", winner),
            max_prop = prop[base::cbind(
                base::seq_len(base::nrow(prop)),
                winner
            )],
            stringsAsFactors = FALSE
        )
    }

    non_empty <- cap_parts[base::vapply(
        cap_parts,
        function(x) !base::is.null(x),
        logical(1)
    )]
    if (base::length(non_empty) == 0) {
        stop("No CAP components were generated.")
    }
    cap_matrix <- base::do.call(base::cbind, non_empty)
    cap_matrix <- base::as.matrix(cap_matrix)
    cap_matrix <- cap_matrix[donors, , drop = FALSE]

    cap_long <- base::as.data.frame(
        base::as.table(cap_matrix),
        stringsAsFactors = FALSE
    )
    base::colnames(cap_long) <- c("donor", "module_cluster_key", "proportion")
    cap_long$module <- sub(
        "__.*$",
        "",
        base::as.character(cap_long$module_cluster_key)
    )
    cap_long$cluster <- .hc_as_integer_safely(
        sub("^.*__", "", base::as.character(cap_long$module_cluster_key))
    )
    cap_long$proportion <- as.numeric(cap_long$proportion)

    cap_assign <- if (base::length(cap_assign_rows) > 0) {
        base::do.call(base::rbind, cap_assign_rows)
    } else {
        base::data.frame(
            donor = character(0),
            module = character(0),
            cluster = integer(0),
            module_cluster_key = character(0),
            max_prop = numeric(0),
            stringsAsFactors = FALSE
        )
    }

    obj$cap_matrix <- cap_matrix
    obj$cap_long <- cap_long
    obj$cap_consensus_assignments <- cap_assign
    obj$cap_method <- method
    obj$cap_runs <- as.integer(runs)
    obj$cap_nstart <- as.integer(nstart)
    obj$cap_seed <- as.integer(seed)
    obj$cap_scale_features <- isTRUE(scale_features)
    obj$cap_na_impute <- na_impute
    obj$cap_jitter_sd <- as.numeric(jitter_sd)

    sat[[output_slot]] <- obj
    hc@satellite <- S4Vectors::SimpleList(sat)
    methods::validObject(hc)
    hc
}

#' Meta-cluster donors based on longitudinal CAP features
#'
#' Clusters donors on CAP features (or alternative longitudinal feature
#' matrices), providing CH-based model selection and PCA/UMAP embeddings.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot containing longitudinal outputs.
#' @param output_slot Satellite slot to write results to (default in-place).
#' @param feature_source One of `"cap_matrix"`, `"module_cluster_matrix"`, or
#'   `"feature_matrix_used"`.
#' @param k Candidate meta-cluster numbers.
#' @param method One of `"kmeans"` or `"hclust"`.
#' @param scale_features Logical. If `TRUE`, z-score features before clustering.
#' @param nstart Number of random starts for `kmeans`.
#' @param seed Random seed.
#' @param na_impute One of `"median"` or `"zero"`.
#' @param cluster_prefix Prefix for meta-cluster labels.
#' @param consensus Logical. If `TRUE`, run consensus clustering with repeated
#'   subsampling for each candidate `k` and select the best `k` via consensus
#'   separation.
#' @param consensus_runs Number of consensus resampling runs per candidate `k`.
#' @param consensus_sample_fraction Fraction of donors sampled per consensus
#'   run.
#' @param consensus_feature_fraction Fraction of features sampled per consensus
#'   run.
#' @param consensus_linkage Linkage method for final hierarchical clustering on
#'   the consensus distance (`1 - consensus`).
#' @param compute_umap Logical. If `TRUE`, compute UMAP coordinates when
#'   `uwot` or `umap` is available.
#' @param umap_neighbors UMAP neighborhood size.
#' @param umap_min_dist UMAP minimum distance.
#'
#' @return Updated `HCoCenaExperiment`.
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
#'     seed = 1
#' )
#' @export
hc_longitudinal_meta_clustering <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    output_slot = slot_name,
    feature_source = c(
        "cap_matrix",
        "module_cluster_matrix",
        "feature_matrix_used"
    ),
    k = 2:8,
    method = c("kmeans", "hclust"),
    scale_features = TRUE,
    nstart = 50,
    seed = 42,
    na_impute = c("median", "zero"),
    cluster_prefix = "MC",
    consensus = TRUE,
    consensus_runs = 200,
    consensus_sample_fraction = 0.8,
    consensus_feature_fraction = 0.8,
    consensus_linkage = "average",
    compute_umap = TRUE,
    umap_neighbors = 15,
    umap_min_dist = 0.3
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    feature_source <- base::match.arg(feature_source)
    method <- base::match.arg(method)
    na_impute <- base::match.arg(na_impute)

    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (is.null(obj)) {
        stop("Slot `", slot_name, "` not found.")
    }

    if (!feature_source %in% base::names(obj)) {
        stop(
            "Feature source `",
            feature_source,
            "` not found in slot `",
            slot_name,
            "`."
        )
    }

    x <- base::as.matrix(obj[[feature_source]])
    if (base::nrow(x) < 3) {
        stop("Need at least 3 donors for meta-clustering.")
    }

    if (identical(na_impute, "median")) {
        for (j in base::seq_len(base::ncol(x))) {
            v <- x[, j]
            if (base::any(base::is.na(v))) {
                med <- stats::median(v, na.rm = TRUE)
                if (!base::is.finite(med)) {
                    med <- 0
                }
                v[base::is.na(v)] <- med
                x[, j] <- v
            }
        }
    } else {
        x[base::is.na(x)] <- 0
    }

    keep_var <- base::apply(x, 2, stats::sd, na.rm = TRUE) > 0
    x <- x[, keep_var, drop = FALSE]
    if (base::ncol(x) == 0) {
        stop("No variable features available for meta-clustering.")
    }

    x_use <- base::as.matrix(x)
    if (isTRUE(scale_features)) {
        x_use <- base::as.matrix(base::scale(x_use))
        x_use[!base::is.finite(x_use)] <- 0
    }

    donor_ids <- base::rownames(x_use)
    fit <- NULL
    cl <- NULL
    score_table <- NULL
    best_k <- NULL
    consensus_matrix <- NULL
    donor_stability <- NULL
    method_comparison <- NULL
    method_donor_assign <- list()

    if (!isTRUE(consensus)) {
        fit <- .hc_cluster_with_scoring(
            x = x_use,
            k = k,
            method = method,
            nstart = nstart,
            seed = seed
        )
        score_table <- fit$score_table
        best_k <- fit$best_k
        cl <- base::as.integer(fit$cluster)
        donor_stability <- base::rep(NA_real_, base::length(cl))
    } else {
        k_vec <- base::sort(base::unique(base::as.integer(k)))
        k_vec <- k_vec[base::is.finite(k_vec) & k_vec >= 2 & k_vec < base::nrow(x_use)]
        if (base::length(k_vec) == 0) {
            stop(
                "No valid `k` left for consensus meta-clustering. Need ",
                "values in [2, n_donors-1]."
            )
        }

        cons_results <- list()
        score_rows <- list()
        for (kk in k_vec) {
            cr <- .hc_consensus_one_k(
                x = x_use,
                k = kk,
                method = method,
                runs = consensus_runs,
                sample_fraction = consensus_sample_fraction,
                feature_fraction = consensus_feature_fraction,
                nstart = nstart,
                seed = seed + kk * 1000L,
                linkage = consensus_linkage
            )
            cons_results[[as.character(kk)]] <- cr
            score_rows[[base::length(score_rows) + 1]] <- base::data.frame(
                k = kk,
                ch_index = cr$delta,
                tot_withinss = NA_real_,
                consensus_within = cr$within,
                consensus_between = cr$between,
                consensus_delta = cr$delta,
                pac = cr$pac,
                observed_pair_fraction = cr$observed_pair_fraction,
                stringsAsFactors = FALSE
            )
        }
        score_table <- base::do.call(base::rbind, score_rows)
        rank_score <- score_table$consensus_delta
        rank_score[!base::is.finite(rank_score)] <- -Inf
        rank_tie <- score_table$pac
        rank_tie[!base::is.finite(rank_tie)] <- Inf
        ord <- base::order(-rank_score, rank_tie, score_table$k)
        score_table <- score_table[ord, , drop = FALSE]
        best_k <- as.integer(score_table$k[[1]])

        best_res <- cons_results[[as.character(best_k)]]
        cl <- base::as.integer(best_res$labels)
        consensus_matrix <- best_res$consensus_matrix
        donor_stability <- best_res$stability
    }

    method_rows <- list()
    for (mm in c("kmeans", "hclust")) {
        cmp <- tryCatch(
            .hc_cluster_with_scoring(
                x = x_use,
                k = k,
                method = mm,
                nstart = nstart,
                seed = seed
            ),
            error = function(e) e
        )
        if (inherits(cmp, "error")) {
            method_rows[[base::length(method_rows) + 1]] <- base::data.frame(
                method = mm,
                best_k_ch = NA_integer_,
                best_ch_index = NA_real_,
                n_clusters_at_best_k = NA_integer_,
                status = base::conditionMessage(cmp),
                stringsAsFactors = FALSE
            )
        } else {
            st <- base::as.data.frame(cmp$score_table, stringsAsFactors = FALSE)
            idx <- base::match(as.integer(cmp$best_k), st$k)
            best_ch <- if (!base::is.na(idx)) {
                as.numeric(
                    st$ch_index[[idx]]
                )
            } else {
                NA_real_
            }
            cmp_best_k <- as.integer(cmp$best_k)
            cmp_cluster <- base::as.integer(cmp$cluster)
            method_rows[[base::length(method_rows) + 1]] <- base::data.frame(
                method = mm,
                best_k_ch = cmp_best_k,
                best_ch_index = best_ch,
                n_clusters_at_best_k = base::length(base::unique(cmp_cluster)),
                status = "ok",
                stringsAsFactors = FALSE
            )
            method_donor_assign[[mm]] <- base::data.frame(
                donor = donor_ids,
                method = mm,
                best_k_ch = cmp_best_k,
                cluster_id = cmp_cluster,
                cluster_label = base::paste0(cluster_prefix, cmp_cluster),
                stringsAsFactors = FALSE
            )
        }
    }
    method_comparison <- base::do.call(base::rbind, method_rows)
    method_comparison$selected_method <- method_comparison$method == method
    method_comparison$selected_k_pipeline <- ifelse(
        method_comparison$selected_method,
        as.integer(best_k),
        NA_integer_
    )
    n_meta_pipeline <- base::length(base::unique(cl))
    method_comparison$n_meta_clusters_pipeline <- ifelse(
        method_comparison$selected_method,
        n_meta_pipeline,
        NA_integer_
    )
    method_comparison$selection_mode <- if (isTRUE(
        consensus
    )) {
        "consensus"
    } else {
        "ch_index"
    }

    donor_clusterings <- base::data.frame(
        donor = donor_ids,
        selected_method = method,
        selected_k = as.integer(best_k),
        selected_cluster_id = as.integer(cl),
        selected_cluster = base::paste0(cluster_prefix, cl),
        stringsAsFactors = FALSE
    )
    if (!base::is.null(donor_stability)) {
        donor_clusterings$selected_stability <- as.numeric(donor_stability)
    }
    if (base::length(method_donor_assign) > 0) {
        for (mm in base::names(method_donor_assign)) {
            tmp <- method_donor_assign[[mm]]
            if (base::is.null(tmp) || base::nrow(tmp) == 0) {
                next
            }
            k_mm <- base::unique(base::as.integer(tmp$best_k_ch))
            k_mm <- k_mm[base::is.finite(k_mm)]
            k_lbl <- if (base::length(k_mm) > 0) k_mm[[1]] else NA_integer_
            col_id <- base::paste0("cluster_id_", mm, "_k", k_lbl)
            col_lb <- base::paste0("cluster_", mm, "_k", k_lbl)
            donor_clusterings[[col_id]] <- tmp$cluster_id[base::match(
                donor_clusterings$donor,
                tmp$donor
            )]
            donor_clusterings[[col_lb]] <- tmp$cluster_label[base::match(
                donor_clusterings$donor,
                tmp$donor
            )]
        }
    }

    meta_cluster <- base::data.frame(
        donor = donor_ids,
        cluster = cl,
        meta_cluster = base::paste0(cluster_prefix, cl),
        stability = donor_stability,
        stringsAsFactors = FALSE
    )

    pca_fit <- stats::prcomp(x_use, center = TRUE, scale. = FALSE)
    meta_pca_var <- 100 * (pca_fit$sdev^2 / sum(pca_fit$sdev^2))
    meta_pca <- base::data.frame(
        donor = donor_ids,
        PC1 = pca_fit$x[, 1],
        PC2 = if (base::ncol(pca_fit$x) >= 2) {
            pca_fit$x[, 2]
        } else {
            base::rep(
                0,
                base::nrow(pca_fit$x)
            )
        },
        meta_cluster = meta_cluster$meta_cluster,
        stringsAsFactors = FALSE
    )

    meta_umap <- NULL
    if (isTRUE(compute_umap)) {
        if (requireNamespace("uwot", quietly = TRUE)) {
            um <- .hc_with_seed(seed, uwot::umap(
                x_use,
                n_neighbors = as.integer(umap_neighbors),
                min_dist = as.numeric(umap_min_dist),
                metric = "euclidean",
                verbose = FALSE
            ))
            meta_umap <- base::data.frame(
                donor = donor_ids,
                UMAP1 = um[, 1],
                UMAP2 = um[, 2],
                meta_cluster = meta_cluster$meta_cluster,
                stringsAsFactors = FALSE
            )
        } else if (requireNamespace("umap", quietly = TRUE)) {
            um <- .hc_with_seed(seed, umap::umap(x_use))
            meta_umap <- base::data.frame(
                donor = donor_ids,
                UMAP1 = um$layout[, 1],
                UMAP2 = um$layout[, 2],
                meta_cluster = meta_cluster$meta_cluster,
                stringsAsFactors = FALSE
            )
        } else {
            warning(
                "UMAP not computed: neither `uwot` nor `umap` is installed."
            )
        }
    }

    obj$meta_feature_source <- feature_source
    obj$meta_feature_matrix_used <- x_use
    obj$meta_method <- method
    obj$meta_candidate_k <- k
    obj$meta_nstart <- as.integer(nstart)
    obj$meta_seed <- as.integer(seed)
    obj$meta_score_table <- score_table
    obj$meta_best_k <- best_k
    obj$meta_cluster <- meta_cluster
    obj$meta_donor_clusterings <- donor_clusterings
    obj$meta_pca <- meta_pca
    obj$meta_pca_variance <- meta_pca_var
    obj$meta_umap <- meta_umap
    obj$meta_method_comparison <- method_comparison
    obj$meta_consensus <- isTRUE(consensus)
    obj$meta_consensus_matrix <- consensus_matrix
    obj$meta_consensus_runs <- as.integer(consensus_runs)
    obj$meta_consensus_sample_fraction <- as.numeric(consensus_sample_fraction)
    obj$meta_consensus_feature_fraction <- as.numeric(
        consensus_feature_fraction
    )
    obj$meta_consensus_linkage <- as.character(consensus_linkage)
    obj$meta_selection_tables <- .hc_meta_report_tables(obj, detail = "full")

    if (!is.null(obj$donor_cluster)) {
        obj$donor_cluster$meta_cluster <- meta_cluster$meta_cluster[
            base::match(obj$donor_cluster$donor, meta_cluster$donor)
        ]
    }

    sat[[output_slot]] <- obj
    hc@satellite <- S4Vectors::SimpleList(sat)
    methods::validObject(hc)
    hc
}
