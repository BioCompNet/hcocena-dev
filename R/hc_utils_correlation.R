#' Internal Implementation Of run_expression_analysis_1()
#'
#' @param x An Integer. Gives the dataset that is currently processed.
#' @param padj A String. Defines the method to be used for p-value adjustment.
#'   Valid values are "none" (default) or values for "method" in
#'   stats::p.adjust.
#' @param export A Boolean. If TRUE, correlation values and p-values will be
#'   exported.
#'  This can save time if you plan on re-running the analysis since computing
#'  pari-wise correlations is a bottleneck of the analysis. Default is FALSE.
#' @param import A list. Each slot represents a dataset and contains a vector of
#'   two file names, the first is the name of the correlation file of that
#'   dataset exported in previous runs.
#'  The second is the name of the p-value file exported in a previous run. For
#'  details, see the information file found in the repository. Default is NULL.
#' @param bayes Sanchez-Taltavull et al. (2016) suggest superiority of Bayesian
#'   correlation analysis to Pearson correlation in some cases.
#'  Therefore, the Pearson correlation values can be weighted with Bayesian
#'  correlation values. To do so, set the "bayes"-parameter to TRUE. Default is
#'  FALSE, using only Pearson correlations.
#' @param alpha A numeric value in `[0,1]`. Allows to adjust the strength of the
#'   Bayes weighting: For alpha = 0 the Pearson correlation values remain
#'   unaltered, for alpha = 1 the Pearson correlation value and the Bayesian
#'   correlation value contribute equally to the final correlation.
#' @param prior An integer, either 2 or 3, using prior 2 or 3 for the Bayes
#'   weighting as described in "Bayesian correlation analysis for sequence count
#'   data" by Sanchez-Taltavull et al. (2016).
#' @param corr_method Method for the correlation calculation if bayes is FALSE.
#'   Supported values are 'pearson' and 'spearman'.
#' @noRd
run_expression_analysis_1_body <- function(
    x,
    bayes,
    prior,
    alpha,
    padj,
    export,
    import,
    corr_method,
    corr_backend = "auto", hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    message("Currently processed dataset: ", hcobject[["layers_names"]][x])
    output <- list()

    # retrieve gene count matrix for current layer:
    count_table <- hcobject[["data"]][[base::paste0("set", x, "_counts")]]

    # retrieve meta information for current layer:
    anno_table <- hcobject[["data"]][[base::paste0("set", x, "_anno")]]

    # filter for top most variant genes if required:

    top_var <- hcobject[["layer_settings"]][[base::paste0(
        "set",
        x
    )]][["top_var"]]
    if (!top_var == "all") {
        message("...extracting ", top_var, " top variant genes...")
    }

    # sort the count data based on the genes' decreasing variance:
    ds <- count_table[base::order(
        base::apply(count_table, 1, stats::var),
        decreasing = TRUE
    ), ]

    output[["ds"]] <- ds

    # filter:
    if (!hcobject[["layer_settings"]][[base::paste0("set", x)]][["top_var"]] == "all") {
        dd2 <- utils::head(
            ds,
            hcobject[["layer_settings"]][[base::paste0("set", x)]][["top_var"]]
        )
    } else {
        dd2 <- ds
    }

    output[["topvar"]] <- dd2
    dd2 <- t(dd2)


    # calculate pair-wise correlations:
    corr_calc_out <- pwcorr(
        dd2 = dd2,
        layer_set = hcobject[["layer_settings"]][[base::paste0("set", x)]],
        bayes = bayes,
        prior = prior,
        alpha = alpha,
        padj = padj,
        export = export,
        layer = x,
        import = import,
        corr_method = corr_method,
        corr_backend = corr_backend, hcobject = hcobject
    )

    output[["corr_calc_out"]] <- corr_calc_out

    # calculate cut-off statistics:
    message("...calculating cutoff statistics...")
    cutoff_stats <- .hc_cutoff_stats_fast(
        correlation_df_filt = corr_calc_out[["correlation_df_filt"]],
        range_cutoff = corr_calc_out[["range_cutoff"]],
        print.all.plots = hcobject[["layer_settings"]][[base::paste0("set", x)]][["print_distribution_plots"]],
        x = x,
        min_nodes = hcobject[["global_settings"]][["min_nodes_number_for_network"]],
        hcobject = hcobject
    )


    output[["cutoff_stats"]] <- cutoff_stats

    # reshape cutoff stats:
    cutoff_calc_out <- reshape_cutoff_stats(cutoff_stats = cutoff_stats)

    output[["cutoff_calc_out"]] <- cutoff_calc_out


    return(output)
}

#' Calculate p-value
#'
#' Calculates the p-value ofd a given value based on a reference distribution.
#' @param x Value for which to calculate the p-value
#' @param mu The mean of the reference population
#' @param sigma The standard deviation of the reference population
#' @param n The size of the reference population
#' @noRd
calc_pval <- function(x, mu, sigma, n) {
    z <- (x - mu) / (sigma / base::sqrt(n))
    p <- stats::pnorm(-base::abs(z))
    return(p)
}

#' Fast drop-in replacement for `Hmisc::rcorr()`
#'
#' Computes a dense gene-by-gene correlation matrix together with the matching
#' two-sided p-value matrix, returning the same `list(r, P, n)` structure as
#' [Hmisc::rcorr()]. Correlations are obtained from the cross-product of the
#' column-standardised matrix (a BLAS matmul, which is ~13-25x faster than
#' `rcorr`'s single-threaded Fortran), and p-values from the analytic
#' t-distribution formula that `rcorr` itself uses, so results are numerically
#' identical to `rcorr` (to floating-point precision).
#'
#' The fast path assumes complete observations (constant `n` across all pairs).
#' If the input contains `NA`s, `rcorr`'s pairwise-complete semantics change the
#' effective `n` per pair, so `backend = "auto"` transparently falls back to
#' [Hmisc::rcorr()] to keep results exact. Use `backend = "rcorr"` to force the
#' original behaviour.
#'
#' @param x A samples-by-genes numeric matrix (correlations across columns), as
#'   passed to [Hmisc::rcorr()].
#' @param type Either "pearson" (default) or "spearman". Spearman ranks each
#'   column first, then applies the Pearson path, matching `rcorr`.
#' @param backend "auto" (fast cross-product path with automatic `rcorr`
#'   fallback on `NA`s) or "rcorr" (always use [Hmisc::rcorr()]).
#' @return A list with elements `r` (correlation matrix), `P` (p-value matrix,
#'   `NA` on the diagonal) and `n` (pairwise observation-count matrix).
#' @noRd
.hc_fast_rcorr <- function(x, type = "pearson", backend = "auto") {
    x <- base::as.matrix(x)
    backend <- base::match.arg(backend, c("auto", "rcorr"))
    if (!type %in% c("pearson", "spearman")) {
        stop(
            "Parameter 'type' must be either 'pearson' or 'spearman'.",
            call. = FALSE
        )
    }

    has_na <- base::anyNA(x)
    if (backend == "rcorr" || has_na) {
        if (has_na && backend == "auto") {
            message(
                "...NAs detected in expression matrix; using Hmisc::rcorr ",
                "for exact pairwise-complete p-values..."
            )
        }
        return(Hmisc::rcorr(x, type = type))
    }

    n <- base::nrow(x)
    if (n < 3L) {
        stop(
            "Need at least 3 observations (samples) to compute ",
            "correlation p-values.",
            call. = FALSE
        )
    }

    # Spearman: rank each column, then treat as Pearson (matches Hmisc::rcorr).
    if (type == "spearman") {
        x <- base::apply(x, 2, base::rank)
    }

    # Correlation via cross-product of column-standardised data (BLAS matmul).
    # `scale` already yields the per-column SDs, so reuse them to flag constant
    # columns instead of a second pass.
    xs <- base::scale(x)
    col_sd <- base::attr(xs, "scaled:scale")
    zero_var <- !base::is.finite(col_sd) | col_sd == 0
    r <- base::crossprod(xs) / (n - 1)
    r[r > 1] <- 1
    r[r < -1] <- -1

    # Analytic two-sided t p-values -- the exact formula Hmisc::rcorr uses.
    # (Constant columns give NaN here; they are overwritten with NA below.)
    df <- n - 2
    # |r| can exceed 1 by rounding; the t statistic is then undefined (NaN).
    ratio <- df / (1 - r^2)
    ratio[!base::is.na(ratio) & ratio < 0] <- NaN
    tstat <- r * base::sqrt(ratio)
    P <- 2 * stats::pt(-base::abs(tstat), df)

    base::diag(r) <- 1
    base::diag(P) <- NA_real_

    # Constant columns have undefined correlation; match rcorr by returning NA.
    if (base::any(zero_var)) {
        r[zero_var, ] <- NA_real_
        r[, zero_var] <- NA_real_
        P[zero_var, ] <- NA_real_
        P[, zero_var] <- NA_real_
    }

    gene_names <- base::colnames(x)
    base::rownames(r) <- base::colnames(r) <- gene_names
    base::rownames(P) <- base::colnames(P) <- gene_names
    n_matrix <- base::matrix(
        base::as.integer(n),
        nrow = base::ncol(x),
        ncol = base::ncol(x),
        dimnames = base::list(gene_names, gene_names)
    )

    base::list(r = r, P = P, n = n_matrix)
}

#' Read and validate an imported correlation / p-value matrix pair
#'
#' The two files are written independently and may be sorted differently, so
#' the p-value matrix is aligned to the correlation matrix by gene name rather
#' than trusting that row `i` means the same gene in both. Without that,
#' p-values are silently attached to the wrong gene pairs.
#' @noRd
.hc_read_correlation_import <- function(paths, layer) {
    where <- base::paste0("`import` entry for layer ", layer)
    if (base::length(paths) != 2L ||
        base::anyNA(paths) ||
        !base::all(base::nzchar(paths))) {
        stop(
            where,
            " must be either NA or exactly two file paths: the ",
            "correlation ",
            "matrix and the matching p-value matrix.",
            call. = FALSE
        )
    }
    missing_files <- paths[!base::file.exists(paths)]
    if (base::length(missing_files) > 0) {
        stop(
            where,
            ": file not found: ",
            base::paste(missing_files, collapse = ", "),
            call. = FALSE
        )
    }

    read_one <- function(path, what) {
        m <- base::as.matrix(
            utils::read.table(path, header = TRUE, check.names = FALSE)
        )
        if (base::nrow(m) != base::ncol(m)) {
            stop(
                where,
                ": the ",
                what,
                " matrix in `",
                path,
                "` is ",
                base::nrow(m),
                " x ", base::ncol(m), " and must be square.",
                call. = FALSE
            )
        }
        if (!base::is.numeric(m)) {
            stop(
                where,
                ": the ",
                what,
                " matrix in `",
                path,
                "` is not numeric.",
                call. = FALSE
            )
        }
        genes <- base::colnames(m)
        if (base::is.null(genes) ||
            base::anyNA(genes) ||
            !base::all(base::nzchar(genes))) {
            stop(
                where,
                ": the first line of `",
                path,
                "` must hold the gene names, ",
                "which are used as both column and row names.",
                call. = FALSE
            )
        }
        if (base::anyDuplicated(genes) > 0) {
            stop(
                where, ": `", path, "` repeats gene name(s): ",
                base::paste(
                    base::unique(genes[base::duplicated(genes)]),
                    collapse = ", "
                ), ".",
                call. = FALSE
            )
        }
        base::rownames(m) <- genes
        m
    }

    r <- read_one(paths[[1]], "correlation")
    pv <- read_one(paths[[2]], "p-value")

    if (!base::setequal(base::colnames(r), base::colnames(pv))) {
        only_r <- base::setdiff(base::colnames(r), base::colnames(pv))
        only_p <- base::setdiff(base::colnames(pv), base::colnames(r))
        stop(
            where,
            ": the correlation and p-value matrices describe different ",
            "genes",
            if (base::length(only_r)) {
                base::paste0(
                    "; only in the correlation matrix: ",
                    base::paste(utils::head(only_r, 5), collapse = ", ")
                )
            } else {
                ""
            },
            if (base::length(only_p)) {
                base::paste0(
                    "; only in the p-value matrix: ",
                    base::paste(utils::head(only_p, 5), collapse = ", ")
                )
            } else {
                ""
            },
            ".",
            call. = FALSE
        )
    }
    # Align rather than assume: the files may be sorted differently.
    pv <- pv[base::colnames(r), base::colnames(r), drop = FALSE]

    finite_r <- r[base::is.finite(r)]
    if (base::length(finite_r) > 0 &&
        (base::min(finite_r) < -1 || base::max(finite_r) > 1)) {
        stop(where, ": correlation values must lie in [-1, 1].", call. = FALSE)
    }
    finite_p <- pv[base::is.finite(pv)]
    if (base::length(finite_p) > 0 &&
        (base::min(finite_p) < 0 || base::max(finite_p) > 1)) {
        stop(where, ": p-values must lie in [0, 1].", call. = FALSE)
    }

    list(r = r, P = pv)
}

#' Calculate Pair-Wise Correlations
#'
#' The function calculates the pair-wise correlations for all genes in each
#' dataset and performs multiple-testing correction.
#'  Alternatively, previously calculated correlations and p-values can be
#'  imported. Pearson correlation coefficient may be weighted with Bayesian
#'  correlations.
#'  Correlations and p-values may be exported.
#' @param dd2 Transposed gene expression matrix.
#' @param padj A String. Defines the method to be used for p-value adjustment.
#'   Valid values are "none" (default) or values for "method" in
#'   stats::p.adjust.
#' @param export A Boolean. If TRUE, correlation values and p-values will be
#'   exported.
#'  This can save time if you plan on re-running the analysis since computing
#'  pari-wise correlations is a bottleneck of the analysis. Default is FALSE.
#' @param import A list. Each slot represents a dataset and contains a vector of
#'   two file names, the first is the name of the correlation file of that
#'   dataset exported in previous runs.
#'  The second is the name of the p-value file exported in a previous run. For
#'  details, see the information file found in the repository. Default is NULL.
#' @param bayes Sanchez-Taltavull et al. (2016) suggest superiority of Bayesian
#'   correlation analysis to Pearson correlation in some cases.
#'  Therefore, the Pearson correlation values can be weighted with Bayesian
#'  correlation values. To do so, set the "bayes"-parameter to TRUE. Default is
#'  FALSE, using only Pearson correlations.
#' @param alpha A numeric value in `[0,1]`. Allows to adjust the strength of the
#'   Bayes weighting: For alpha = 0 the Pearson correlation values remain
#'   unaltered, for alpha = 1 the Pearson correlation value and the Bayesian
#'   correlation value contribute equally to the final correlation.
#' @param prior An integer, either 2 or 3, using prior 2 or 3 for the Bayes
#'   weighting as described in "Bayesian correlation analysis for sequence count
#'   data" by Sanchez-Taltavull et al. (2016).
#' @param layer_set The layer specific settings for this layer.
#' @param layer An Integer indicating the currently processed dataset.
#' @param corr_backend Correlation backend: "auto" (fast cross-product path via
#'   `.hc_fast_rcorr()`, with automatic `Hmisc::rcorr` fallback on `NA`s) or
#'   "rcorr" (always use `Hmisc::rcorr`). Default "auto".
#' @noRd
pwcorr <- function(
    dd2,
    layer_set,
    bayes,
    prior,
    alpha,
    padj,
    export,
    layer,
    import,
    corr_method,
    corr_backend = "auto", hcobject
) {
    on.exit(base::rm(hcobject), add = TRUE)
    message("...calculating pairwise correlations...")

    if (!base::is.character(corr_method) || base::length(corr_method) != 1L ||
        base::is.na(corr_method) || !corr_method %in% c(
        "pearson",
        "spearman"
    )) {
        stop(
            "Parameter 'corr_method' must be either 'pearson' or 'spearman'.",
            call. = FALSE
        )
    }

    output <- list()

    # Import of pre-calculated correlation values and their p-values. One layer
    # is treated exactly like several: the entry for this layer is either NA,
    # which the documentation defines as "do not import", or the two file paths.
    import_spec <- NULL
    if (!base::is.null(import) && base::length(import) > 0) {
        if (layer > base::length(import)) {
            stop(
                "`import` has ", base::length(
                    import
                ), " entries but layer ", layer,
                " was requested. Provide one entry per layer.",
                call. = FALSE
            )
        }
        entry <- import[[layer]]
        if (!(base::length(entry) == 1 && base::all(base::is.na(entry)))) {
            import_spec <- base::as.character(entry)
        }
    }

    if (!base::is.null(import_spec)) {
        message("...importing correlation matrix from file...")
        correlation_matrix <- .hc_read_correlation_import(
            import_spec,
            layer = layer
        )
    } else {
        correlation_matrix <- .hc_fast_rcorr(
            base::as.matrix(dd2),
            type = corr_method,
            backend = corr_backend
        )
    }

    # export correlations and p-values for future re-runs to avoid the
    # bottleneck:
    if (export) {
        utils::write.table(
            x = correlation_matrix[["r"]],
            file = base::paste0(
                hcobject[["working_directory"]][["dir_output"]],
                hcobject[["global_settings"]][["save_folder"]],
                "/correlation_matrix_",
                hcobject[["layers_names"]][layer],
                "_correlations.txt"
            ),
            quote = FALSE, row.names = FALSE, col.names = TRUE, dec = "."
        )
        utils::write.table(
            x = correlation_matrix[["P"]],
            file = base::paste0(
                hcobject[["working_directory"]][["dir_output"]],
                hcobject[["global_settings"]][["save_folder"]],
                "/correlation_matrix_",
                hcobject[["layers_names"]][layer],
                "_pvalues.txt"
            ),
            quote = FALSE, row.names = FALSE, col.names = TRUE, dec = "."
        )
    }

    # Reshape the upper triangle without materialising a second full
    # `upper.tri()` matrix for the p-values.
    ind <- base::which(
        base::upper.tri(correlation_matrix[["r"]], diag = FALSE),
        arr.ind = TRUE
    )
    gene_names <- base::colnames(correlation_matrix[["r"]])
    correlation_df <- base::data.frame(
        V1 = gene_names[ind[, 1L]],
        V2 = gene_names[ind[, 2L]],
        rval = base::as.numeric(correlation_matrix[["r"]][ind]),
        pval = base::as.numeric(correlation_matrix[["P"]][ind]),
        stringsAsFactors = FALSE
    )

    # Bayes weighting:
    if (bayes) {
        correlation_df[["rval"]] <- bayes_weighting(
            dd2 = dd2,
            alpha = alpha,
            prior = prior,
            pearson_rval = correlation_df[["rval"]]
        )
    }

    # multiple testing correction:
    if (!padj == "none") {
        message(
            "...conducting multiple testing correction using method ",
            padj,
            "..."
        )
        correlation_df[["pval"]] <- stats::p.adjust(
            correlation_df[["pval"]],
            method = padj
        )
    }


    # Retain finite, significant positive correlations. Undefined pairs can
    # occur for constant genes and must not turn into all-NA rows during
    # subsetting.
    finite_pairs <- base::is.finite(correlation_df[["pval"]]) &
        base::is.finite(correlation_df[["rval"]])
    correlation_df_filt <- correlation_df[
        finite_pairs & correlation_df[["pval"]] < 0.05 & correlation_df[["rval"]] > 0, ,
        drop = FALSE
    ]


    # range of cutoff min to max (correlation)
    finite_correlations <- correlation_df[["rval"]][base::is.finite(
        correlation_df[["rval"]]
    )]
    if (base::length(finite_correlations) == 0L) {
        stop(
            "No finite pairwise correlations could be calculated. ",
            "Check whether at least two genes have non-constant ",
            "expression profiles.",
            call. = FALSE
        )
    }
    range_cutoff <- base::seq(
        from = layer_set[["min_corr"]], to = base::max(finite_correlations),
        length.out = layer_set[["range_cutoff_length"]]
    )
    range_cutoff <- base::round(range_cutoff, 3)
    if (base::length(range_cutoff) > layer_set[["range_cutoff_length"]]) {
        range_cutoff <- range_cutoff[base::seq_len(
            layer_set[["range_cutoff_length"]]
        )]
    } else {
        range_cutoff <- range_cutoff
    }


    output[["corr_mat"]] <- correlation_matrix
    output[["correlation_df"]] <- correlation_df
    output[["correlation_df_filt"]] <- correlation_df_filt
    output[["range_cutoff"]] <- range_cutoff

    return(output)
}

#' Function That Weights Given Pearson Correlation Coefficients With Bayes
#' Correlation Values
#'
#' @param dd2 Transposed gene expression matrix.
#' @param alpha A numeric value in `[0,1]`. Allows to adjust the strength of the
#'   Bayes weighting: For alpha = 0 the Pearson correlation values remain
#'   unaltered, for alpha = 1 the Pearson correlation value and the Bayesian
#'   correlation value contribute equally to the final correlation.
#' @param prior An integer, either 2 or 3, using prior 2 or 3 for the Bayes
#'   weighting as described in "Bayesian correlation analysis for sequence count
#'   data" by Sanchez-Taltavull et al. (2016).
#' @param pearson_rval A vector of Pearson Correlation Coefficients that are to
#'   be weighted.
#' @noRd
bayes_weighting <- function(
    dd2,
    alpha,
    prior,
    pearson_rval
) {
    # use prior 2 as described in "Bayesian correlation analysis for sequence
    # count data" by Sanchez-Taltavull et al. (2016).
    if (prior == 2) {
        message("---weighting pearson with bayes using prior: 2---")
        # bayes:
        corr_b <- Bayes_Corr_Prior2(X = base::t(dd2))
        # use prior 3 as described in "Bayesian correlation analysis for
        # sequence count data" by Sanchez-Taltavull et al. (2016).
    } else {
        message("---weighting pearson with bayes using prior: 3---")
        # bayes:
        corr_b <- Bayes_Corr_Prior3(X = base::t(dd2))
    }

    # reshape matrix:
    ind <- base::which(base::upper.tri(corr_b, diag = FALSE), arr.ind = TRUE)
    correlation_df2 <- base::cbind(ind, corr_b[ind]) %>% base::as.data.frame()
    correlation_df2[, 1] <- base::colnames(dd2)[correlation_df2[, 1]]
    correlation_df2[, 2] <- base::colnames(dd2)[correlation_df2[, 2]]
    base::colnames(correlation_df2) <- c("V1", "V2", "rval")
    weighted_pearson <- (pearson_rval + (alpha * correlation_df2[["rval"]])) / (1 + alpha)

    return(weighted_pearson)
}

#' Computing The Bayesian Correlations Assuming Second (Dirichlet-marginalized)
#' Prior
#'
#' This function has been taken from  "Bayesian correlation analysis for
#' sequence count data" by Sanchez-Taltavull et al. (2016),
#' https://doi.org/10.1371/journal.pone.0163595.s001
#' @noRd
Bayes_Corr_Prior2 <- function(X) {
    d <- base::dim(X)
    alpha0 <- base::rep(1 / d[1], d[2])
    beta0 <- base::rep(1 - 1 / d[1], d[2])
    Bcorrvals <- Bayes_Corr(alpha0, beta0, X)
    return(Bcorrvals)
}

#' Computing The Bayesian Correlations Assuming Third (zero count-motivated)
#' Prior
#'
#' This function has been taken from  "Bayesian correlation analysis for
#' sequence count data" by Sanchez-Taltavull et al. (2016),
#' https://doi.org/10.1371/journal.pone.0163595.s001
#' @noRd
Bayes_Corr_Prior3 <- function(X) {
    d <- base::dim(X)
    cs <- base::colSums(X)
    alpha0 <- (cs + 1) / (base::max(cs) + 1)
    beta0 <- base::rep(1, d[2])
    Bcorrvals <- Bayes_Corr(alpha0, beta0, X)
    return(Bcorrvals)
}

#' Function To Compute Bayesian Correlation Coefficients
#'
#' This function has been taken from  "Bayesian correlation analysis for
#' sequence count data" by Sanchez-Taltavull et al. (2016),
#' https://doi.org/10.1371/journal.pone.0163595.s001
#' @noRd
Bayes_Corr <- function(alpha0, beta0, X) {
    nrowsX <- base::nrow(X)
    k <- base::ncol(X)
    cs <- base::colSums(X)
    alphas <- base::matrix(
        base::rep(alpha0, nrowsX),
        nrow = nrowsX,
        byrow = TRUE
    ) + X
    betas <- base::matrix(base::rep(beta0, nrowsX), nrow = nrowsX, byrow = TRUE) + base::matrix(base::rep(cs, nrowsX), nrow = nrowsX, byrow = TRUE) - X
    alphasPLUSbetas <- alphas + betas

    # First BIG product term for covariance formula
    Psi <- alphas / alphasPLUSbetas - base::matrix(
        base::rep(base::rowSums(alphas / alphasPLUSbetas) / k, k),
        ncol = k,
        byrow = FALSE
    )

    # Covariance matrix
    cov_mtrx <- Psi %*% base::t(Psi) / k

    # Variances (this is a column vector of length = nrowsX)
    var_vec <- base::as.matrix(
        (base::rowSums(
            (alphas * betas) / ((alphasPLUSbetas^2) * (alphasPLUSbetas + 1))
        ) + base::rowSums(Psi^2)) / k
    )

    Bcorrvals <- cov_mtrx / base::sqrt(var_vec %*% base::t(var_vec))
    base::diag(Bcorrvals) <- 1
    return(Bcorrvals)
}
