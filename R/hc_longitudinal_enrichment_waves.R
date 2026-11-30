#' Normalize enrichment summary table shape
#' @noRd
.hc_normalize_enrichment_summary <- function(df) {
    if (base::is.null(df) || !base::is.data.frame(df) || base::nrow(df) == 0) {
        return(NULL)
    }
    out <- base::as.data.frame(df, stringsAsFactors = FALSE)

    if (!"database" %in% base::colnames(out) && "DB" %in% base::colnames(out)) {
        out$database <- base::as.character(out$DB)
    }
    if (!"cluster" %in% base::colnames(out) &&
        "color" %in% base::colnames(out)) {
        out$cluster <- base::as.character(out$color)
    }
    if (!"term" %in% base::colnames(out) &&
        "Description" %in% base::colnames(out)) {
        out$term <- base::as.character(out$Description)
    }
    if (!"qvalue" %in% base::colnames(out)) {
        if ("p.adjust" %in% base::colnames(out)) {
            out$qvalue <- .hc_as_numeric_safely(out$p.adjust)
        } else if ("pvalue" %in% base::colnames(out)) {
            out$qvalue <- .hc_as_numeric_safely(out$pvalue)
        } else {
            out$qvalue <- NA_real_
        }
    }
    if (!"rank" %in% base::colnames(out)) {
        out$rank <- NA_integer_
    }
    if (!"module_label" %in% base::colnames(out) &&
        "module" %in% base::colnames(out)) {
        out$module_label <- base::as.character(out$module)
    }
    if (!"geneID" %in% base::colnames(out)) {
        out$geneID <- NA_character_
    }

    need <- c("database", "cluster", "term")
    if (!base::all(need %in% base::colnames(out))) {
        return(NULL)
    }

    out$database <- base::as.character(out$database)
    out$cluster <- base::as.character(out$cluster)
    out$term <- base::as.character(out$term)
    out$module_label <- base::as.character(out$module_label)
    out$rank <- .hc_as_numeric_safely(out$rank)
    out$qvalue <- .hc_as_numeric_safely(out$qvalue)
    out$geneID <- base::as.character(out$geneID)

    keep <- !base::is.na(out$database) &
        !base::is.na(out$cluster) &
        !base::is.na(out$term) &
        out$database != "" &
        out$cluster != "" &
        out$term != ""
    out <- out[keep, , drop = FALSE]
    if (base::nrow(out) == 0) {
        return(NULL)
    }

    cols <- c(
        "database",
        "cluster",
        "module_label",
        "term",
        "rank",
        "qvalue",
        "geneID"
    )
    miss <- cols[!cols %in% base::colnames(out)]
    if (base::length(miss) > 0) {
        for (nm in miss) {
            out[[nm]] <- NA
        }
    }
    out <- out[, cols, drop = FALSE]
    base::rownames(out) <- NULL
    out
}

#' Resolve enrichment summary table from satellite storage
#' @noRd
.hc_collect_enrichment_summary <- function(
    hc,
    enrichment_table = c(
        "selected",
        "all",
        "significant"
    )
) {
    enrichment_table <- base::match.arg(enrichment_table)
    sat <- as.list(hc@satellite)
    store <- sat[["enrichments"]]
    if (base::is.null(store) || !base::is.list(store)) {
        store <- list()
    }

    table_key <- switch(enrichment_table,
        selected = "selected_enrichments_all_dbs",
        all = "all_enrichments_all_dbs",
        significant = "significant_enrichments_all_dbs"
    )

    collected <- list()

    direct <- .hc_normalize_enrichment_summary(store[[table_key]])
    if (base::is.null(direct)) {
        direct <- .hc_normalize_enrichment_summary(sat[[table_key]])
    }
    if (!base::is.null(direct) && base::nrow(direct) > 0) {
        collected[[base::length(collected) + 1L]] <- direct
    }

    if (identical(enrichment_table, "selected") &&
        base::is.list(store[["top_all_dbs"]])) {
        top_all <- .hc_normalize_enrichment_summary(
            store[["top_all_dbs"]][["result"]]
        )
        if (!base::is.null(top_all) && base::nrow(top_all) > 0) {
            collected[[base::length(collected) + 1L]] <- top_all
        }
    }

    subkey <- switch(enrichment_table,
        selected = "selected_enrichments",
        all = "all_enrichments",
        significant = "significant_enrichments"
    )
    per_db_keys <- base::grep("^top_", base::names(store), value = TRUE)
    per_db_keys <- per_db_keys[!per_db_keys %in% c(
        "top_all_dbs",
        "top_all_dbs_mixed"
    )]
    if (base::length(per_db_keys) == 0) {
        return(NULL)
    }

    collected <- base::lapply(per_db_keys, function(k) {
        ent <- store[[k]]
        if (base::is.null(ent) || !base::is.list(ent)) {
            return(NULL)
        }
        .hc_normalize_enrichment_summary(ent[[subkey]])
    })
    collected <- collected[!base::vapply(
        collected,
        base::is.null,
        FUN.VALUE = base::logical(1)
    )]
    if (base::length(collected) == 0) {
        return(NULL)
    }
    out <- base::do.call(base::rbind, collected)
    out <- out[!base::duplicated(
        base::do.call(base::paste, c(out, sep = "\r"))
    ), , drop = FALSE]
    base::rownames(out) <- NULL
    out
}

#' Build safe wrapped term labels for longitudinal enrichment plots
#' @noRd
.hc_safe_longitudinal_term_label <- function(term, wrap_term) {
    term <- base::as.character(term)
    base::vapply(term, function(x) {
        term_clean <- .hc_clean_enrichment_term_label(x)
        label <- tryCatch(
            wrap_term(term_clean),
            error = function(e) NA_character_
        )
        label <- base::as.character(label)[1]
        if (base::is.na(label) || !base::nzchar(base::trimws(label))) {
            label <- base::as.character(term_clean)[1]
        }
        if (base::is.na(label) || !base::nzchar(base::trimws(label))) {
            label <- base::as.character(x)[1]
        }
        if (base::is.na(label) || !base::nzchar(base::trimws(label))) {
            label <- "Term unavailable"
        }
        label
    }, FUN.VALUE = base::character(1))
}

#' Build safe panel labels for longitudinal enrichment plots
#' @noRd
.hc_longitudinal_panel_label <- function(module, rank_label, term_display) {
    module <- base::as.character(module)
    rank_label <- base::as.character(rank_label)
    term_display <- base::as.character(term_display)

    module[base::is.na(module) | !base::nzchar(
        base::trimws(module)
    )] <- "Module"
    rank_label[base::is.na(rank_label) | !base::nzchar(
        base::trimws(rank_label)
    )] <- "Top"
    term_display[base::is.na(term_display) | !base::nzchar(base::trimws(term_display))] <- "Term unavailable"

    base::paste0(module, ": ", rank_label, "\n", term_display)
}

#' Rebuild contiguous per-module top-term ranks after downstream filtering
#' @noRd
.hc_longitudinal_rank_lookup <- function(
    top_df,
    wrap_term,
    valid_terms = NULL
) {
    out_cols <- c(
        "module",
        "term",
        "term_rank",
        "term_rank_label",
        "term_label",
        "module_color",
        "rank",
        "qvalue"
    )
    empty <- stats::setNames(
        base::vector("list", base::length(out_cols)),
        out_cols
    )
    empty$module <- base::character(0)
    empty$term <- base::character(0)
    empty$term_rank <- base::integer(0)
    empty$term_rank_label <- base::character(0)
    empty$term_label <- base::character(0)
    empty$module_color <- base::character(0)
    empty$rank <- base::numeric(0)
    empty$qvalue <- base::numeric(0)
    empty <- base::as.data.frame(empty, stringsAsFactors = FALSE)

    top_df <- base::as.data.frame(top_df, stringsAsFactors = FALSE)
    if (base::nrow(top_df) == 0) {
        return(empty)
    }

    miss <- base::setdiff(
        c("module", "term", "module_color", "rank", "qvalue"),
        base::colnames(top_df)
    )
    if (base::length(miss) > 0) {
        for (nm in miss) {
            top_df[[nm]] <- NA
        }
    }

    top_df$module <- base::as.character(top_df$module)
    top_df$term <- base::as.character(top_df$term)
    top_df$module_color <- base::as.character(top_df$module_color)
    top_df <- top_df[
        !base::is.na(top_df$module) & base::nzchar(
            base::trimws(top_df$module)
        ) &
            !base::is.na(top_df$term) & base::nzchar(
            base::trimws(top_df$term)
        ), ,
        drop = FALSE
    ]
    if (base::nrow(top_df) == 0) {
        return(empty)
    }

    if (!base::is.null(valid_terms)) {
        valid_terms <- base::as.data.frame(
            valid_terms,
            stringsAsFactors = FALSE
        )
        if (base::nrow(valid_terms) == 0 ||
            !base::all(c("module", "term") %in% base::colnames(valid_terms))) {
            return(empty)
        }
        valid_key <- base::paste(
            base::as.character(valid_terms$module),
            base::as.character(valid_terms$term),
            sep = "\r"
        )
        top_key <- base::paste(top_df$module, top_df$term, sep = "\r")
        top_df <- top_df[top_key %in% valid_key, , drop = FALSE]
        if (base::nrow(top_df) == 0) {
            return(empty)
        }
    }

    top_df$rank_num <- .hc_as_numeric_safely(top_df$rank)
    top_df$q_num <- .hc_as_numeric_safely(top_df$qvalue)
    out <- base::lapply(base::split(top_df, top_df$module), function(x) {
        x <- x[!base::duplicated(x$term), , drop = FALSE]
        x <- x[
            base::order(
                ifelse(base::is.na(x$rank_num), Inf, x$rank_num),
                ifelse(base::is.na(x$q_num), Inf, x$q_num),
                x$term
            ), ,
            drop = FALSE
        ]
        x$term_rank <- base::seq_len(base::nrow(x))
        x$term_rank_label <- base::paste0("Top ", x$term_rank)
        x$term_label <- .hc_safe_longitudinal_term_label(
            x$term,
            wrap_term = wrap_term
        )
        x
    })
    out <- out[!base::vapply(
        out,
        function(x) base::is.null(x) || base::nrow(x) == 0,
        FUN.VALUE = base::logical(1)
    )]
    if (base::length(out) == 0) {
        return(empty)
    }
    out <- base::do.call(base::rbind, out)
    out <- out[, c(
        "module",
        "term",
        "term_rank",
        "term_rank_label",
        "term_label",
        "module_color",
        "rank_num",
        "q_num"
    ), drop = FALSE]
    base::colnames(out)[base::colnames(out) == "rank_num"] <- "rank"
    base::colnames(out)[base::colnames(out) == "q_num"] <- "qvalue"
    out <- out[!base::duplicated(
        base::paste(out$module, out$term, sep = "\r")
    ), , drop = FALSE]
    base::rownames(out) <- NULL
    out
}

#' Try GSVA-based ssGSEA scoring across API variants
#' @noRd
.hc_try_gsva_ssgsea <- function(
    expr_mat,
    gene_sets,
    alpha = 0.25,
    normalize = TRUE
) {
    if (!requireNamespace("GSVA", quietly = TRUE)) {
        return(NULL)
    }
    err_state <- new.env(parent = emptyenv())
    err_state$message <- NULL
    out <- NULL

    if (base::exists("ssgseaParam", where = asNamespace("GSVA"), inherits = FALSE)) {
        out <- tryCatch(
            {
                param <- GSVA::ssgseaParam(
                    exprData = expr_mat,
                    geneSets = gene_sets,
                    alpha = alpha,
                    normalize = normalize
                )
                tryCatch(
                    GSVA::gsva(param, verbose = FALSE),
                    error = function(e) GSVA::gsva(param)
                )
            },
            error = function(e) {
                err_state$message <- conditionMessage(e)
                NULL
            }
        )
    }

    if (base::is.null(out)) {
        out <- tryCatch(
            {
                GSVA::gsva(
                    expr = expr_mat,
                    gset.idx.list = gene_sets,
                    method = "ssgsea",
                    alpha = alpha,
                    ssgsea.norm = normalize,
                    verbose = FALSE
                )
            },
            error = function(e1) {
                tryCatch(
                    {
                        GSVA::gsva(
                            expr_mat,
                            gene_sets,
                            method = "ssgsea",
                            alpha = alpha,
                            ssgsea.norm = normalize,
                            verbose = FALSE
                        )
                    },
                    error = function(e2) {
                        err_state$message <- base::paste(
                            conditionMessage(e1),
                            conditionMessage(e2),
                            sep = " | "
                        )
                        NULL
                    }
                )
            }
        )
    }

    if (base::is.null(out)) {
        return(NULL)
    }
    out <- base::as.matrix(out)
    if (base::nrow(out) == 0 || base::ncol(out) == 0) {
        return(NULL)
    }
    base::attr(out, "error_message") <- err_state$message
    out
}

#' Try GSVA-based z-score scoring across API variants
#' @noRd
.hc_try_gsva_zscore <- function(expr_mat, gene_sets) {
    if (!requireNamespace("GSVA", quietly = TRUE)) {
        return(NULL)
    }
    err_state <- new.env(parent = emptyenv())
    err_state$message <- NULL
    out <- NULL

    if (base::exists("zscoreParam", where = asNamespace("GSVA"), inherits = FALSE)) {
        out <- tryCatch(
            {
                param <- GSVA::zscoreParam(
                    exprData = expr_mat,
                    geneSets = gene_sets
                )
                tryCatch(
                    GSVA::gsva(param, verbose = FALSE),
                    error = function(e) GSVA::gsva(param)
                )
            },
            error = function(e) {
                err_state$message <- conditionMessage(e)
                NULL
            }
        )
    }

    if (base::is.null(out)) {
        out <- tryCatch(
            {
                GSVA::gsva(
                    expr = expr_mat,
                    gset.idx.list = gene_sets,
                    method = "zscore",
                    verbose = FALSE
                )
            },
            error = function(e1) {
                tryCatch(
                    {
                        GSVA::gsva(
                            expr_mat,
                            gene_sets,
                            method = "zscore",
                            verbose = FALSE
                        )
                    },
                    error = function(e2) {
                        err_state$message <- base::paste(
                            conditionMessage(e1),
                            conditionMessage(e2),
                            sep = " | "
                        )
                        NULL
                    }
                )
            }
        )
    }

    if (base::is.null(out)) {
        return(NULL)
    }
    out <- base::as.matrix(out)
    if (base::nrow(out) == 0 || base::ncol(out) == 0) {
        return(NULL)
    }
    base::attr(out, "error_message") <- err_state$message
    out
}

#' Z-scale scores within groups for plotting
#' @noRd
.hc_add_groupwise_zscores <- function(
    df,
    value_col = "score",
    group_cols = c("module", "term"),
    out_col = "score_plot"
) {
    if (!base::is.data.frame(df) || base::nrow(df) == 0) {
        df[[out_col]] <- numeric(0)
        return(df)
    }
    if (!base::all(c(value_col, group_cols) %in% base::colnames(df))) {
        stop(
            "Missing columns needed for grouped z-scaling: ",
            base::paste(
                base::setdiff(c(value_col, group_cols), base::colnames(df)),
                collapse = ", "
            )
        )
    }

    df[[out_col]] <- .hc_as_numeric_safely(df[[value_col]])
    split_idx <- base::split(
        base::seq_len(base::nrow(df)),
        base::do.call(base::paste, c(df[group_cols], sep = "\r"))
    )
    for (idx in split_idx) {
        vals <- .hc_as_numeric_safely(df[[value_col]][idx])
        keep <- base::is.finite(vals)
        if (!base::any(keep)) {
            df[[out_col]][idx] <- NA_real_
            next
        }
        if (base::sum(keep) <= 1 ||
            !base::is.finite(stats::sd(vals[keep])) ||
            stats::sd(vals[keep]) <= 0) {
            z <- base::rep(NA_real_, base::length(vals))
            z[keep] <- 0
            df[[out_col]][idx] <- z
            next
        }
        z <- base::rep(NA_real_, base::length(vals))
        z[keep] <- as.numeric(base::scale(vals[keep]))
        df[[out_col]][idx] <- z
    }
    df
}

#' Fast rank-mean enrichment score (fallback when GSVA is unavailable)
#' @noRd
.hc_rank_mean_scores <- function(expr_mat, gene_sets) {
    gene_sets <- gene_sets[base::lengths(gene_sets) > 0]
    out <- base::matrix(
        NA_real_,
        nrow = base::length(gene_sets),
        ncol = base::ncol(expr_mat),
        dimnames = list(base::names(gene_sets), base::colnames(expr_mat))
    )
    if (base::length(gene_sets) == 0) {
        return(out)
    }

    ranks <- base::apply(
        expr_mat,
        2,
        function(v) {
            base::rank(v, ties.method = "average", na.last = "keep")
        }
    )
    if (base::is.null(base::dim(ranks))) {
        ranks <- base::matrix(
            ranks,
            nrow = base::nrow(expr_mat),
            ncol = 1,
            dimnames = list(base::rownames(expr_mat), base::colnames(expr_mat))
        )
    }

    center <- (base::nrow(expr_mat) + 1) / 2
    denom <- base::max(1, base::nrow(expr_mat) / 2)

    for (i in base::seq_along(gene_sets)) {
        genes <- gene_sets[[i]]
        idx <- base::match(genes, base::rownames(expr_mat))
        idx <- base::unique(idx[!base::is.na(idx)])
        if (base::length(idx) == 0) {
            next
        }
        out[i, ] <- (base::colMeans(
            ranks[idx, , drop = FALSE],
            na.rm = TRUE
        ) - center) / denom
    }
    out
}

#' Plot longitudinal enrichment waves for top terms per module
#'
#' Uses enrichment outputs from [hc_functional_enrichment()] to select top terms
#' per module for one or multiple databases (for example `Kegg`), then computes
#' sample-level term activity scores and visualizes trajectories across
#' donor/timepoint in module-faceted wave plots.
#'
#' Scoring uses GSVA ssGSEA when available (`score_method = "ssgsea"`), with a
#' rank-based fallback if GSVA is unavailable.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with longitudinal settings/module lookup.
#'   Usually `"longitudinal_module_means"`.
#' @param databases Character vector of databases to plot.
#' @param top Number of top terms per module.
#' @param custom_terms Optional custom term filter. Can be a character vector
#'   (applied to all modules) or a named list with module names (e.g. `M1`) as
#'   keys and character vectors of terms as values. If set, matched terms are
#'   plotted instead of automatic top-term selection.
#' @param term_match Matching mode for `custom_terms`: `"exact"`,
#'   `"contains"`, or `"regex"`.
#' @param enrichment_table Which enrichment table to use:
#'   `"selected"` (default), `"all"`, or `"significant"`.
#' @param score_method One of `"ssgsea"` (default), `"zscore"`, or
#'   `"rank_mean"`.
#' @param score_scale Plot-only scaling: `"none"` (default) or `"z"` to
#'   z-standardize scores within each module-term before plotting.
#' @param layer Optional layer selector (index/id/name). If `NULL`, uses
#'   `layer_id` from the longitudinal slot.
#' @param donor_col,time_col Optional donor/time annotation columns. If `NULL`,
#'   values from the longitudinal slot are used.
#' @param time_levels Optional explicit time ordering.
#' @param min_term_genes Minimum number of matched genes per term.
#' @param impute_missing One of `"auto"`, `"linear"`, `"locf"`, `"none"`.
#' @param qvalue_max Optional q-value filter before top-term selection.
#' @param show_donor_lines Logical; add faint donor lines behind term means.
#' @param facet_ncol Number of facet columns.
#' @param free_y Logical; free y-axis per module facet.
#' @param save_pdf Logical; save one PDF per database.
#' @param file_prefix Prefix used for output files.
#' @param save_width,save_height PDF size in inches.
#' @param export_excel Logical; export top-term + trajectory tables to Excel.
#'
#' @return A list with `plots`, `top_terms`, `mean_trajectories`,
#'   `donor_trajectories`, and `score_method_used`.
#' @examples
#' hc <- hc_example_data("clustered")
#' gmt <- system.file("extdata", "toy_celltype_markers.gmt", package = "hcocena")
#' hc <- hc_functional_enrichment(
#'     hc,
#'     gene_sets = character(0),
#'     custom_gmt_files = c(CellTypes = gmt),
#'     universe = "network"
#' )
#' hc <- hc_longitudinal_module_means(hc,
#'     donor_col = "donor",
#'     time_col = "timepoint"
#' )
#' # Database names are title-cased by hc_functional_enrichment().
#' waves <- hc_plot_longitudinal_enrichment_waves(
#'     hc,
#'     databases = "Celltypes",
#'     top = 1,
#'     min_term_genes = 3,
#'     score_method = "rank_mean",
#'     save_pdf = FALSE,
#'     export_excel = FALSE
#' )
#' waves$top_terms
#' @export
hc_plot_longitudinal_enrichment_waves <- function(
    hc,
    slot_name = "longitudinal_module_means",
    databases = "Kegg",
    top = 5,
    custom_terms = NULL,
    term_match = c(
        "exact",
        "contains",
        "regex"
    ),
    enrichment_table = c(
        "selected",
        "all",
        "significant"
    ),
    score_method = c(
        "ssgsea",
        "zscore",
        "rank_mean"
    ),
    score_scale = c("none", "z"),
    layer = NULL,
    donor_col = NULL,
    time_col = NULL,
    time_levels = NULL,
    min_term_genes = 5,
    impute_missing = c(
        "auto",
        "linear",
        "locf",
        "none"
    ),
    qvalue_max = NULL,
    show_donor_lines = TRUE,
    facet_ncol = 4,
    free_y = TRUE,
    save_pdf = TRUE,
    file_prefix = "Longitudinal_Enrichment_Waves",
    save_width = 13,
    save_height = 9,
    export_excel = TRUE
) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment`.")
    }
    enrichment_table <- base::match.arg(enrichment_table)
    score_method <- base::match.arg(score_method)
    score_scale <- base::match.arg(score_scale)
    impute_missing <- base::match.arg(impute_missing)
    term_match <- base::match.arg(term_match)

    if (!base::is.numeric(top) ||
        base::length(top) != 1 ||
        !base::is.finite(top) ||
        top < 1) {
        stop("`top` must be a single numeric value >= 1.")
    }
    top <- base::as.integer(base::round(top))
    min_term_genes <- .hc_as_integer_safely(min_term_genes[[1]])
    if (!base::is.finite(min_term_genes) || min_term_genes < 1) {
        stop("`min_term_genes` must be >= 1.")
    }

    slot_ctx <- .hc_lew_slot_settings(
        hc = hc,
        slot_name = slot_name,
        donor_col = donor_col,
        time_col = time_col
    )
    base_obj <- slot_ctx$base_obj

    layer_data <- .hc_lew_layer_data(
        hc = hc,
        layer = layer,
        obj = slot_ctx$obj,
        base_obj = base_obj,
        donor_col = slot_ctx$donor_col,
        time_col = slot_ctx$time_col,
        time_levels = time_levels
    )
    expr_mat <- layer_data$expr_mat
    anno_df <- layer_data$anno_df
    time_levels <- layer_data$time_levels

    if (identical(impute_missing, "auto")) {
        impute_mode <- base_obj$impute_missing
        if (base::is.null(impute_mode) ||
            !impute_mode %in% c("none", "linear", "locf")) {
            impute_mode <- "none"
        }
    } else {
        impute_mode <- impute_missing
    }

    enr <- .hc_lew_enrichment_inputs(
        hc = hc,
        enrichment_table = enrichment_table,
        module_lookup = slot_ctx$module_lookup,
        databases = databases
    )

    if (!base::is.null(qvalue_max)) {
        qvalue_max <- .hc_first_numeric_value(qvalue_max[[1]])
        if (!base::is.finite(qvalue_max) || qvalue_max <= 0) {
            stop("`qvalue_max` must be NULL or a positive numeric value.")
        }
    }

    refs <- as.list(hc@references@data)
    expr_genes <- base::rownames(expr_mat)
    expr_genes_upper <- base::toupper(expr_genes)

    out_plots <- list()
    out_top <- list()
    out_donor <- list()
    out_mean <- list()
    out_method <- list()

    for (db_nm in enr$db_use) {
        res <- .hc_lew_waves_one_db(
            hc = hc,
            db_nm = db_nm,
            enrich_df = enr$enrich_df,
            refs = refs,
            expr_mat = expr_mat,
            expr_genes = expr_genes,
            expr_genes_upper = expr_genes_upper,
            anno_df = anno_df,
            module_lookup = enr$module_lookup,
            module_levels = enr$module_levels,
            module_col = enr$module_col,
            color_to_module = enr$color_to_module,
            time_levels = time_levels,
            impute_mode = impute_mode,
            settings = list(
                top = top,
                custom_terms = custom_terms,
                term_match = term_match,
                qvalue_max = qvalue_max,
                min_term_genes = min_term_genes,
                score_method = score_method,
                score_scale = score_scale,
                enrichment_table = enrichment_table,
                show_donor_lines = show_donor_lines,
                facet_ncol = facet_ncol,
                free_y = free_y,
                save_pdf = save_pdf,
                file_prefix = file_prefix,
                save_width = save_width,
                save_height = save_height,
                export_excel = export_excel
            )
        )
        if (base::is.null(res)) {
            next
        }
        out_plots[[db_nm]] <- res$plot
        out_top[[db_nm]] <- res$top_terms
        out_donor[[db_nm]] <- res$donor_trajectories
        out_mean[[db_nm]] <- res$mean_trajectories
        out_method[[db_nm]] <- res$score_method_used
    }

    if (base::length(out_plots) == 0) {
        stop("No database produced plottable longitudinal enrichment waves.")
    }

    list(
        plots = out_plots,
        top_terms = out_top,
        donor_trajectories = out_donor,
        mean_trajectories = out_mean,
        score_method_used = out_method
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Resolves the longitudinal satellite slot, its module lookup and the
#' donor/time annotation columns.
#' @noRd
.hc_lew_slot_settings <- function(hc, slot_name, donor_col, time_col) {
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (base::is.null(obj) || !base::is.list(obj)) {
        stop("Slot `", slot_name, "` not found in `hc@satellite`.")
    }
    base_obj <- obj
    if ((base::is.null(base_obj$layer_id) ||
        base::is.null(base_obj$donor_col) ||
        base::is.null(base_obj$time_col)) &&
        !base::is.null(obj$source_slot) &&
        obj$source_slot %in% base::names(sat)) {
        src <- sat[[obj$source_slot]]
        if (base::is.list(src)) {
            base_obj <- src
        }
    }

    module_lookup <- if (!base::is.null(obj$module_lookup)) {
        obj$module_lookup
    } else {
        base_obj$module_lookup
    }
    if (base::is.null(module_lookup)) {
        stop("No `module_lookup` available in slot `", slot_name, "`.")
    }
    module_lookup <- base::as.data.frame(
        module_lookup,
        stringsAsFactors = FALSE
    )
    if (!base::all(
        c("module", "module_color") %in% base::colnames(module_lookup)
    )) {
        stop("`module_lookup` must contain `module` and `module_color`.")
    }
    module_lookup$module <- base::as.character(module_lookup$module)
    module_lookup$module_color <- base::as.character(module_lookup$module_color)

    donor_col <- if (base::is.null(donor_col)) base_obj$donor_col else donor_col
    time_col <- if (base::is.null(time_col)) base_obj$time_col else time_col
    if (base::is.null(donor_col) || base::is.null(time_col)) {
        stop(
            "`donor_col`/`time_col` missing. Provide them or run ",
            "`hc_longitudinal_module_means()` first."
        )
    }

    list(
        obj = obj,
        base_obj = base_obj,
        module_lookup = module_lookup,
        donor_col = donor_col,
        time_col = time_col
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Loads the expression matrix and donor/time annotation of the selected
#' layer and resolves the time ordering.
#' @noRd
.hc_lew_layer_data <- function(
    hc,
    layer,
    obj,
    base_obj,
    donor_col,
    time_col,
    time_levels
) {
    layer_id <- if (base::is.null(layer)) {
        base_obj$layer_id
    } else {
        .hc_resolve_layer_id(hc = hc, layer = layer)
    }
    if (base::is.null(layer_id) ||
        !base::nzchar(base::as.character(layer_id[[1]]))) {
        layer_id <- .hc_resolve_layer_id(hc = hc, layer = NULL)
    }
    layer_id <- base::as.character(layer_id[[1]])

    se <- MultiAssayExperiment::experiments(hc@mae)[[layer_id]]
    expr_mat <- SummarizedExperiment::assay(se, "counts")
    expr_mat <- base::as.matrix(expr_mat)
    if (!base::is.numeric(expr_mat)) {
        expr_mat <- base::matrix(
            data = .hc_as_numeric_safely(expr_mat),
            nrow = base::nrow(expr_mat),
            ncol = base::ncol(expr_mat),
            dimnames = base::dimnames(expr_mat)
        )
    }
    if (base::is.null(base::rownames(expr_mat)) ||
        base::is.null(base::colnames(expr_mat))) {
        stop("Selected layer must have gene row names and sample column names.")
    }

    anno <- base::as.data.frame(
        SummarizedExperiment::colData(se),
        stringsAsFactors = FALSE
    )
    if (base::is.null(base::rownames(anno))) {
        base::rownames(anno) <- base::colnames(expr_mat)
    }
    sample_ids <- base::colnames(expr_mat)
    idx <- base::match(sample_ids, base::rownames(anno))
    if (base::any(base::is.na(idx))) {
        stop("Annotation rows missing for some expression samples.")
    }
    anno <- anno[idx, , drop = FALSE]
    if (!base::all(c(donor_col, time_col) %in% base::colnames(anno))) {
        stop("Missing `donor_col` or `time_col` in selected layer annotation.")
    }

    anno_df <- base::data.frame(
        sample_id = sample_ids,
        donor = base::as.character(anno[[donor_col]]),
        time = base::as.character(anno[[time_col]]),
        stringsAsFactors = FALSE
    )
    keep_samples <- !base::is.na(anno_df$donor) &
        !base::is.na(anno_df$time) &
        anno_df$donor != "" &
        anno_df$time != ""
    anno_df <- anno_df[keep_samples, , drop = FALSE]
    if (base::nrow(anno_df) == 0) {
        stop("No samples with valid donor/time labels.")
    }
    expr_mat <- expr_mat[, anno_df$sample_id, drop = FALSE]

    if (base::is.null(time_levels) || base::length(time_levels) == 0) {
        if (!base::is.null(obj$time_levels)) {
            time_levels <- base::as.character(obj$time_levels)
        } else if (!base::is.null(base_obj$time_levels)) {
            time_levels <- base::as.character(base_obj$time_levels)
        } else if (base::is.factor(anno[[time_col]])) {
            time_levels <- base::levels(anno[[time_col]])
        } else {
            time_levels <- base::sort(base::unique(anno_df$time))
        }
    } else {
        time_levels <- base::as.character(time_levels)
    }

    list(
        expr_mat = expr_mat,
        anno_df = anno_df,
        time_levels = time_levels
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Collects the enrichment summary, harmonizes the module lookup with it and
#' resolves the requested databases.
#' @noRd
.hc_lew_enrichment_inputs <- function(
    hc,
    enrichment_table,
    module_lookup,
    databases
) {
    enrich_df <- .hc_collect_enrichment_summary(
        hc = hc,
        enrichment_table = enrichment_table
    )
    if (base::is.null(enrich_df) || base::nrow(enrich_df) == 0) {
        stop(
            "No enrichment summary found. Run ",
            "`hc_functional_enrichment()` first."
        )
    }
    module_lookup <- .hc_harmonize_module_lookup_with_enrichment(
        module_lookup = module_lookup,
        enrich_df = enrich_df
    )
    module_levels <- module_lookup$module
    module_col <- .hc_module_color_map(
        module_lookup = module_lookup,
        module_levels = module_levels
    )
    color_to_module <- stats::setNames(
        module_lookup$module,
        module_lookup$module_color
    )

    databases <- base::unique(base::trimws(base::as.character(databases)))
    databases <- databases[!base::is.na(databases) & databases != ""]
    available_db <- base::unique(base::as.character(enrich_df$database))
    db_use <- available_db[base::match(
        base::tolower(databases),
        base::tolower(available_db)
    )]
    db_use <- base::unique(db_use[!base::is.na(db_use)])
    if (base::length(db_use) == 0) {
        stop(
            "None of the requested databases are available in enrichment ",
            "outputs."
        )
    }

    list(
        enrich_df = enrich_df,
        module_lookup = module_lookup,
        module_levels = module_levels,
        module_col = module_col,
        color_to_module = color_to_module,
        db_use = db_use
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Runs the full pipeline (term selection, scoring, trajectories, plot and
#' exports) for one database. Returns `NULL` if the database yields nothing
#' plottable.
#' @noRd
.hc_lew_waves_one_db <- function(
    hc,
    db_nm,
    enrich_df,
    refs,
    expr_mat,
    expr_genes,
    expr_genes_upper,
    anno_df,
    module_lookup,
    module_levels,
    module_col,
    color_to_module,
    time_levels,
    impute_mode,
    settings
) {
    top_df <- .hc_lew_waves_top_terms(
        db_nm = db_nm,
        enrich_df = enrich_df,
        color_to_module = color_to_module,
        module_col = module_col,
        qvalue_max = settings$qvalue_max,
        custom_terms = settings$custom_terms,
        term_match = settings$term_match,
        top = settings$top
    )
    if (base::is.null(top_df)) {
        return(NULL)
    }

    gene_sets <- .hc_lew_waves_gene_sets(
        db_nm = db_nm,
        top_df = top_df,
        refs = refs,
        expr_genes = expr_genes,
        expr_genes_upper = expr_genes_upper,
        min_term_genes = settings$min_term_genes
    )
    if (base::is.null(gene_sets)) {
        return(NULL)
    }
    term_gene_sets <- gene_sets$term_gene_sets
    top_df <- top_df[top_df$term %in% base::names(
        term_gene_sets
    ), , drop = FALSE]
    if (base::nrow(top_df) == 0) {
        return(NULL)
    }

    scored <- .hc_lew_waves_score(
        expr_mat = expr_mat,
        term_gene_sets = term_gene_sets,
        score_method = settings$score_method
    )
    method_now <- scored$method_now

    traj <- .hc_lew_waves_trajectories(
        score_mat = scored$score_mat,
        top_df = top_df,
        anno_df = anno_df,
        time_levels = time_levels,
        module_levels = module_levels,
        impute_mode = impute_mode,
        score_scale = settings$score_scale
    )
    if (base::is.null(traj)) {
        return(NULL)
    }
    disp <- .hc_lew_waves_term_display(
        top_annot = traj$top_annot,
        module_levels = module_levels,
        full_df = traj$full_df,
        mean_df = traj$mean_df,
        mean_plot_df = traj$mean_plot_df
    )
    full_df <- disp$full_df
    mean_df <- disp$mean_df
    mean_plot_df <- disp$mean_plot_df

    p <- .hc_lew_waves_plot(
        full_df = full_df,
        mean_plot_df = mean_plot_df,
        term_pal = disp$term_pal,
        module_levels = module_levels,
        module_lookup = module_lookup,
        top_df = top_df,
        db_nm = db_nm,
        method_now = method_now,
        settings = settings
    )

    db_token <- .hc_lew_db_token(db_nm)
    .hc_lew_save_pdf(
        hc = hc,
        plot = p,
        save_pdf = settings$save_pdf,
        file_prefix = settings$file_prefix,
        db_token = db_token,
        save_width = settings$save_width,
        save_height = settings$save_height
    )

    top_export <- .hc_lew_waves_top_export(
        top_annot = traj$top_annot,
        term_n = gene_sets$term_n,
        method_now = method_now,
        score_scale = settings$score_scale,
        enrichment_table = settings$enrichment_table,
        module_levels = module_levels
    )

    .hc_lew_save_excel(
        hc = hc,
        sheets = list(
            top_terms = top_export,
            mean_trajectories = mean_df,
            mean_trajectories_plot = mean_plot_df,
            donor_trajectories = full_df
        ),
        export_excel = settings$export_excel,
        file_prefix = settings$file_prefix,
        db_token = db_token
    )

    mean_df <- base::merge(
        mean_df,
        mean_plot_df,
        by = c(
            "database",
            "module",
            "module_color",
            "term",
            "rank",
            "qvalue",
            "time",
            "term_display"
        ),
        all.x = TRUE,
        sort = FALSE
    )
    mean_df$mean_enrichment_score <- mean_df$score
    mean_df$mean_enrichment_score_plot <- mean_df$score_plot
    mean_df$score_scale <- settings$score_scale

    list(
        plot = p,
        top_terms = top_export,
        donor_trajectories = full_df,
        mean_trajectories = mean_df,
        score_method_used = method_now
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Selects the top (or custom) terms per module for one database and resolves
#' their module colors. Returns `NULL` if no term remains.
#' @noRd
.hc_lew_waves_top_terms <- function(
    db_nm,
    enrich_df,
    color_to_module,
    module_col,
    qvalue_max,
    custom_terms,
    term_match,
    top
) {
    db_tbl <- enrich_df[
        base::tolower(enrich_df$database) == base::tolower(db_nm), ,
        drop = FALSE
    ]
    if (base::nrow(db_tbl) == 0) {
        return(NULL)
    }

    module_from_cluster <- color_to_module[db_tbl$cluster]
    module_from_label <- base::trimws(
        base::as.character(db_tbl$module_label)
    )
    use_label <- !base::is.na(module_from_label) &
        base::nzchar(module_from_label) &
        !base::vapply(
            module_from_label,
            .hc_is_color_token,
            FUN.VALUE = base::logical(1)
        )
    module_id <- module_from_label
    use_cluster <- base::is.na(module_id) | !base::nzchar(module_id)
    module_id[use_cluster] <- base::as.character(
        module_from_cluster[use_cluster]
    )
    db_tbl$module <- base::as.character(module_id)
    db_tbl <- db_tbl[!base::is.na(
        db_tbl$module
    ) & db_tbl$module != "", , drop = FALSE]
    if (base::nrow(db_tbl) == 0) {
        return(NULL)
    }
    db_tbl$module_color_resolved <- base::as.character(db_tbl$cluster)
    fill_mod_col <- base::is.na(db_tbl$module_color_resolved) |
        !base::nzchar(base::trimws(db_tbl$module_color_resolved))
    if (base::any(fill_mod_col)) {
        db_tbl$module_color_resolved[fill_mod_col] <- base::as.character(
            module_col[db_tbl$module[fill_mod_col]]
        )
    }
    db_tbl$module_color_resolved[
        base::is.na(db_tbl$module_color_resolved) |
            !base::nzchar(base::trimws(db_tbl$module_color_resolved))
    ] <- "grey60"

    if (!base::is.null(qvalue_max)) {
        db_tbl <- db_tbl[
            base::is.na(db_tbl$qvalue) | db_tbl$qvalue <= qvalue_max, ,
            drop = FALSE
        ]
        if (base::nrow(db_tbl) == 0) {
            return(NULL)
        }
    }

    db_tbl$rank_num <- .hc_as_numeric_safely(db_tbl$rank)
    db_tbl$q_num <- .hc_as_numeric_safely(db_tbl$qvalue)
    use_custom_terms <- !base::is.null(custom_terms)
    if (use_custom_terms) {
        keep_custom <- .hc_match_custom_enrichment_terms(
            term = db_tbl$term,
            module = db_tbl$module,
            custom_terms = custom_terms,
            match_mode = term_match
        )
        db_tbl <- db_tbl[keep_custom, , drop = FALSE]
        if (base::nrow(db_tbl) == 0) {
            return(NULL)
        }
    }

    top_rows <- base::lapply(base::split(
        db_tbl,
        db_tbl$module
    ), function(x) {
        x <- x[!base::is.na(x$term) & x$term != "", , drop = FALSE]
        if (base::nrow(x) == 0) {
            return(NULL)
        }
        x <- x[!base::duplicated(x$term), , drop = FALSE]
        ord <- base::order(
            ifelse(base::is.na(x$rank_num), Inf, x$rank_num),
            ifelse(base::is.na(x$q_num), Inf, x$q_num),
            x$term
        )
        x <- x[ord, , drop = FALSE]
        if (use_custom_terms) {
            x
        } else {
            x[base::seq_len(base::min(top, base::nrow(x))), , drop = FALSE]
        }
    })
    top_rows <- top_rows[!base::vapply(
        top_rows,
        base::is.null,
        FUN.VALUE = base::logical(1)
    )]
    if (base::length(top_rows) == 0) {
        return(NULL)
    }
    top_df <- base::do.call(base::rbind, top_rows)
    top_df$module <- base::as.character(top_df$module)
    module_col_db <- db_tbl[
        !base::duplicated(db_tbl$module),
        c("module", "module_color_resolved"),
        drop = FALSE
    ]
    module_col_db <- stats::setNames(
        base::as.character(module_col_db$module_color_resolved),
        base::as.character(module_col_db$module)
    )
    top_df$module_color <- module_col_db[top_df$module]
    fill_top_col <- base::is.na(top_df$module_color) | !base::nzchar(
        base::trimws(top_df$module_color)
    )
    if (base::any(fill_top_col)) {
        top_df$module_color[fill_top_col] <- base::as.character(
            module_col[top_df$module[fill_top_col]]
        )
    }
    top_df$module_color[
        base::is.na(top_df$module_color) |
            !base::nzchar(base::trimws(top_df$module_color))
    ] <- "grey60"
    base::rownames(top_df) <- NULL
    top_df
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Builds the expression-matched gene set per selected term (from the
#' reference database, falling back to enrichment gene IDs). Returns `NULL`
#' if no term passes `min_term_genes`.
#' @noRd
.hc_lew_waves_gene_sets <- function(
    db_nm,
    top_df,
    refs,
    expr_genes,
    expr_genes_upper,
    min_term_genes
) {
    ref_names <- base::names(refs)
    term_ids <- base::unique(base::as.character(top_df$term))
    ref_idx <- base::match(base::tolower(db_nm), base::tolower(ref_names))
    ref_db <- if (base::is.na(
        ref_idx
    )) {
        NA_character_
    } else {
        ref_names[[ref_idx]]
    }
    term_genes <- list()
    if (!base::is.na(ref_db)) {
        ref_df <- refs[[ref_db]]
        if (base::is.data.frame(ref_df) &&
            base::all(c("term", "gene") %in% base::colnames(ref_df))) {
            ref_df <- base::as.data.frame(ref_df, stringsAsFactors = FALSE)
            ref_df <- ref_df[ref_df$term %in% term_ids, c(
                "term",
                "gene"
            ), drop = FALSE]
            if (base::nrow(ref_df) > 0) {
                term_genes <- base::split(
                    base::as.character(ref_df$gene),
                    base::as.character(ref_df$term)
                )
            }
        }
    }
    missing_terms <- base::setdiff(term_ids, base::names(term_genes))
    if (base::length(missing_terms) > 0) {
        for (tm in missing_terms) {
            ids <- top_df$geneID[top_df$term == tm]
            ids <- ids[!base::is.na(ids) & ids != ""]
            if (base::length(ids) == 0) next
            g <- base::unlist(
                base::strsplit(
                    base::paste(ids, collapse = "/"),
                    "/",
                    fixed = TRUE
                ),
                use.names = FALSE
            )
            g <- base::trimws(base::as.character(g))
            g <- g[g != ""]
            if (base::length(g) > 0) term_genes[[tm]] <- base::unique(g)
        }
    }

    term_gene_sets <- list()
    term_n <- stats::setNames(base::integer(0), base::character(0))
    for (tm in base::names(term_genes)) {
        gu <- base::toupper(base::as.character(term_genes[[tm]]))
        idx_g <- base::match(gu, expr_genes_upper)
        idx_g <- base::unique(idx_g[!base::is.na(idx_g)])
        if (base::length(idx_g) < min_term_genes) next
        term_gene_sets[[tm]] <- expr_genes[idx_g]
        term_n[[tm]] <- base::length(idx_g)
    }
    if (base::length(term_gene_sets) == 0) {
        return(NULL)
    }
    list(term_gene_sets = term_gene_sets, term_n = term_n)
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Scores the term gene sets per sample with the requested method, falling
#' back to rank-mean scores if GSVA is unavailable.
#' @noRd
.hc_lew_waves_score <- function(expr_mat, term_gene_sets, score_method) {
    method_now <- score_method
    if (identical(score_method, "ssgsea")) {
        score_mat <- .hc_try_gsva_ssgsea(
            expr_mat = expr_mat,
            gene_sets = term_gene_sets,
            alpha = 0.25,
            normalize = TRUE
        )
        if (base::is.null(score_mat)) {
            score_mat <- .hc_rank_mean_scores(
                expr_mat = expr_mat,
                gene_sets = term_gene_sets
            )
            method_now <- "rank_mean"
        }
    } else if (identical(score_method, "zscore")) {
        score_mat <- .hc_try_gsva_zscore(
            expr_mat = expr_mat,
            gene_sets = term_gene_sets
        )
        if (base::is.null(score_mat)) {
            score_mat <- .hc_rank_mean_scores(
                expr_mat = expr_mat,
                gene_sets = term_gene_sets
            )
            method_now <- "rank_mean"
        }
    } else {
        score_mat <- .hc_rank_mean_scores(
            expr_mat = expr_mat,
            gene_sets = term_gene_sets
        )
        method_now <- "rank_mean"
    }
    list(score_mat = score_mat, method_now = method_now)
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Turns the term score matrix into donor-level trajectories (complete
#' donor x time grid, optional imputation and z-scaling) and per-time means.
#' Returns `NULL` if nothing is left to plot.
#' @noRd
.hc_lew_waves_trajectories <- function(
    score_mat,
    top_df,
    anno_df,
    time_levels,
    module_levels,
    impute_mode,
    score_scale
) {
    score_mat <- score_mat[
        base::rownames(score_mat) %in% base::unique(top_df$term), ,
        drop = FALSE
    ]
    if (base::nrow(score_mat) == 0) {
        return(NULL)
    }

    score_long <- base::as.data.frame(
        base::as.table(score_mat),
        stringsAsFactors = FALSE
    )
    base::colnames(score_long) <- c("term", "sample_id", "score")
    score_long <- base::merge(
        score_long,
        anno_df,
        by = "sample_id",
        all.x = TRUE,
        sort = FALSE
    )

    top_annot <- top_df[, c(
        "database",
        "module",
        "module_color",
        "term",
        "rank_num",
        "q_num"
    ), drop = FALSE]
    base::colnames(top_annot) <- c(
        "database",
        "module",
        "module_color",
        "term",
        "rank",
        "qvalue"
    )
    plot_df <- base::merge(
        top_annot,
        score_long,
        by = "term",
        all.x = TRUE,
        sort = FALSE
    )
    if (base::nrow(plot_df) == 0) {
        return(NULL)
    }

    agg <- stats::aggregate(
        score ~ donor + time + database + module + module_color + term +
            rank + qvalue,
        data = plot_df,
        FUN = function(x) base::mean(base::as.numeric(x), na.rm = TRUE)
    )
    agg$score[!base::is.finite(agg$score)] <- NA_real_

    donors <- base::sort(base::unique(anno_df$donor))
    comb <- base::unique(
        agg[, c(
            "database",
            "module",
            "module_color",
            "term",
            "rank",
            "qvalue"
        ), drop = FALSE]
    )
    grid_rows <- base::lapply(base::seq_len(base::nrow(comb)), function(i) {
        g <- base::expand.grid(
            donor = donors,
            time = time_levels,
            KEEP.OUT.ATTRS = FALSE,
            stringsAsFactors = FALSE
        )
        cbind(
            g,
            comb[base::rep(i, base::nrow(g)), , drop = FALSE],
            stringsAsFactors = FALSE
        )
    })
    full_df <- base::do.call(base::rbind, grid_rows)
    full_df <- base::merge(
        full_df,
        agg,
        by = c(
            "donor",
            "time",
            "database",
            "module",
            "module_color",
            "term",
            "rank",
            "qvalue"
        ),
        all.x = TRUE,
        sort = FALSE
    )
    full_df$time <- base::factor(
        base::as.character(full_df$time),
        levels = time_levels,
        ordered = TRUE
    )
    full_df$module <- base::factor(
        base::as.character(full_df$module),
        levels = module_levels
    )
    full_df <- full_df[!base::is.na(full_df$module), , drop = FALSE]
    full_df <- full_df[base::order(
        full_df$module,
        full_df$term,
        full_df$donor,
        full_df$time
    ), , drop = FALSE]
    if (!identical(impute_mode, "none")) {
        split_idx <- base::split(
            base::seq_len(base::nrow(full_df)),
            base::paste(
                full_df$donor,
                full_df$module,
                full_df$term,
                sep = "||"
            )
        )
        for (idv in split_idx) {
            full_df$score[idv] <- .hc_impute_series(
                full_df$score[idv],
                method = impute_mode
            )
        }
    }
    full_df$score_plot <- full_df$score
    if (identical(score_scale, "z")) {
        full_df <- .hc_add_groupwise_zscores(
            df = full_df,
            value_col = "score",
            group_cols = c("module", "term"),
            out_col = "score_plot"
        )
    }

    mean_df <- stats::aggregate(
        score ~ database + module + module_color + term + rank + qvalue +
            time,
        data = full_df,
        FUN = function(x) base::mean(base::as.numeric(x), na.rm = TRUE)
    )
    mean_df$score[!base::is.finite(mean_df$score)] <- NA_real_
    mean_plot_df <- stats::aggregate(
        score_plot ~ database + module + module_color + term + rank +
            qvalue + time,
        data = full_df,
        FUN = function(x) base::mean(base::as.numeric(x), na.rm = TRUE)
    )
    mean_plot_df$score_plot[!base::is.finite(
        mean_plot_df$score_plot
    )] <- NA_real_

    list(
        top_annot = top_annot,
        full_df = full_df,
        mean_df = mean_df,
        mean_plot_df = mean_plot_df
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Wraps a term name for legend display (34 characters per line).
#' @noRd
.hc_lew_waves_wrap_term <- function(x) {
    x <- .hc_clean_enrichment_term_label(x)
    y <- base::strwrap(x, width = 34, simplify = FALSE)
    if (base::length(y) == 0) x else base::paste(y[[1]], collapse = "\n")
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Adds ordered, wrapped `term_display` factors to the trajectory tables and
#' builds the matching term color palette.
#' @noRd
.hc_lew_waves_term_display <- function(
    top_annot,
    module_levels,
    full_df,
    mean_df,
    mean_plot_df
) {
    ord_df <- top_annot
    ord_df$module <- base::factor(
        base::as.character(ord_df$module),
        levels = module_levels
    )
    ord_df <- ord_df[base::order(
        ord_df$module,
        ord_df$rank,
        ord_df$term
    ), , drop = FALSE]
    term_levels <- base::unique(base::as.character(ord_df$term))
    term_labels <- base::make.unique(
        base::vapply(
            term_levels,
            .hc_lew_waves_wrap_term,
            FUN.VALUE = base::character(1)
        ),
        sep = " "
    )
    term_map <- stats::setNames(term_labels, term_levels)
    full_df$term_display <- base::factor(
        term_map[base::as.character(full_df$term)],
        levels = term_labels
    )
    mean_df$term_display <- base::factor(
        term_map[base::as.character(mean_df$term)],
        levels = term_labels
    )
    mean_plot_df$term_display <- base::factor(
        term_map[base::as.character(mean_plot_df$term)],
        levels = term_labels
    )
    term_pal <- .hc_distinct_palette(base::length(term_labels))
    base::names(term_pal) <- term_labels

    list(
        full_df = full_df,
        mean_df = mean_df,
        mean_plot_df = mean_plot_df,
        term_pal = term_pal
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Builds the module-faceted wave plot for one database. Only the plotted
#' tables and small lookups live in this frame, so the returned plot does
#' not keep the expression data alive.
#' @noRd
.hc_lew_waves_plot <- function(
    full_df,
    mean_plot_df,
    term_pal,
    module_levels,
    module_lookup,
    top_df,
    db_nm,
    method_now,
    settings
) {
    module_levels_db <- .hc_order_module_levels(
        base::c(
            module_levels[module_levels %in% base::unique(
                base::as.character(full_df$module)
            )],
            base::unique(base::as.character(full_df$module))
        )
    )
    module_cols_db <- .hc_module_color_map(
        module_lookup = rbind(
            module_lookup[, c("module", "module_color"), drop = FALSE],
            top_df[, c("module", "module_color"), drop = FALSE]
        ),
        module_levels = module_levels_db
    )

    method_label <- if (identical(method_now, "ssgsea")) {
        "ssGSEA"
    } else {
        "rank score"
    }
    plot_title <- if (base::is.null(settings$custom_terms)) {
        base::paste0(
            db_nm,
            " top ",
            settings$top,
            " terms per module (",
            method_label,
            ")"
        )
    } else {
        base::paste0(
            db_nm,
            " selected terms per module (",
            method_label,
            ")"
        )
    }
    y_label <- if (identical(settings$score_scale, "z")) {
        "Enrichment score (z-scaled)"
    } else if (identical(method_now, "ssgsea")) {
        "ssGSEA score"
    } else if (identical(method_now, "zscore")) {
        "GSVA z-score"
    } else {
        "Rank enrichment score"
    }

    p <- ggplot2::ggplot()
    if (isTRUE(settings$show_donor_lines)) {
        p <- p + ggplot2::geom_line(
            data = full_df,
            mapping = ggplot2::aes(
                x = time,
                y = score_plot,
                group = interaction(donor, term_display),
                color = term_display
            ),
            alpha = 0.06,
            linewidth = 0.22,
            show.legend = FALSE,
            na.rm = TRUE
        )
    }
    p <- p +
        ggplot2::geom_line(
            data = mean_plot_df,
            mapping = ggplot2::aes(
                x = time,
                y = score_plot,
                group = term_display,
                color = term_display
            ),
            linewidth = 1.15,
            na.rm = TRUE
        ) +
        ggplot2::geom_point(
            data = mean_plot_df,
            mapping = ggplot2::aes(
                x = time,
                y = score_plot,
                group = term_display,
                color = term_display
            ),
            size = 1.7,
            na.rm = TRUE
        ) +
        .hc_module_facet_wrap(
            module_levels = module_levels_db,
            mod_col = module_cols_db,
            ncol = settings$facet_ncol,
            scales = if (isTRUE(settings$free_y)) "free_y" else "fixed",
            facets = ~module
        ) +
        ggplot2::scale_color_manual(values = term_pal, drop = FALSE) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            legend.position = "right"
        ) +
        ggplot2::guides(
            color = ggplot2::guide_legend(
                title = "Enriched term",
                override.aes = list(alpha = 1, linewidth = 1.1, size = 2.3)
            )
        ) +
        ggplot2::labs(
            title = plot_title,
            x = "Timepoint",
            y = y_label
        )
    .hc_colorize_module_strips(
        p = p,
        module_levels = module_levels_db,
        mod_col = module_cols_db
    )
}

#' Helper of hc_plot_longitudinal_enrichment_waves()
#'
#' Builds the exported top-term table for one database.
#' @noRd
.hc_lew_waves_top_export <- function(
    top_annot,
    term_n,
    method_now,
    score_scale,
    enrichment_table,
    module_levels
) {
    top_export <- top_annot
    top_export$n_genes_used <- as.integer(
        term_n[base::as.character(top_export$term)]
    )
    top_export$score_method <- method_now
    top_export$score_scale <- score_scale
    top_export$enrichment_table <- enrichment_table
    top_export <- top_export[
        base::order(
            base::match(
                base::as.character(top_export$module),
                module_levels
            ),
            top_export$rank,
            top_export$term
        ), ,
        drop = FALSE
    ]
    base::rownames(top_export) <- NULL
    top_export
}

#' Helper of hc_plot_longitudinal_enrichment_waves() and
#' hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Turns a database name into a file-name token.
#' @noRd
.hc_lew_db_token <- function(db_nm) {
    db_token <- gsub("[^A-Za-z0-9]+", "_", db_nm)
    db_token <- gsub("^_+|_+$", "", db_token)
    if (!base::nzchar(db_token)) {
        db_token <- "DB"
    }
    db_token
}

#' Helper of hc_plot_longitudinal_enrichment_waves() and
#' hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Saves one wave plot as PDF (and PNG) if requested.
#' @noRd
.hc_lew_save_pdf <- function(
    hc,
    plot,
    save_pdf,
    file_prefix,
    db_token,
    save_width,
    save_height
) {
    if (isTRUE(save_pdf)) {
        out_dir <- .hc_resolve_output_dir(hc)
        .hc_ggsave_pdf_png(
            filename = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_", db_token, ".pdf")
            ),
            plot = plot,
            width = save_width,
            height = save_height,
            units = "in",
            device = grDevices::cairo_pdf
        )
    }
    invisible(NULL)
}

#' Helper of hc_plot_longitudinal_enrichment_waves() and
#' hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Writes the per-database tables to Excel if requested and `openxlsx` is
#' available.
#' @noRd
.hc_lew_save_excel <- function(
    hc,
    sheets,
    export_excel,
    file_prefix,
    db_token
) {
    if (isTRUE(export_excel) &&
        requireNamespace("openxlsx", quietly = TRUE)) {
        out_dir <- .hc_resolve_output_dir(hc)
        .hc_write_xlsx_atomic(
            x = sheets,
            file = base::file.path(
                out_dir,
                base::paste0(file_prefix, "_", db_token, ".xlsx")
            ),
            overwrite = TRUE
        )
    }
    invisible(NULL)
}

#' Plot longitudinal enrichment waves by meta-cluster
#'
#' Creates one plot per enrichment database. For each module, the top `x` terms
#' are placed into dedicated side-by-side panels (`Top 1`, `Top 2`, ...), and
#' meta-cluster trajectories are drawn as longitudinal waves.
#'
#' @param hc A `HCoCenaExperiment`.
#' @param slot_name Satellite slot with `meta_cluster` results. Default:
#'   `"longitudinal_endotypes"`. Use a concrete slot name, a shared prefix
#'   such as `"longitudinal_endotypes"` to process matching suffixed slots, or
#'   `"all"` to run over every compatible step 2 slot in `hc@satellite`.
#' @param databases Character vector of databases to visualize (e.g. `"Kegg"`).
#' @param top Integer number of top terms per module.
#' @param custom_terms Optional custom term filter (character vector or named
#'   module list). If set, matched terms are used instead of automatic top-term
#'   selection.
#' @param term_match Matching mode for `custom_terms`: `"exact"`,
#'   `"contains"`, or `"regex"`.
#' @param enrichment_table Source enrichment table: `"all"` (default),
#'   `"selected"`, or `"significant"`.
#' @param score_method `"ssgsea"` (default), `"zscore"`, or `"rank_mean"`.
#' @param score_scale Plot-only scaling: `"none"` (default) or `"z"` to
#'   z-standardize scores within each module-term before plotting.
#' @param layer Optional layer selector forwarded to
#'   [hc_plot_longitudinal_enrichment_waves()].
#' @param donor_col,time_col,time_levels Optional overrides forwarded to
#'   [hc_plot_longitudinal_enrichment_waves()].
#' @param min_term_genes Minimum matched genes per term.
#' @param impute_missing Missing-value handling.
#' @param qvalue_max Optional q-value cutoff before top-term selection.
#' @param show_donor_lines Logical; include faint donor trajectories.
#' @param donor_alpha,donor_linewidth Styling for donor lines.
#' @param mean_linewidth,mean_point_size Styling for meta-cluster means.
#' @param show_ci Logical; if `TRUE`, draw subtle confidence ribbons around
#'   meta-cluster mean trajectories.
#' @param ci_level Confidence level in `(0,1)` for ribbons (default `0.95`).
#' @param ci_alpha Ribbon alpha for confidence bands.
#' @param free_y Logical; use free y scales per module row.
#' @param save_pdf Logical; save one PDF per selected database.
#' @param file_prefix Prefix for saved files.
#' @param save_width,save_height PDF size.
#' @param export_excel Logical; export tables per database.
#'
#' @return A list with `plots`, `top_terms`, `donor_trajectories`,
#'   `mean_trajectories`, and `score_method_used`. When multiple slots are
#'   processed, these top-level components are flattened with slot-prefixed
#'   names for convenient iteration, and nested per-slot outputs are also
#'   returned in `results_by_slot`, together with `slot_info`.
#' @examples
#' hc <- hc_example_data("clustered")
#' gmt <- system.file("extdata", "toy_celltype_markers.gmt", package = "hcocena")
#' hc <- hc_functional_enrichment(
#'     hc,
#'     gene_sets = character(0),
#'     custom_gmt_files = c(CellTypes = gmt),
#'     universe = "network"
#' )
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
#' waves <- hc_plot_longitudinal_enrichment_meta_waves(
#'     hc,
#'     databases = "Celltypes",
#'     top = 1,
#'     min_term_genes = 3,
#'     score_method = "rank_mean",
#'     save_pdf = FALSE,
#'     export_excel = FALSE
#' )
#' @export
hc_plot_longitudinal_enrichment_meta_waves <- function(
    hc,
    slot_name = "longitudinal_endotypes",
    databases = "Kegg",
    top = 3,
    custom_terms = NULL,
    term_match = c(
        "exact",
        "contains",
        "regex"
    ),
    enrichment_table = c(
        "all",
        "selected",
        "significant"
    ),
    score_method = c(
        "ssgsea",
        "zscore",
        "rank_mean"
    ),
    score_scale = c(
        "none",
        "z"
    ),
    layer = NULL,
    donor_col = NULL,
    time_col = NULL,
    time_levels = NULL,
    min_term_genes = 5,
    impute_missing = c(
        "auto",
        "linear",
        "locf",
        "none"
    ),
    qvalue_max = NULL,
    show_donor_lines = TRUE,
    donor_alpha = 0.04,
    donor_linewidth = 0.18,
    mean_linewidth = 2.0,
    mean_point_size = 1.8,
    show_ci = FALSE,
    ci_level = 0.95,
    ci_alpha = 0.12,
    free_y = TRUE,
    save_pdf = TRUE,
    file_prefix = "Longitudinal_Enrichment_MetaWaves",
    save_width = 12,
    save_height = 12,
    export_excel = TRUE
) {
    hc <- .hc_longitudinal_unwrap_hc(hc)
    enrichment_table <- base::match.arg(enrichment_table)
    score_method <- base::match.arg(score_method)
    score_scale <- base::match.arg(score_scale)
    impute_missing <- base::match.arg(impute_missing)
    term_match <- base::match.arg(term_match)
    free_y <- TRUE
    ci_level <- .hc_first_numeric_value(ci_level[[1]])
    ci_alpha <- .hc_first_numeric_value(ci_alpha[[1]])
    if (!base::is.finite(ci_level) || ci_level <= 0 || ci_level >= 1) {
        stop("`ci_level` must be a numeric value in (0, 1).")
    }
    if (!base::is.finite(ci_alpha) || ci_alpha < 0 || ci_alpha > 1) {
        stop("`ci_alpha` must be a numeric value between 0 and 1.")
    }

    target_slots <- .hc_longitudinal_step3_target_slots(
        hc = hc,
        slot_name = slot_name
    )
    requested_slot_family <- .hc_longitudinal_requested_slot_family(slot_name)
    if (base::length(target_slots) > 1) {
        return(.hc_lew_meta_multi_slot(
            hc = hc,
            target_slots = target_slots,
            slot_name = slot_name,
            databases = databases,
            top = top,
            custom_terms = custom_terms,
            term_match = term_match,
            enrichment_table = enrichment_table,
            score_method = score_method,
            score_scale = score_scale,
            layer = layer,
            donor_col = donor_col,
            time_col = time_col,
            time_levels = time_levels,
            min_term_genes = min_term_genes,
            impute_missing = impute_missing,
            qvalue_max = qvalue_max,
            show_donor_lines = show_donor_lines,
            donor_alpha = donor_alpha,
            donor_linewidth = donor_linewidth,
            mean_linewidth = mean_linewidth,
            mean_point_size = mean_point_size,
            show_ci = show_ci,
            ci_level = ci_level,
            ci_alpha = ci_alpha,
            free_y = free_y,
            save_pdf = save_pdf,
            file_prefix = file_prefix,
            save_width = save_width,
            save_height = save_height,
            export_excel = export_excel
        ))
    }

    if (base::length(target_slots) == 1 && isTRUE(requested_slot_family)) {
        slot_ctx <- .hc_longitudinal_step2_slot_context(
            hc = hc,
            slot_name = target_slots[[1]],
            requested_slot_name = slot_name
        )
        slot_name <- target_slots[[1]]
        if (!base::is.null(slot_ctx$file_suffix) &&
            base::nzchar(slot_ctx$file_suffix) &&
            !base::grepl(
                base::paste0("_", slot_ctx$file_suffix, "$"),
                file_prefix
            )) {
            file_prefix <- base::paste0(file_prefix, "_", slot_ctx$file_suffix)
        }
    }

    sq_size <- .hc_max_finite(base::c(save_width[[1]], save_height[[1]]))
    if (!base::is.finite(sq_size) || sq_size <= 0) {
        sq_size <- 12
    }
    save_width <- sq_size
    save_height <- sq_size

    meta_tbl <- .hc_lew_meta_table(hc = hc, slot_name = slot_name)

    # Reuse base enrichment scorer (term selection + ssGSEA/rank scoring).
    base_out <- hc_plot_longitudinal_enrichment_waves(
        hc = hc,
        slot_name = slot_name,
        databases = databases,
        top = top,
        custom_terms = custom_terms,
        term_match = term_match,
        enrichment_table = enrichment_table,
        score_method = score_method,
        score_scale = "none",
        layer = layer,
        donor_col = donor_col,
        time_col = time_col,
        time_levels = time_levels,
        min_term_genes = min_term_genes,
        impute_missing = impute_missing,
        qvalue_max = qvalue_max,
        show_donor_lines = FALSE,
        facet_ncol = 4,
        free_y = free_y,
        save_pdf = FALSE,
        file_prefix = file_prefix,
        save_width = save_width,
        save_height = save_height,
        export_excel = FALSE
    )

    settings <- list(
        top = top,
        custom_terms = custom_terms,
        enrichment_table = enrichment_table,
        score_scale = score_scale,
        time_levels = time_levels,
        show_donor_lines = show_donor_lines,
        donor_alpha = donor_alpha,
        donor_linewidth = donor_linewidth,
        mean_linewidth = mean_linewidth,
        mean_point_size = mean_point_size,
        show_ci = show_ci,
        ci_level = ci_level,
        ci_alpha = ci_alpha,
        free_y = free_y,
        save_pdf = save_pdf,
        file_prefix = file_prefix,
        save_width = save_width,
        save_height = save_height,
        export_excel = export_excel
    )

    out_plots <- list()
    out_top <- list()
    out_donor <- list()
    out_mean <- list()
    out_method <- list()

    for (db_nm in base::names(base_out$donor_trajectories)) {
        res <- .hc_lew_meta_one_db(
            hc = hc,
            db_nm = db_nm,
            donor_traj = base_out$donor_trajectories[[db_nm]],
            top_terms = base_out$top_terms[[db_nm]],
            method_used = base_out$score_method_used[[db_nm]],
            meta_tbl = meta_tbl,
            settings = settings
        )
        if (base::is.null(res)) {
            next
        }
        out_plots[[db_nm]] <- res$plot
        out_top[[db_nm]] <- res$top_terms
        out_donor[[db_nm]] <- res$donor_trajectories
        out_mean[[db_nm]] <- res$mean_trajectories
        out_method[[db_nm]] <- res$score_method_used
    }

    if (base::length(out_plots) == 0) {
        stop(
            "No database produced plottable longitudinal enrichment ",
            "meta-wave plots."
        )
    }

    list(
        plots = out_plots,
        top_terms = out_top,
        donor_trajectories = out_donor,
        mean_trajectories = out_mean,
        score_method_used = out_method
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Runs hc_plot_longitudinal_enrichment_meta_waves() once per target slot and
#' combines the per-slot results (flattened components, `results_by_slot`,
#' `slot_info`).
#' @noRd
.hc_lew_meta_multi_slot <- function(
    hc,
    target_slots,
    slot_name,
    databases,
    top,
    custom_terms,
    term_match,
    enrichment_table,
    score_method,
    score_scale,
    layer,
    donor_col,
    time_col,
    time_levels,
    min_term_genes,
    impute_missing,
    qvalue_max,
    show_donor_lines,
    donor_alpha,
    donor_linewidth,
    mean_linewidth,
    mean_point_size,
    show_ci,
    ci_level,
    ci_alpha,
    free_y,
    save_pdf,
    file_prefix,
    save_width,
    save_height,
    export_excel
) {
    slot_results <- list()
    slot_info <- base::vector("list", base::length(target_slots))

    for (i in base::seq_along(target_slots)) {
        slot_i <- target_slots[[i]]
        slot_ctx <- .hc_longitudinal_step2_slot_context(
            hc = hc,
            slot_name = slot_i,
            requested_slot_name = slot_name
        )
        output_name <- slot_ctx$output_name
        if (!base::nzchar(output_name) ||
            output_name %in% base::names(slot_results)) {
            output_name <- slot_i
        }

        res_i <- hc_plot_longitudinal_enrichment_meta_waves(
            hc = hc,
            slot_name = slot_i,
            databases = databases,
            top = top,
            custom_terms = custom_terms,
            term_match = term_match,
            enrichment_table = enrichment_table,
            score_method = score_method,
            score_scale = score_scale,
            layer = layer,
            donor_col = donor_col,
            time_col = time_col,
            time_levels = time_levels,
            min_term_genes = min_term_genes,
            impute_missing = impute_missing,
            qvalue_max = qvalue_max,
            show_donor_lines = show_donor_lines,
            donor_alpha = donor_alpha,
            donor_linewidth = donor_linewidth,
            mean_linewidth = mean_linewidth,
            mean_point_size = mean_point_size,
            show_ci = show_ci,
            ci_level = ci_level,
            ci_alpha = ci_alpha,
            free_y = free_y,
            save_pdf = save_pdf,
            file_prefix = base::paste0(
                file_prefix,
                "_",
                slot_ctx$file_suffix
            ),
            save_width = save_width,
            save_height = save_height,
            export_excel = export_excel
        )

        slot_results[[output_name]] <- res_i
        slot_info[[i]] <- base::data.frame(
            output_name = output_name,
            slot_name = slot_i,
            layer_id = slot_ctx$layer_id,
            layer_name = slot_ctx$layer_name,
            source_slot = slot_ctx$source_slot,
            stringsAsFactors = FALSE
        )
    }

    list(
        plots = .hc_lew_flatten_component(slot_results, "plots"),
        top_terms = .hc_lew_flatten_component(slot_results, "top_terms"),
        donor_trajectories = .hc_lew_flatten_component(
            slot_results,
            "donor_trajectories"
        ),
        mean_trajectories = .hc_lew_flatten_component(
            slot_results,
            "mean_trajectories"
        ),
        score_method_used = .hc_lew_flatten_component(
            slot_results,
            "score_method_used"
        ),
        results_by_slot = slot_results,
        slot_info = base::do.call(base::rbind, slot_info)
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Flattens one result component across slots, prefixing names with the slot
#' output name.
#' @noRd
.hc_lew_flatten_component <- function(results, field) {
    out <- list()
    for (nm in base::names(results)) {
        comp <- results[[nm]][[field]]
        if (base::is.null(comp)) {
            next
        }
        comp_names <- base::names(comp)
        if (base::is.null(comp_names) ||
            base::any(!base::nzchar(comp_names))) {
            comp_names <- base::paste0(
                field,
                "_",
                base::seq_along(comp)
            )
        }
        base::names(comp) <- base::paste0(nm, "__", comp_names)
        out <- base::c(out, comp)
    }
    out
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Reads and validates the donor-to-meta-cluster table of a slot.
#' @noRd
.hc_lew_meta_table <- function(hc, slot_name) {
    sat <- as.list(hc@satellite)
    obj <- sat[[slot_name]]
    if (base::is.null(obj) ||
        !base::is.list(obj) ||
        base::is.null(obj$meta_cluster)) {
        stop(
            "Slot `",
            slot_name,
            "` must contain `meta_cluster`. Run ",
            "`hc_longitudinal_step2_meta_clustering()` first."
        )
    }
    meta_tbl <- base::as.data.frame(obj$meta_cluster, stringsAsFactors = FALSE)
    if (!base::all(c("donor", "meta_cluster") %in% base::colnames(meta_tbl))) {
        stop(
            "`meta_cluster` table must contain columns `donor` and ",
            "`meta_cluster`."
        )
    }
    meta_tbl$donor <- base::as.character(meta_tbl$donor)
    meta_tbl$meta_cluster <- base::as.character(meta_tbl$meta_cluster)
    meta_tbl <- meta_tbl[
        !base::is.na(meta_tbl$donor) & !base::is.na(meta_tbl$meta_cluster), ,
        drop = FALSE
    ]
    if (base::nrow(meta_tbl) == 0) {
        stop("No valid donor/meta-cluster assignments found.")
    }
    meta_tbl
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Wraps a term name for panel labels (26 characters per line).
#' @noRd
.hc_lew_meta_wrap_term <- function(x) {
    x <- .hc_clean_enrichment_term_label(x)
    y <- base::strwrap(base::as.character(x), width = 26, simplify = FALSE)
    if (base::length(y) == 0) {
        base::as.character(x)
    } else {
        base::paste(y[[1]], collapse = "\n")
    }
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Builds module/term pair keys.
#' @noRd
.hc_lew_pair_key <- function(module, term) {
    base::paste(
        base::as.character(module),
        base::as.character(term),
        sep = "\r"
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Looks up display labels for module/term pairs, falling back to a safe
#' wrapped term label.
#' @noRd
.hc_lew_safe_term_display <- function(module, term, term_map) {
    keys <- .hc_lew_pair_key(module, term)
    out <- term_map[keys]
    fill_idx <- base::is.na(out) | !base::nzchar(base::trimws(out))
    if (base::any(fill_idx)) {
        out[fill_idx] <- .hc_safe_longitudinal_term_label(
            term[fill_idx],
            wrap_term = .hc_lew_meta_wrap_term
        )
    }
    out
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Flags non-empty, non-`"NA"` panel fields.
#' @noRd
.hc_lew_is_valid_panel_field <- function(x) {
    x <- base::as.character(x)
    !base::is.na(x) & base::nzchar(base::trimws(x)) & x != "NA"
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Runs the meta-cluster pipeline (term ranks, panels, means, plot and
#' exports) for one database. Returns `NULL` if the database yields nothing
#' plottable.
#' @noRd
.hc_lew_meta_one_db <- function(
    hc,
    db_nm,
    donor_traj,
    top_terms,
    method_used,
    meta_tbl,
    settings
) {
    terms <- .hc_lew_meta_donor_terms(
        donor_traj = donor_traj,
        top_terms = top_terms,
        meta_tbl = meta_tbl,
        custom_terms = settings$custom_terms,
        top = settings$top
    )
    if (base::is.null(terms)) {
        return(NULL)
    }
    rank_lookup <- terms$rank_lookup

    layout <- .hc_lew_meta_term_layout(
        donor_df = terms$donor_df,
        rank_lookup = rank_lookup,
        time_levels = settings$time_levels,
        score_scale = settings$score_scale
    )
    module_levels <- layout$module_levels

    means <- .hc_lew_meta_means(
        donor_df = layout$donor_df,
        db_nm = db_nm,
        term_map = layout$term_map,
        rank_label_map = layout$rank_label_map,
        ci_level = settings$ci_level
    )

    panel_lookup <- .hc_lew_meta_panel_lookup(
        ord_df = layout$ord_df,
        term_map = layout$term_map,
        donor_df = layout$donor_df,
        mean_df = means$mean_df,
        mean_plot_df = means$mean_plot_df
    )
    if (base::is.null(panel_lookup)) {
        return(NULL)
    }

    panels <- .hc_lew_meta_apply_panels(
        panel_lookup = panel_lookup,
        donor_df = layout$donor_df,
        mean_df = means$mean_df,
        mean_plot_df = means$mean_plot_df
    )
    if (base::is.null(panels)) {
        return(NULL)
    }
    mean_plot_df <- panels$mean_plot_df

    limits <- .hc_lew_meta_panel_limits(
        panel_lookup = panel_lookup,
        panel_levels = panels$panel_levels,
        donor_df = panels$donor_df,
        mean_df = panels$mean_df,
        mean_plot_df = mean_plot_df,
        score_scale = settings$score_scale,
        show_ci = settings$show_ci
    )
    donor_df <- limits$donor_df
    mean_df <- limits$mean_df

    p <- .hc_lew_meta_plot(
        ribbon_df = limits$ribbon_df,
        donor_df = donor_df,
        mean_plot_df = mean_plot_df,
        meta_pal = layout$meta_pal,
        panel_levels = panels$panel_levels,
        panel_col = limits$panel_col,
        facet_ncol = limits$facet_ncol,
        db_nm = db_nm,
        settings = settings
    )

    db_token <- .hc_lew_db_token(db_nm)
    .hc_lew_save_pdf(
        hc = hc,
        plot = p,
        save_pdf = settings$save_pdf,
        file_prefix = settings$file_prefix,
        db_token = db_token,
        save_width = settings$save_width,
        save_height = settings$save_height
    )

    top_export <- .hc_lew_meta_top_export(
        rank_lookup = rank_lookup,
        method_used = method_used,
        score_scale = settings$score_scale,
        enrichment_table = settings$enrichment_table,
        module_levels = module_levels
    )

    .hc_lew_save_excel(
        hc = hc,
        sheets = list(
            top_terms = top_export,
            meta_mean = mean_df,
            meta_mean_plot = mean_plot_df,
            donor_traj = donor_df
        ),
        export_excel = settings$export_excel,
        file_prefix = settings$file_prefix,
        db_token = db_token
    )

    mean_df <- base::merge(
        mean_df,
        mean_plot_df,
        by = c(
            "module",
            "module_color",
            "term",
            "term_rank",
            "term_rank_label",
            "term_label",
            "time",
            "meta_cluster",
            "term_display",
            "panel_label"
        ),
        all.x = TRUE,
        sort = FALSE
    )
    mean_df$mean_enrichment_score_plot <- mean_df$score_plot
    mean_df$score_scale <- settings$score_scale

    list(
        plot = p,
        top_terms = top_export,
        donor_trajectories = donor_df,
        mean_trajectories = mean_df,
        score_method_used = method_used
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Attaches meta-cluster assignments and contiguous per-module term ranks to
#' the donor trajectories of one database. Returns `NULL` if nothing remains.
#' @noRd
.hc_lew_meta_donor_terms <- function(
    donor_traj,
    top_terms,
    meta_tbl,
    custom_terms,
    top
) {
    donor_df <- base::as.data.frame(
        donor_traj,
        stringsAsFactors = FALSE
    )
    top_df <- base::as.data.frame(
        top_terms,
        stringsAsFactors = FALSE
    )
    if (base::nrow(donor_df) == 0 || base::nrow(top_df) == 0) {
        return(NULL)
    }

    donor_df$donor <- base::as.character(donor_df$donor)
    donor_df$module <- base::as.character(donor_df$module)
    donor_df$term <- base::as.character(donor_df$term)
    donor_df <- base::merge(
        donor_df,
        meta_tbl[, c("donor", "meta_cluster"), drop = FALSE],
        by = "donor",
        all.x = TRUE,
        sort = FALSE
    )
    donor_df <- donor_df[!base::is.na(
        donor_df$meta_cluster
    ), , drop = FALSE]
    if (base::nrow(donor_df) == 0) {
        return(NULL)
    }

    valid_terms <- if ("score" %in% base::colnames(donor_df)) {
        keep_terms <- stats::aggregate(
            score ~ module + term,
            data = donor_df,
            FUN = function(x) {
                base::any(base::is.finite(base::as.numeric(x)))
            }
        )
        keep_terms <- keep_terms[
            base::isTRUE(keep_terms$score) | keep_terms$score %in% TRUE,
            c("module", "term"),
            drop = FALSE
        ]
        keep_terms
    } else {
        base::unique(donor_df[, c("module", "term"), drop = FALSE])
    }

    rank_lookup <- .hc_longitudinal_rank_lookup(
        top_df = top_df,
        wrap_term = .hc_lew_meta_wrap_term,
        valid_terms = valid_terms
    )
    if (base::is.null(custom_terms)) {
        rank_lookup <- rank_lookup[
            rank_lookup$term_rank <= as.integer(top), ,
            drop = FALSE
        ]
    }
    if (base::nrow(rank_lookup) == 0) {
        return(NULL)
    }

    drop_cols <- base::intersect(
        c(
            "term_rank",
            "term_rank_label",
            "term_label",
            "term_display",
            "panel_label"
        ),
        base::colnames(donor_df)
    )
    if (base::length(drop_cols) > 0) {
        donor_df <- donor_df[, base::setdiff(
            base::colnames(donor_df),
            drop_cols
        ), drop = FALSE]
    }
    donor_df <- base::merge(
        donor_df,
        rank_lookup[, c(
            "module",
            "term",
            "term_rank",
            "term_rank_label",
            "term_label"
        ), drop = FALSE],
        by = c("module", "term"),
        all.x = TRUE,
        sort = FALSE
    )
    donor_df <- donor_df[!base::is.na(donor_df$term_rank), , drop = FALSE]
    if (base::nrow(donor_df) == 0) {
        return(NULL)
    }

    # Keep one canonical module color column even if upstream tables
    # changed.
    module_col_src <- rank_lookup[
        !base::duplicated(base::as.character(rank_lookup$module)),
        c("module", "module_color"),
        drop = FALSE
    ]
    module_col_lookup <- stats::setNames(
        base::as.character(module_col_src$module_color),
        base::as.character(module_col_src$module)
    )
    if ("module_color" %in% base::colnames(donor_df)) {
        donor_df$module_color <- base::as.character(donor_df$module_color)
    } else {
        donor_df$module_color <- module_col_lookup[base::as.character(
            donor_df$module
        )]
    }
    fill_idx <- base::is.na(
        donor_df$module_color
    ) | donor_df$module_color == ""
    if (base::any(fill_idx)) {
        donor_df$module_color[fill_idx] <- module_col_lookup[
            base::as.character(donor_df$module[fill_idx])
        ]
    }
    donor_df$module_color[
        base::is.na(donor_df$module_color) | donor_df$module_color == ""
    ] <- "grey60"

    list(donor_df = donor_df, rank_lookup = rank_lookup)
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Orders modules/terms, adds term display and panel labels plus time,
#' module and meta-cluster factors (and optional z-scaling) to the donor
#' trajectories, and builds the meta-cluster palette.
#' @noRd
.hc_lew_meta_term_layout <- function(
    donor_df,
    rank_lookup,
    time_levels,
    score_scale
) {
    # Ordering
    module_levels <- .hc_order_module_levels(rank_lookup$module)

    ord_df <- rank_lookup
    ord_df$module <- base::factor(
        base::as.character(ord_df$module),
        levels = module_levels
    )
    ord_df <- ord_df[base::order(
        ord_df$module,
        ord_df$term_rank,
        ord_df$term
    ), , drop = FALSE]
    ord_keys <- .hc_lew_pair_key(ord_df$module, ord_df$term)
    term_labels <- base::make.unique(
        base::as.character(ord_df$term_label),
        sep = " "
    )
    term_map <- stats::setNames(term_labels, ord_keys)
    rank_label_map <- stats::setNames(
        base::as.character(ord_df$term_rank_label),
        ord_keys
    )

    donor_keys <- .hc_lew_pair_key(donor_df$module, donor_df$term)
    donor_df$term_display <- .hc_lew_safe_term_display(
        donor_df$module,
        donor_df$term,
        term_map = term_map
    )
    donor_df$term_display <- base::factor(
        base::as.character(donor_df$term_display),
        levels = base::unique(term_labels)
    )
    donor_df$term_rank_label <- rank_label_map[donor_keys]
    donor_df$panel_label <- .hc_longitudinal_panel_label(
        module = donor_df$module,
        rank_label = donor_df$term_rank_label,
        term_display = donor_df$term_display
    )

    if (base::is.factor(donor_df$time)) {
        t_levels <- base::levels(donor_df$time)
    } else if (!base::is.null(time_levels) &&
        base::length(time_levels) > 0) {
        t_levels <- base::as.character(time_levels)
    } else {
        t_levels <- base::sort(
            base::unique(base::as.character(donor_df$time))
        )
    }
    donor_df$time <- base::factor(
        base::as.character(donor_df$time),
        levels = t_levels,
        ordered = TRUE
    )
    donor_df$module <- base::factor(
        base::as.character(donor_df$module),
        levels = module_levels
    )
    donor_df$score_plot <- donor_df$score
    if (identical(score_scale, "z")) {
        donor_df <- .hc_add_groupwise_zscores(
            df = donor_df,
            value_col = "score",
            group_cols = c("module", "term"),
            out_col = "score_plot"
        )
    }

    meta_levels <- base::sort(
        base::unique(base::as.character(donor_df$meta_cluster))
    )
    donor_df$meta_cluster <- base::factor(
        base::as.character(donor_df$meta_cluster),
        levels = meta_levels
    )
    meta_pal <- .hc_distinct_palette(base::length(meta_levels))
    base::names(meta_pal) <- meta_levels

    list(
        donor_df = donor_df,
        module_levels = module_levels,
        ord_df = ord_df,
        term_map = term_map,
        rank_label_map = rank_label_map,
        meta_pal = meta_pal
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Mean, confidence bounds and donor count of one group of scores.
#' @noRd
.hc_lew_meta_ci_summary <- function(x, ci_level) {
    xv <- base::as.numeric(x)
    xv <- xv[base::is.finite(xv)]
    n <- base::length(xv)
    if (n == 0) {
        return(
            c(
                mean = NA_real_,
                lower = NA_real_,
                upper = NA_real_,
                n = 0
            )
        )
    }
    m <- base::mean(xv)
    if (n == 1) {
        return(
            c(mean = m, lower = NA_real_, upper = NA_real_, n = 1)
        )
    }
    se <- stats::sd(xv) / base::sqrt(n)
    err <- stats::qt((1 + ci_level) / 2, df = n - 1) * se
    c(mean = m, lower = m - err, upper = m + err, n = n)
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Aggregates donor trajectories into meta-cluster means with confidence
#' bounds, for raw (`mean_df`) and plot-scaled (`mean_plot_df`) scores.
#' @noRd
.hc_lew_meta_means <- function(
    donor_df,
    db_nm,
    term_map,
    rank_label_map,
    ci_level
) {
    mean_agg <- stats::aggregate(
        score ~ module + module_color + term + term_rank + term_rank_label +
            term_label + time + meta_cluster,
        data = donor_df,
        FUN = function(x) .hc_lew_meta_ci_summary(x, ci_level = ci_level)
    )
    mean_df <- mean_agg
    score_stats <- mean_agg$score
    mean_df$score <- .hc_as_numeric_safely(score_stats[, "mean"])
    mean_df$ci_lower <- .hc_as_numeric_safely(score_stats[, "lower"])
    mean_df$ci_upper <- .hc_as_numeric_safely(score_stats[, "upper"])
    mean_df$n_donor <- .hc_as_integer_safely(score_stats[, "n"])
    mean_df$score[!base::is.finite(mean_df$score)] <- NA_real_
    mean_df$ci_lower[!base::is.finite(mean_df$ci_lower)] <- NA_real_
    mean_df$ci_upper[!base::is.finite(mean_df$ci_upper)] <- NA_real_
    mean_df$mean_enrichment_score <- mean_df$score
    mean_df$lower_enrichment_score <- mean_df$ci_lower
    mean_df$upper_enrichment_score <- mean_df$ci_upper
    mean_df$database <- db_nm
    mean_plot_agg <- stats::aggregate(
        score_plot ~ module + module_color + term + term_rank +
            term_rank_label + term_label + time + meta_cluster,
        data = donor_df,
        FUN = function(x) .hc_lew_meta_ci_summary(x, ci_level = ci_level)
    )
    mean_plot_df <- mean_plot_agg
    score_plot_stats <- mean_plot_agg$score_plot
    mean_plot_df$score_plot <- .hc_as_numeric_safely(
        score_plot_stats[, "mean"]
    )
    mean_plot_df$ci_lower_plot <- .hc_as_numeric_safely(
        score_plot_stats[, "lower"]
    )
    mean_plot_df$ci_upper_plot <- .hc_as_numeric_safely(
        score_plot_stats[, "upper"]
    )
    mean_plot_df$n_donor_plot <- .hc_as_integer_safely(
        score_plot_stats[, "n"]
    )
    mean_plot_df$score_plot[!base::is.finite(
        mean_plot_df$score_plot
    )] <- NA_real_
    mean_plot_df$ci_lower_plot[!base::is.finite(
        mean_plot_df$ci_lower_plot
    )] <- NA_real_
    mean_plot_df$ci_upper_plot[!base::is.finite(
        mean_plot_df$ci_upper_plot
    )] <- NA_real_
    mean_keys <- .hc_lew_pair_key(mean_df$module, mean_df$term)
    mean_plot_keys <- .hc_lew_pair_key(mean_plot_df$module, mean_plot_df$term)
    mean_df$term_display <- base::factor(
        .hc_lew_safe_term_display(
            mean_df$module,
            mean_df$term,
            term_map = term_map
        ),
        levels = base::levels(donor_df$term_display)
    )
    mean_plot_df$term_display <- base::factor(
        .hc_lew_safe_term_display(
            mean_plot_df$module,
            mean_plot_df$term,
            term_map = term_map
        ),
        levels = base::levels(donor_df$term_display)
    )
    mean_df$term_rank_label <- rank_label_map[mean_keys]
    mean_df$panel_label <- .hc_longitudinal_panel_label(
        module = mean_df$module,
        rank_label = mean_df$term_rank_label,
        term_display = mean_df$term_display
    )
    mean_plot_df$term_rank_label <- rank_label_map[mean_plot_keys]
    mean_plot_df$panel_label <- .hc_longitudinal_panel_label(
        module = mean_plot_df$module,
        rank_label = mean_plot_df$term_rank_label,
        term_display = mean_plot_df$term_display
    )

    list(mean_df = mean_df, mean_plot_df = mean_plot_df)
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Builds the panel lookup (one panel per module and present term, re-ranked
#' contiguously per module). Returns `NULL` if no valid panel remains.
#' @noRd
.hc_lew_meta_panel_lookup <- function(
    ord_df,
    term_map,
    donor_df,
    mean_df,
    mean_plot_df
) {
    panel_lookup <- ord_df[, c(
        "module",
        "module_color",
        "term",
        "term_rank",
        "term_rank_label",
        "term_label"
    ), drop = FALSE]
    panel_lookup$term_display <- .hc_lew_safe_term_display(
        panel_lookup$module,
        panel_lookup$term,
        term_map = term_map
    )
    panel_lookup <- panel_lookup[
        .hc_lew_is_valid_panel_field(panel_lookup$module) &
            .hc_lew_is_valid_panel_field(panel_lookup$term) &
            .hc_lew_is_valid_panel_field(panel_lookup$term_display), ,
        drop = FALSE
    ]
    present_keys <- base::unique(base::c(
        .hc_lew_pair_key(donor_df$module, donor_df$term),
        .hc_lew_pair_key(mean_df$module, mean_df$term),
        .hc_lew_pair_key(mean_plot_df$module, mean_plot_df$term)
    ))
    present_keys <- present_keys[.hc_lew_is_valid_panel_field(present_keys)]
    panel_lookup$key <- .hc_lew_pair_key(panel_lookup$module, panel_lookup$term)
    panel_lookup <- panel_lookup[
        panel_lookup$key %in% present_keys, ,
        drop = FALSE
    ]
    if (base::nrow(panel_lookup) > 0) {
        empty_panel_lookup <- panel_lookup[0, , drop = FALSE]
        panel_lookup <- base::lapply(base::split(
            panel_lookup,
            panel_lookup$module
        ), function(x) {
            x <- x[base::order(x$term_rank, x$term), , drop = FALSE]
            x <- x[!base::duplicated(x$term), , drop = FALSE]
            x$term_rank <- base::seq_len(base::nrow(x))
            x$term_rank_label <- base::paste0("Top ", x$term_rank)
            x$panel_label <- .hc_longitudinal_panel_label(
                module = x$module,
                rank_label = x$term_rank_label,
                term_display = x$term_display
            )
            x
        })
        panel_lookup <- panel_lookup[!base::vapply(
            panel_lookup,
            function(x) base::is.null(x) || base::nrow(x) == 0,
            FUN.VALUE = base::logical(1)
        )]
        if (base::length(panel_lookup) > 0) {
            panel_lookup <- base::do.call(base::rbind, panel_lookup)
        } else {
            panel_lookup <- empty_panel_lookup
        }
    }
    if (base::nrow(panel_lookup) == 0) {
        return(NULL)
    }
    panel_lookup <- panel_lookup[base::order(
        panel_lookup$module,
        panel_lookup$term_rank,
        panel_lookup$term
    ), , drop = FALSE]
    panel_lookup <- panel_lookup[.hc_lew_is_valid_panel_field(
        panel_lookup$panel_label
    ), , drop = FALSE]
    if (base::nrow(panel_lookup) == 0) {
        return(NULL)
    }
    panel_lookup
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Replaces the rank/panel columns of the donor and mean tables with those of
#' the panel lookup and aligns the panel factors. Returns `NULL` if any table
#' ends up empty.
#' @noRd
.hc_lew_meta_apply_panels <- function(
    panel_lookup,
    donor_df,
    mean_df,
    mean_plot_df
) {
    lookup_cols <- c(
        "term_rank",
        "term_rank_label",
        "term_display",
        "panel_label"
    )
    donor_df <- donor_df[, base::setdiff(
        base::colnames(donor_df),
        lookup_cols
    ), drop = FALSE]
    mean_df <- mean_df[, base::setdiff(
        base::colnames(mean_df),
        lookup_cols
    ), drop = FALSE]
    mean_plot_df <- mean_plot_df[, base::setdiff(
        base::colnames(mean_plot_df),
        lookup_cols
    ), drop = FALSE]
    panel_merge <- panel_lookup[, c(
        "module",
        "term",
        "term_rank",
        "term_rank_label",
        "term_display",
        "panel_label"
    ), drop = FALSE]
    donor_df <- base::merge(
        donor_df,
        panel_merge,
        by = c("module", "term"),
        all.x = FALSE,
        sort = FALSE
    )
    mean_df <- base::merge(
        mean_df,
        panel_merge,
        by = c("module", "term"),
        all.x = FALSE,
        sort = FALSE
    )
    mean_plot_df <- base::merge(
        mean_plot_df,
        panel_merge,
        by = c("module", "term"),
        all.x = FALSE,
        sort = FALSE
    )
    if (base::nrow(mean_df) == 0 || base::nrow(mean_plot_df) == 0) {
        return(NULL)
    }
    panel_levels <- base::unique(
        base::as.character(panel_lookup$panel_label)
    )
    panel_levels <- panel_levels[.hc_lew_is_valid_panel_field(panel_levels)]
    if (base::length(panel_levels) == 0) {
        return(NULL)
    }
    term_display_levels <- base::unique(
        base::as.character(panel_lookup$term_display)
    )
    term_display_levels <- term_display_levels[.hc_lew_is_valid_panel_field(
        term_display_levels
    )]
    donor_df <- .hc_align_longitudinal_panel_factors(
        df = donor_df,
        panel_levels = panel_levels,
        term_display_levels = term_display_levels
    )
    mean_df <- .hc_align_longitudinal_panel_factors(
        df = mean_df,
        panel_levels = panel_levels,
        term_display_levels = term_display_levels
    )
    mean_plot_df <- .hc_align_longitudinal_panel_factors(
        df = mean_plot_df,
        panel_levels = panel_levels,
        term_display_levels = term_display_levels
    )
    if (base::nrow(donor_df) == 0 ||
        base::nrow(mean_df) == 0 ||
        base::nrow(mean_plot_df) == 0) {
        return(NULL)
    }

    list(
        donor_df = donor_df,
        mean_df = mean_df,
        mean_plot_df = mean_plot_df,
        panel_levels = panel_levels
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Computes the facet layout, strip colors and per-panel y limits, clips the
#' donor lines to those limits and prepares the confidence ribbon table.
#' @noRd
.hc_lew_meta_panel_limits <- function(
    panel_lookup,
    panel_levels,
    donor_df,
    mean_df,
    mean_plot_df,
    score_scale,
    show_ci
) {
    panels_per_module <- base::max(panel_lookup$term_rank, na.rm = TRUE)
    if (!base::is.finite(panels_per_module) || panels_per_module < 1) {
        panels_per_module <- 1
    }
    modules_per_row <- base::max(1L, as.integer(panels_per_module))
    facet_ncol <- base::max(
        1L,
        as.integer(panels_per_module * modules_per_row)
    )
    panel_col <- stats::setNames(
        base::as.character(panel_lookup$module_color),
        base::as.character(panel_lookup$panel_label)
    )
    panel_col[base::is.na(panel_col) | !base::nzchar(panel_col)] <- "grey60"

    use_z <- identical(score_scale, "z")
    panel_limits <- .hc_panel_mean_limits(
        mean_df = if (use_z) mean_plot_df else mean_df,
        panel_col = "panel_label",
        value_col = if (use_z) "score_plot" else "score",
        lower_col = if (isTRUE(show_ci) && use_z) {
            "ci_lower_plot"
        } else if (isTRUE(show_ci)) "ci_lower" else NULL,
        upper_col = if (isTRUE(show_ci) && use_z) {
            "ci_upper_plot"
        } else if (isTRUE(show_ci)) "ci_upper" else NULL,
        pad_frac = 0.12,
        min_span = 0.04
    )
    if (base::nrow(panel_limits) > 0) {
        panel_limits <- panel_limits[
            base::as.character(
                panel_limits$panel_label
            ) %in% panel_levels, ,
            drop = FALSE
        ]
    }
    if (base::nrow(panel_limits) > 0) {
        donor_df <- base::merge(
            donor_df,
            panel_limits,
            by = "panel_label",
            all.x = TRUE,
            sort = FALSE
        )
        mean_df <- base::merge(
            mean_df,
            panel_limits,
            by = "panel_label",
            all.x = TRUE,
            sort = FALSE
        )
        lim_ok <- base::is.finite(
            donor_df$y_lower
        ) & base::is.finite(donor_df$y_upper)
        donor_df$score_plot[lim_ok] <- base::pmin(
            base::pmax(
                donor_df$score_plot[lim_ok],
                donor_df$y_lower[lim_ok]
            ),
            donor_df$y_upper[lim_ok]
        )
    } else {
        mean_df$y_lower <- NA_real_
        mean_df$y_upper <- NA_real_
    }
    ribbon_df <- if (use_z) mean_plot_df else mean_df
    if (use_z) {
        ribbon_df$ci_lower_use <- ribbon_df$ci_lower_plot
        ribbon_df$ci_upper_use <- ribbon_df$ci_upper_plot
    } else {
        ribbon_df$ci_lower_use <- ribbon_df$ci_lower
        ribbon_df$ci_upper_use <- ribbon_df$ci_upper
    }

    list(
        facet_ncol = facet_ncol,
        panel_col = panel_col,
        donor_df = donor_df,
        mean_df = mean_df,
        ribbon_df = ribbon_df
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Builds the panel-faceted meta-cluster wave plot for one database. Only the
#' plotted tables and small lookups live in this frame, so the returned plot
#' does not keep larger objects alive.
#' @noRd
.hc_lew_meta_plot <- function(
    ribbon_df,
    donor_df,
    mean_plot_df,
    meta_pal,
    panel_levels,
    panel_col,
    facet_ncol,
    db_nm,
    settings
) {
    y_label <- if (identical(settings$score_scale, "z")) {
        "Mean enrichment score (z-scaled)"
    } else {
        "Mean enrichment score"
    }

    p <- ggplot2::ggplot()
    if (isTRUE(settings$show_ci)) {
        p <- p + ggplot2::geom_ribbon(
            data = ribbon_df,
            mapping = ggplot2::aes(
                x = time,
                ymin = ci_lower_use,
                ymax = ci_upper_use,
                group = meta_cluster,
                fill = meta_cluster
            ),
            alpha = settings$ci_alpha,
            color = NA,
            show.legend = FALSE,
            na.rm = TRUE
        )
    }
    if (isTRUE(settings$show_donor_lines)) {
        p <- p + ggplot2::geom_line(
            data = donor_df,
            mapping = ggplot2::aes(
                x = time,
                y = score_plot,
                group = interaction(donor, meta_cluster),
                color = meta_cluster
            ),
            alpha = settings$donor_alpha,
            linewidth = settings$donor_linewidth,
            show.legend = FALSE,
            na.rm = TRUE
        )
    }
    p <- p +
        ggplot2::geom_line(
            data = mean_plot_df,
            mapping = ggplot2::aes(
                x = time,
                y = score_plot,
                group = meta_cluster,
                color = meta_cluster
            ),
            linewidth = settings$mean_linewidth,
            na.rm = TRUE
        ) +
        ggplot2::geom_point(
            data = mean_plot_df,
            mapping = ggplot2::aes(
                x = time,
                y = score_plot,
                group = meta_cluster,
                color = meta_cluster
            ),
            size = settings$mean_point_size,
            na.rm = TRUE
        ) +
        .hc_module_facet_wrap(
            module_levels = panel_levels,
            mod_col = panel_col,
            ncol = facet_ncol,
            scales = if (isTRUE(settings$free_y)) "free_y" else "fixed",
            facets = ~panel_label
        ) +
        ggplot2::scale_fill_manual(
            values = meta_pal,
            drop = FALSE,
            guide = "none"
        ) +
        ggplot2::scale_color_manual(values = meta_pal, drop = FALSE) +
        .hc_theme_pub(base_size = 11) +
        ggplot2::theme(
            aspect.ratio = 1,
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            legend.position = "right"
        ) +
        ggplot2::guides(
            color = ggplot2::guide_legend(
                title = "Meta cluster",
                override.aes = list(alpha = 1, linewidth = 1.2, size = 2.2)
            )
        ) +
        ggplot2::labs(
            title = base::paste0(
                db_nm,
                " enrichment trajectories by meta-cluster"
            ),
            x = "Timepoint",
            y = y_label
        )
    if (!base::is.null(settings$custom_terms)) {
        p <- p + ggplot2::labs(
            title = base::paste0(
                db_nm,
                " selected-term enrichment trajectories by meta-cluster"
            )
        )
    }
    .hc_colorize_module_strips(
        p = p,
        module_levels = panel_levels,
        mod_col = panel_col
    )
}

#' Helper of hc_plot_longitudinal_enrichment_meta_waves()
#'
#' Builds the exported top-term table for one database.
#' @noRd
.hc_lew_meta_top_export <- function(
    rank_lookup,
    method_used,
    score_scale,
    enrichment_table,
    module_levels
) {
    top_export <- rank_lookup[, c(
        "module",
        "module_color",
        "term_rank",
        "term_rank_label",
        "term_label",
        "term",
        "rank",
        "qvalue"
    ), drop = FALSE]
    top_export$score_method <- method_used
    top_export$score_scale <- score_scale
    top_export$enrichment_table <- enrichment_table
    top_export <- top_export[
        base::order(
            base::match(
                base::as.character(top_export$module),
                module_levels
            ),
            top_export$term_rank
        ), ,
        drop = FALSE
    ]
    base::rownames(top_export) <- NULL
    top_export
}
