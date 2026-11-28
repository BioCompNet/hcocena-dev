#' Resolve a layer identifier for `HCoCenaExperiment`
#' @noRd
.hc_resolve_layer_id <- function(hc, layer = NULL) {
    exp_names <- base::names(MultiAssayExperiment::experiments(hc@mae))
    if (base::length(exp_names) == 0) {
        stop("No layers found in `hc@mae`. Run `hc_read_data()` first.")
    }

    if (base::is.null(layer)) {
        return(exp_names[[1]])
    }

    if (base::is.numeric(layer) && base::length(layer) == 1) {
        idx <- as.integer(layer)
        if (!is.finite(idx) || idx < 1 || idx > base::length(exp_names)) {
            stop(
                "`layer` index out of range. Available layers: 1..",
                base::length(exp_names),
                "."
            )
        }
        return(exp_names[[idx]])
    }

    layer_chr <- as.character(layer[[1]])
    if (layer_chr %in% exp_names) {
        return(layer_chr)
    }

    cfg <- hc@config@layer
    if (base::nrow(cfg) > 0 &&
        "layer_name" %in% base::colnames(cfg) &&
        "layer_id" %in% base::colnames(cfg)) {
        idx <- base::which(as.character(cfg$layer_name) == layer_chr)
        if (base::length(idx) > 0) {
            cand <- as.character(cfg$layer_id[[idx[[1]]]])
            if (cand %in% exp_names) {
                return(cand)
            }
        }
    }

    stop(
        "Unknown `layer` value: ", layer_chr, ". ",
        "Use a layer index, layer id, or configured layer name."
    )
}

#' Parse module genes from cluster information
#' @noRd
.hc_module_gene_map <- function(cluster_info) {
    req <- c("color", "gene_n")
    if (!base::all(req %in% base::colnames(cluster_info))) {
        stop(
            "Cluster information must contain columns: ",
            base::paste(req, collapse = ", "),
            "."
        )
    }

    split_rows <- base::split(cluster_info, cluster_info$color)
    out <- list()
    for (nm in base::names(split_rows)) {
        block <- split_rows[[nm]]
        gene_chunks <- base::as.character(block$gene_n)
        gene_chunks <- gene_chunks[!base::is.na(gene_chunks)]
        genes <- base::unlist(
            base::strsplit(gene_chunks, ",", fixed = TRUE),
            use.names = FALSE
        )
        genes <- base::trimws(base::as.character(genes))
        genes <- genes[base::nzchar(genes)]
        out[[nm]] <- base::unique(genes)
    }
    out
}

#' Impute missing values along one ordered time series
#' @noRd
.hc_impute_series <- function(x, method = c("none", "linear", "locf")) {
    method <- base::match.arg(method)
    x <- .hc_as_numeric_safely(x)
    if (base::all(base::is.na(x)) || identical(method, "none")) {
        return(x)
    }

    obs <- base::which(!base::is.na(x))
    if (base::length(obs) == 1) {
        x[base::is.na(x)] <- x[[obs[[1]]]]
        return(x)
    }

    if (identical(method, "linear")) {
        idx <- base::seq_along(x)
        return(
            stats::approx(
                x = obs,
                y = x[obs],
                xout = idx,
                method = "linear",
                rule = 2
            )$y
        )
    }

    # LOCF + backward fill
    xf <- x
    for (i in base::seq_along(xf)) {
        if (base::is.na(xf[[i]]) && i > 1) {
            xf[[i]] <- xf[[i - 1]]
        }
    }
    if (base::is.na(xf[[1]])) {
        non_na <- base::which(!base::is.na(xf))
        if (base::length(non_na) > 0) {
            xf[[1]] <- xf[[non_na[[1]]]]
        }
    }
    for (i in base::length(xf):2) {
        if (base::is.na(xf[[i - 1]]) && !base::is.na(xf[[i]])) {
            xf[[i - 1]] <- xf[[i]]
        }
    }
    xf
}

#' Calinski-Harabasz index
#' @noRd
.hc_ch_index <- function(x, cluster) {
    x <- base::as.matrix(x)
    cluster <- as.integer(cluster)

    n <- base::nrow(x)
    k <- base::length(base::unique(cluster))
    if (n <= 2 || k <= 1 || k >= n) {
        return(NA_real_)
    }

    grand <- base::colMeans(x)
    wss <- 0
    bss <- 0
    for (cl in base::sort(base::unique(cluster))) {
        idx <- base::which(cluster == cl)
        if (base::length(idx) == 0) {
            next
        }
        xi <- x[idx, , drop = FALSE]
        ci <- base::colMeans(xi)
        centered <- base::sweep(xi, 2, ci, "-")
        wss <- wss + base::sum(centered * centered)
        d <- ci - grand
        bss <- bss + base::length(idx) * base::sum(d * d)
    }
    if (!is.finite(wss) || wss <= 0) {
        return(NA_real_)
    }
    (bss / (k - 1)) / (wss / (n - k))
}

#' Publication-oriented ggplot theme for longitudinal plots
#' @noRd
.hc_theme_pub <- function(base_size = 11) {
    ggplot2::theme_bw(base_size = base_size) +
        ggplot2::theme(
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major.x = ggplot2::element_line(
                color = "grey92",
                linewidth = 0.25
            ),
            panel.grid.major.y = ggplot2::element_line(
                color = "grey90",
                linewidth = 0.3
            ),
            strip.background = ggplot2::element_rect(
                fill = "grey96",
                color = "grey70"
            ),
            strip.text = ggplot2::element_text(face = "bold"),
            plot.title = ggplot2::element_text(face = "bold"),
            legend.title = ggplot2::element_text(face = "bold"),
            legend.key = ggplot2::element_rect(fill = "white", color = NA)
        )
}

#' Colorblind-friendly distinct palette
#' @noRd
.hc_distinct_palette <- function(n) {
    base_pal <- c(
        "#1F77B4", # blue
        "#FF7F0E", # orange
        "#2CA02C", # green
        "#D62728", # red
        "#9467BD", # purple
        "#8C564B", # brown
        "#E377C2", # pink
        "#17BECF", # cyan
        "#BCBD22", # olive
        "#7F7F7F" # gray
    )
    n <- base::as.integer(n[[1]])
    if (!base::is.finite(n) || n <= 0L) {
        return(character(0))
    }
    if (n <= base::length(base_pal)) {
        return(base_pal[base::seq_len(n)])
    }
    extra_n <- n - base::length(base_pal)
    extra <- grDevices::hcl.colors(extra_n, palette = "Dark 3")
    c(base_pal, extra)
}

#' Build module-to-color map
#' @noRd
.hc_module_color_map <- function(
    module_lookup,
    module_levels = NULL,
    default_col = "grey60"
) {
    if (base::is.null(module_levels)) {
        module_levels <- character(0)
    } else {
        module_levels <- base::as.character(module_levels)
    }

    if (is.null(module_lookup) ||
        !base::is.data.frame(module_lookup) ||
        base::nrow(module_lookup) == 0) {
        if (base::length(module_levels) == 0) {
            return(stats::setNames(character(0), character(0)))
        }
        cols <- base::rep(default_col, base::length(module_levels))
        return(stats::setNames(cols, module_levels))
    }

    module_lookup <- base::as.data.frame(
        module_lookup,
        stringsAsFactors = FALSE
    )
    if (!"module" %in% base::colnames(module_lookup)) {
        if (base::length(module_levels) == 0) {
            return(stats::setNames(character(0), character(0)))
        }
        cols <- base::rep(default_col, base::length(module_levels))
        return(stats::setNames(cols, module_levels))
    }
    if (!"module_color" %in% base::colnames(module_lookup)) {
        module_lookup$module_color <- default_col
    }

    mods <- base::as.character(module_lookup$module)
    cols <- base::as.character(module_lookup$module_color)
    cols[base::is.na(cols) | !base::nzchar(cols)] <- default_col
    map <- stats::setNames(cols, mods)

    if (base::length(module_levels) > 0) {
        map <- map[module_levels]
        map[base::is.na(map) | !base::nzchar(
            base::as.character(map)
        )] <- default_col
        map <- stats::setNames(base::as.character(map), module_levels)
    }
    map
}

#' Natural ordering for module labels including split suffixes
#' @noRd
.hc_natural_module_order <- function(modules) {
    modules <- base::unique(base::as.character(modules))
    modules <- modules[!base::is.na(modules) & base::nzchar(
        base::trimws(modules)
    )]
    if (base::length(modules) <= 1) {
        return(modules)
    }

    parsed <- lapply(modules, function(x) {
        x <- base::as.character(x[[1]])
        prefix <- if (base::grepl("[0-9]", x)) {
            base::sub("^([^0-9]*).*", "\\1", x, perl = TRUE)
        } else {
            x
        }
        number_hits <- regmatches(x, gregexpr("[0-9]+", x, perl = TRUE))[[1]]
        numbers <- .hc_as_integer_safely(number_hits)
        numbers <- numbers[base::is.finite(numbers)]
        suffix <- base::tolower(gsub("[0-9]+", "", x, perl = TRUE))
        list(
            prefix = base::tolower(prefix),
            numbers = numbers,
            suffix = suffix
        )
    })

    max_numbers <- base::max(
        vapply(parsed, function(x) base::length(x$numbers), integer(1))
    )
    num_mat <- if (max_numbers > 0) {
        base::matrix(-1, nrow = base::length(parsed), ncol = max_numbers)
    } else {
        NULL
    }
    if (!base::is.null(num_mat)) {
        for (i in base::seq_along(parsed)) {
            nums <- parsed[[i]]$numbers
            if (base::length(nums) > 0) {
                num_mat[i, base::seq_along(nums)] <- nums
            }
        }
    }

    order_args <- list(
        base::vapply(
            parsed,
            function(x) x$prefix,
            FUN.VALUE = base::character(1)
        )
    )
    if (!base::is.null(num_mat)) {
        for (j in base::seq_len(base::ncol(num_mat))) {
            order_args[[base::length(order_args) + 1L]] <- num_mat[, j]
        }
    }
    order_args[[base::length(order_args) + 1L]] <- base::vapply(
        parsed,
        function(x) x$suffix,
        FUN.VALUE = base::character(1)
    )
    order_args[[base::length(order_args) + 1L]] <- base::tolower(modules)
    order_args[[base::length(order_args) + 1L]] <- modules

    ord <- base::do.call(base::order, order_args)
    modules[ord]
}

#' Reorder module lookup by natural module order
#' @noRd
.hc_reorder_module_lookup_natural <- function(module_lookup) {
    if (base::is.null(module_lookup) ||
        !base::is.data.frame(module_lookup) ||
        base::nrow(module_lookup) == 0) {
        return(module_lookup)
    }
    module_lookup <- base::as.data.frame(
        module_lookup,
        stringsAsFactors = FALSE
    )
    if (!"module" %in% base::colnames(module_lookup)) {
        return(module_lookup)
    }
    module_lookup$module <- base::as.character(module_lookup$module)
    ord_levels <- .hc_natural_module_order(module_lookup$module)
    ord <- base::match(ord_levels, module_lookup$module)
    ord <- ord[!base::is.na(ord)]
    module_lookup[ord, , drop = FALSE]
}

#' Check whether labels look like structured module ids
#' @noRd
.hc_is_structured_module_label <- function(x) {
    x <- base::as.character(x)
    !base::is.na(x) &
        base::nzchar(base::trimws(x)) &
        !.hc_is_color_token(x) &
        base::grepl("^[A-Za-z]+[0-9]+(?:\\.[0-9]+)*$", x)
}

#' Normalize longitudinal module labels while preserving split suffixes
#' @noRd
.hc_normalize_longitudinal_module_labels <- function(
    module_labels,
    module_colors
) {
    module_labels <- base::as.character(module_labels)
    module_colors <- base::as.character(module_colors)
    label_ok <- .hc_is_structured_module_label(module_labels)
    if (base::all(label_ok)) {
        return(module_labels)
    }

    prefix <- "M"
    if (base::any(label_ok)) {
        pref_guess <- base::sub(
            "^([A-Za-z]+)[0-9]+(?:\\.[0-9]+)*$",
            "\\1",
            module_labels[label_ok][[1]]
        )
        if (base::length(pref_guess) == 1 && base::nzchar(pref_guess)) {
            prefix <- pref_guess
        }
    }

    base::paste0(prefix, base::seq_along(module_colors))
}

#' Resolve module label map orientation for a given set of module colors
#' @noRd
.hc_resolve_module_label_map_for_colors <- function(label_map,
                                                    module_colors = NULL) {
    if (base::is.null(label_map) || base::length(label_map) == 0) {
        return(NULL)
    }

    out <- base::as.character(label_map)
    map_names <- base::names(label_map)
    if (!base::is.null(map_names) &&
        base::length(map_names) == base::length(out)) {
        base::names(out) <- base::as.character(map_names)
    }

    if (base::is.null(module_colors) ||
        base::length(module_colors) == 0 ||
        base::is.null(base::names(out))) {
        return(out)
    }

    module_colors <- base::as.character(module_colors)
    missing_before <- base::setdiff(module_colors, base::names(out))
    if (base::length(missing_before) > 0) {
        inverse_map <- stats::setNames(
            base::names(out),
            base::as.character(out)
        )
        if (base::all(module_colors %in% base::names(inverse_map))) {
            out <- inverse_map
        }
    }

    out
}

#' Preserve module color order from cluster information
#' @noRd
.hc_module_colors_in_cluster_order <- function(
    cluster_info,
    module_genes = NULL
) {
    if (!"color" %in% base::colnames(cluster_info)) {
        stop("Cluster information must contain a `color` column.")
    }

    out <- base::unique(base::as.character(cluster_info$color))
    out <- out[!base::is.na(out) & base::nzchar(base::trimws(out))]
    if (!base::is.null(module_genes)) {
        out <- out[out %in% base::names(module_genes)]
    }
    out
}

#' Align module labels/colors with observed enrichment tables
#' @noRd
.hc_harmonize_module_lookup_with_enrichment <- function(module_lookup,
                                                        enrich_df) {
    base_lookup <- if (base::is.data.frame(
        module_lookup
    ) && base::nrow(module_lookup) > 0) {
        base::as.data.frame(module_lookup, stringsAsFactors = FALSE)
    } else {
        base::data.frame(
            module = base::character(0),
            module_color = base::character(0),
            stringsAsFactors = FALSE
        )
    }
    if (!"module" %in% base::colnames(base_lookup)) {
        base_lookup$module <- base::character(base::nrow(base_lookup))
    }
    if (!"module_color" %in% base::colnames(base_lookup)) {
        base_lookup$module_color <- base::character(base::nrow(base_lookup))
    }
    base_lookup$module <- base::as.character(base_lookup$module)
    base_lookup$module_color <- base::as.character(base_lookup$module_color)
    base_lookup <- base_lookup[
        !base::is.na(base_lookup$module) & base::nzchar(
            base::trimws(base_lookup$module)
        ) &
            !base::is.na(base_lookup$module_color) & base::nzchar(
            base::trimws(base_lookup$module_color)
        ),
        c("module", "module_color"),
        drop = FALSE
    ]
    base_lookup <- base_lookup[!base::duplicated(
        base::paste(base_lookup$module, base_lookup$module_color, sep = "\r")
    ), , drop = FALSE]

    if (!base::is.data.frame(enrich_df) || base::nrow(enrich_df) == 0) {
        return(base_lookup)
    }

    obs <- base::as.data.frame(enrich_df, stringsAsFactors = FALSE)
    if (!base::all(c("cluster", "module_label") %in% base::colnames(obs))) {
        return(base_lookup)
    }
    obs <- obs[, c("cluster", "module_label"), drop = FALSE]
    base::colnames(obs) <- c("module_color", "module")
    obs$module_color <- base::as.character(obs$module_color)
    obs$module <- base::trimws(base::as.character(obs$module))
    obs$module[base::is.na(obs$module)] <- ""
    obs$module[base::vapply(
        obs$module,
        .hc_is_color_token,
        FUN.VALUE = base::logical(1)
    )] <- ""

    if (base::nrow(base_lookup) > 0) {
        fill_by_color <- !base::nzchar(obs$module)
        if (base::any(fill_by_color)) {
            color_map <- stats::setNames(
                base_lookup$module,
                base_lookup$module_color
            )
            obs$module[fill_by_color] <- base::as.character(
                color_map[obs$module_color[fill_by_color]]
            )
        }
        fill_by_module <- base::is.na(obs$module_color) | !base::nzchar(
            base::trimws(obs$module_color)
        )
        if (base::any(fill_by_module)) {
            module_map <- stats::setNames(
                base_lookup$module_color,
                base_lookup$module
            )
            obs$module_color[fill_by_module] <- base::as.character(
                module_map[obs$module[fill_by_module]]
            )
        }
    }

    obs <- obs[
        !base::is.na(obs$module) & base::nzchar(base::trimws(obs$module)) &
            !base::is.na(obs$module_color) & base::nzchar(
            base::trimws(obs$module_color)
        ), ,
        drop = FALSE
    ]
    if (base::nrow(obs) == 0) {
        return(base_lookup)
    }
    obs <- obs[!base::duplicated(obs$module), , drop = FALSE]

    if (base::nrow(base_lookup) == 0) {
        base::rownames(obs) <- NULL
        return(obs)
    }

    keep_base <- !(base_lookup$module %in% obs$module | base_lookup$module_color %in% obs$module_color)
    out <- base::rbind(
        obs,
        base_lookup[keep_base, c("module", "module_color"), drop = FALSE]
    )
    out <- out[!base::duplicated(out$module), , drop = FALSE]
    base::rownames(out) <- NULL
    out
}

#' Detect whether labels look like literal color tokens
#' @noRd
.hc_is_color_token <- function(x) {
    x <- base::as.character(x)
    x <- base::trimws(x)
    x_low <- base::tolower(x)
    is_hex <- grepl("^#(?:[0-9a-f]{3}|[0-9a-f]{6})$", x_low)
    is_named <- x_low %in% base::tolower(grDevices::colors())
    is_hex | is_named
}

#' Remove common enrichment DB prefixes from term labels
#' @noRd
.hc_clean_enrichment_term_label <- function(x) {
    x_in <- base::as.character(x)
    x_out <- base::trimws(x_in)
    pats <- c(
        "^HALLMARK_",
        "^KEGG_",
        "^REACTOME_",
        "^WIKIPATHWAYS_",
        "^GOBP_",
        "^GO_BP_",
        "^GOCC_",
        "^GOMF_",
        "^GO_"
    )
    for (pat in pats) {
        x_out <- gsub(pat, "", x_out, perl = TRUE)
    }
    x_out <- gsub("_+", " ", x_out, perl = TRUE)
    x_out <- base::trimws(x_out)
    empty_idx <- base::is.na(x_out) | x_out == ""
    x_out[empty_idx] <- x_in[empty_idx]
    x_out
}

#' Match enrichment terms against user-provided custom term filters
#' @noRd
.hc_match_custom_enrichment_terms <- function(
    term,
    module,
    custom_terms = NULL,
    match_mode = c(
        "exact",
        "contains",
        "regex"
    )
) {
    match_mode <- base::match.arg(match_mode)
    term <- base::as.character(term)
    module <- base::as.character(module)
    term[base::is.na(term)] <- ""
    module[base::is.na(module)] <- ""
    term_clean <- .hc_clean_enrichment_term_label(term)

    if (base::is.null(custom_terms)) {
        return(base::rep(TRUE, base::length(term)))
    }

    .norm <- function(x) {
        base::toupper(base::trimws(base::as.character(x)))
    }
    .prepare_queries <- function(q) {
        q <- base::as.character(q)
        q <- q[!base::is.na(q)]
        q <- base::trimws(q)
        q[q != ""]
    }
    .match_vec <- function(raw_vec, clean_vec, queries) {
        q <- .prepare_queries(queries)
        if (base::length(q) == 0) {
            return(base::rep(FALSE, base::length(raw_vec)))
        }
        if (identical(match_mode, "exact")) {
            q_raw <- .norm(q)
            q_clean <- .norm(.hc_clean_enrichment_term_label(q))
            raw_u <- .norm(raw_vec)
            clean_u <- .norm(clean_vec)
            return(
                raw_u %in% q_raw | clean_u %in% q_raw | raw_u %in% q_clean | clean_u %in% q_clean
            )
        }
        out <- base::rep(FALSE, base::length(raw_vec))
        for (pat in q) {
            cur <- tryCatch(
                {
                    if (identical(match_mode, "contains")) {
                        grepl(pat, raw_vec, ignore.case = TRUE, fixed = TRUE) |
                            grepl(
                                pat,
                                clean_vec,
                                ignore.case = TRUE,
                                fixed = TRUE
                            )
                    } else {
                        grepl(pat, raw_vec, ignore.case = TRUE, perl = TRUE) |
                            grepl(
                                pat,
                                clean_vec,
                                ignore.case = TRUE,
                                perl = TRUE
                            )
                    }
                },
                error = function(e) {
                    base::rep(FALSE, base::length(raw_vec))
                }
            )
            out <- out | cur
        }
        out
    }

    if (base::is.character(custom_terms)) {
        return(.match_vec(term, term_clean, custom_terms))
    }

    if (!base::is.list(custom_terms)) {
        stop(
            "`custom_terms` must be NULL, a character vector, or a named list."
        )
    }

    ct_names <- base::names(custom_terms)
    if (base::is.null(ct_names) ||
        !base::any(base::nzchar(base::trimws(ct_names)))) {
        flat <- base::unlist(custom_terms, use.names = FALSE)
        return(.match_vec(term, term_clean, flat))
    }

    keep <- base::rep(FALSE, base::length(term))
    nm <- base::trimws(base::as.character(ct_names))
    nm_low <- base::tolower(nm)
    global_idx <- base::which(
        !base::nzchar(nm) | nm_low %in% c("all", "*", "default", ".default")
    )
    if (base::length(global_idx) > 0) {
        q_global <- base::unlist(custom_terms[global_idx], use.names = FALSE)
        keep <- keep | .match_vec(term, term_clean, q_global)
    }

    mod_low <- base::tolower(module)
    local_idx <- base::setdiff(base::seq_along(custom_terms), global_idx)
    for (ii in local_idx) {
        key <- nm[[ii]]
        if (!base::nzchar(key)) {
            next
        }
        idx_mod <- mod_low == base::tolower(key)
        if (!base::any(idx_mod)) {
            next
        }
        keep[idx_mod] <- keep[idx_mod] | .match_vec(
            term[idx_mod],
            term_clean[idx_mod],
            custom_terms[[ii]]
        )
    }
    keep
}

#' Build module faceting with module-colored strip titles
#' @noRd
.hc_module_facet_wrap <- function(
    module_levels,
    mod_col,
    ncol = 4,
    scales = "free_y",
    facets = ~module
) {
    module_levels <- base::as.character(module_levels)
    mod_col <- base::as.character(mod_col[module_levels])
    mod_col[base::is.na(mod_col) | !base::nzchar(mod_col)] <- "grey60"

    txt_col <- base::rep("black", base::length(mod_col))
    if (base::length(mod_col) > 0) {
        rgb <- grDevices::col2rgb(mod_col) / 255
        lum <- 0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ]
        txt_col <- ifelse(lum < 0.55, "white", "black")
    }

    if (requireNamespace("ggh4x", quietly = TRUE)) {
        return(
            ggh4x::facet_wrap2(
                facets = facets,
                ncol = ncol,
                scales = scales,
                strip = ggh4x::strip_themed(
                    background_x = ggh4x::elem_list_rect(
                        fill = mod_col,
                        color = "grey35"
                    ),
                    text_x = ggh4x::elem_list_text(
                        colour = txt_col,
                        face = "bold"
                    )
                )
            )
        )
    }

    ggplot2::facet_wrap(facets = facets, ncol = ncol, scales = scales)
}

#' Apply module-colored strip backgrounds to faceted plots
#' @noRd
.hc_colorize_module_strips <- function(p, module_levels, mod_col) {
    if (!inherits(p, "ggplot")) {
        return(p)
    }
    if (requireNamespace("ggh4x", quietly = TRUE)) {
        return(p)
    }

    module_levels <- base::as.character(module_levels)
    if (base::length(module_levels) == 0) {
        return(p)
    }

    col_map <- stats::setNames(
        base::as.character(mod_col[module_levels]),
        module_levels
    )
    col_map[base::is.na(col_map) | !base::nzchar(col_map)] <- "grey60"
    rgb <- grDevices::col2rgb(col_map) / 255
    lum <- 0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ]
    txt_map <- stats::setNames(
        ifelse(lum < 0.55, "white", "black"),
        base::names(col_map)
    )

    g <- ggplot2::ggplotGrob(p)
    lay <- g[["layout"]]
    if (is.null(lay) || !"name" %in% base::colnames(lay)) {
        return(p)
    }

    strip_idx <- base::which(grepl("^strip-", lay[["name"]]))
    if (base::length(strip_idx) == 0) {
        return(p)
    }

    for (ii in strip_idx) {
        sg <- g[["grobs"]][[ii]]
        if (!inherits(sg, "gtable") || base::length(sg[["grobs"]]) == 0) {
            next
        }
        gt <- sg[["grobs"]][[1]]
        if (is.null(gt[["children"]]) || base::length(gt[["children"]]) == 0) {
            next
        }

        child_names <- base::names(gt[["children"]])
        i_bg <- base::which(grepl("strip\\.background", child_names))[1]
        i_tx <- base::which(grepl("strip\\.text", child_names))[1]
        if (base::is.na(i_bg) || base::is.na(i_tx)) {
            next
        }

        label <- NA_character_
        text_g <- gt[["children"]][[i_tx]]
        if (!is.null(text_g[["children"]]) &&
            base::length(text_g[["children"]]) > 0) {
            tx_child <- text_g[["children"]][[1]]
            if (!is.null(tx_child[["label"]])) {
                label <- base::as.character(tx_child[["label"]][[1]])
            }
        }
        if (is.na(label) || !base::nzchar(label)) {
            next
        }
        label_key <- label
        if (!(label_key %in% base::names(col_map))) {
            # Support strip labels like "M1: TERM_NAME" by mapping via the
            # prefix.
            prefix <- base::trimws(
                base::strsplit(label, ":", fixed = TRUE)[[1]][1]
            )
            if (base::nzchar(prefix) && prefix %in% base::names(col_map)) {
                label_key <- prefix
            }
        }
        if (!(label_key %in% base::names(col_map))) {
            next
        }

        fill_col <- col_map[[label_key]]
        txt_col <- txt_map[[label_key]]
        if (is.na(fill_col) || !base::nzchar(fill_col)) {
            fill_col <- "grey60"
        }
        if (is.na(txt_col) || !base::nzchar(txt_col)) {
            txt_col <- "black"
        }

        bg_g <- gt[["children"]][[i_bg]]
        if (is.null(bg_g[["gp"]])) {
            bg_g[["gp"]] <- grid::gpar()
        }
        bg_g[["gp"]][["fill"]] <- fill_col
        bg_g[["gp"]][["col"]] <- "grey35"
        gt[["children"]][[i_bg]] <- bg_g

        if (!is.null(text_g[["children"]]) &&
            base::length(text_g[["children"]]) > 0) {
            for (kk in base::seq_along(text_g[["children"]])) {
                tx <- text_g[["children"]][[kk]]
                if (is.null(tx[["gp"]])) {
                    tx[["gp"]] <- grid::gpar()
                }
                tx[["gp"]][["col"]] <- txt_col
                tx[["gp"]][["font"]] <- 2
                text_g[["children"]][[kk]] <- tx
            }
        }
        gt[["children"]][[i_tx]] <- text_g
        sg[["grobs"]][[1]] <- gt
        g[["grobs"]][[ii]] <- sg
    }

    if (requireNamespace("patchwork", quietly = TRUE)) {
        return(patchwork::wrap_elements(full = g))
    }
    g
}

#' Keep only groups with enough points for ellipse overlays
#' @noRd
.hc_filter_groups_for_ellipse <- function(
    df,
    group_col,
    min_points = 3L,
    x_col = NULL,
    y_col = NULL,
    min_unique = 3L
) {
    if (!base::is.data.frame(df) ||
        base::nrow(df) == 0 ||
        !(group_col %in% base::colnames(df))) {
        return(df[0, , drop = FALSE])
    }

    grp <- base::as.character(df[[group_col]])
    cnt <- stats::ave(
        base::rep_len(1L, base::length(grp)),
        grp,
        FUN = base::length
    )
    keep <- !base::is.na(grp) & !base::is.na(cnt) & cnt >= base::as.integer(
        min_points[[1]]
    )

    if (!base::is.null(x_col) && !base::is.null(y_col) &&
        x_col %in% base::colnames(df) && y_col %in% base::colnames(df)) {
        x <- .hc_as_numeric_safely(df[[x_col]])
        y <- .hc_as_numeric_safely(df[[y_col]])
        finite_xy <- base::is.finite(x) & base::is.finite(y)
        keep <- keep & finite_xy

        if (base::any(keep)) {
            keep_groups <- base::unique(grp[keep])
            ok_groups <- keep_groups[base::vapply(
                keep_groups,
                function(g) {
                    idx <- keep & grp == g
                    xx <- x[idx]
                    yy <- y[idx]
                    if (base::length(xx) < base::as.integer(min_points[[1]])) {
                        return(FALSE)
                    }
                    if (base::length(base::unique(xx)) < base::as.integer(min_unique[[1]]) ||
                        base::length(
                            base::unique(yy)
                        ) < base::as.integer(min_unique[[1]])) {
                        return(FALSE)
                    }
                    vx <- stats::var(xx, na.rm = TRUE)
                    vy <- stats::var(yy, na.rm = TRUE)
                    if (!(base::is.finite(vx) && base::is.finite(vy) && vx > 0 && vy > 0)) {
                        return(FALSE)
                    }
                    cov_xy <- stats::cov(
                        base::cbind(xx, yy),
                        use = "complete.obs"
                    )
                    det_xy <- base::det(cov_xy)
                    base::is.finite(det_xy) && det_xy > 1e-10
                },
                logical(1)
            )]
            keep <- keep & (grp %in% ok_groups)
        }
    }

    out <- df[keep, , drop = FALSE]
    if (group_col %in% base::colnames(out) &&
        base::is.factor(out[[group_col]])) {
        out[[group_col]] <- base::droplevels(out[[group_col]])
    }
    out
}

#' Compute 2D cluster centers for label placement
#' @noRd
.hc_cluster_centers_2d <- function(df, x_col, y_col, group_col) {
    req <- c(x_col, y_col, group_col)
    if (!base::is.data.frame(df) ||
        base::nrow(df) == 0 ||
        !base::all(req %in% base::colnames(df))) {
        return(base::data.frame(
            x = numeric(0),
            y = numeric(0),
            group = character(0),
            stringsAsFactors = FALSE
        ))
    }
    out <- stats::aggregate(
        df[, c(x_col, y_col), drop = FALSE],
        by = list(group = base::as.character(df[[group_col]])),
        FUN = base::mean,
        na.rm = TRUE
    )
    base::colnames(out)[base::colnames(out) == x_col] <- "x"
    base::colnames(out)[base::colnames(out) == y_col] <- "y"
    out
}

.hc_square_limits_2d <- function(df, x_col, y_col, pad_frac = 0.06) {
    if (!base::is.data.frame(df) || base::nrow(df) == 0 ||
        !(x_col %in% base::colnames(df)) || !(y_col %in% base::colnames(df))) {
        return(list(x = NULL, y = NULL))
    }
    x <- .hc_as_numeric_safely(df[[x_col]])
    y <- .hc_as_numeric_safely(df[[y_col]])
    keep <- base::is.finite(x) & base::is.finite(y)
    if (!base::any(keep)) {
        return(list(x = NULL, y = NULL))
    }
    x <- x[keep]
    y <- y[keep]
    xr <- base::range(x, na.rm = TRUE)
    yr <- base::range(y, na.rm = TRUE)
    xmid <- base::mean(xr)
    ymid <- base::mean(yr)
    xspan <- diff(xr)
    yspan <- diff(yr)
    span <- base::max(xspan, yspan, na.rm = TRUE)
    if (!base::is.finite(span) || span <= 0) {
        span <- 1
    }
    span <- span * (1 + pad_frac)
    half <- span / 2
    list(
        x = c(xmid - half, xmid + half),
        y = c(ymid - half, ymid + half)
    )
}

.hc_attach_right_legend <- function(plot_obj, legend_width = 0.32) {
    if (!inherits(plot_obj, "ggplot")) {
        return(plot_obj)
    }
    if (!requireNamespace("cowplot", quietly = TRUE)) {
        return(plot_obj)
    }
    legend_plot <- plot_obj + ggplot2::theme(legend.position = "right")
    legend_grob <- cowplot::get_legend(legend_plot)
    if (is.null(legend_grob)) {
        return(plot_obj)
    }
    plot_noleg <- plot_obj + ggplot2::theme(legend.position = "none")
    cowplot::plot_grid(
        plot_noleg,
        cowplot::ggdraw(legend_grob),
        nrow = 1,
        rel_widths = c(1, legend_width),
        align = "h"
    )
}

.hc_order_module_levels <- function(x) {
    x <- base::as.character(x)
    x <- x[!base::is.na(x) & base::nzchar(x)]
    x <- base::unique(x)
    if (base::length(x) <= 1L) {
        return(x)
    }
    num_part <- .hc_as_integer_safely(gsub("^[^0-9]*([0-9]+).*$", "\\1", x))
    has_num <- base::is.finite(num_part)
    ord <- base::order(
        !has_num,
        ifelse(has_num, gsub("^([A-Za-z]+).*", "\\1", x), x),
        ifelse(has_num, num_part, Inf),
        x
    )
    x[ord]
}

.hc_panel_mean_limits <- function(
    mean_df,
    panel_col = "panel_label",
    value_col = "score",
    lower_col = NULL,
    upper_col = NULL,
    pad_frac = 0.12,
    min_span = 0.04
) {
    if (!base::is.data.frame(mean_df) || base::nrow(mean_df) == 0 ||
        !(panel_col %in% base::colnames(mean_df)) ||
        !(value_col %in% base::colnames(mean_df))) {
        return(base::data.frame(
            panel_label = character(0),
            y_lower = numeric(0),
            y_upper = numeric(0),
            stringsAsFactors = FALSE
        ))
    }
    panels <- base::as.character(mean_df[[panel_col]])
    val <- .hc_as_numeric_safely(mean_df[[value_col]])
    low <- if (!base::is.null(
        lower_col
    ) && lower_col %in% base::colnames(mean_df)) {
        .hc_as_numeric_safely(mean_df[[lower_col]])
    } else {
        val
    }
    high <- if (!base::is.null(
        upper_col
    ) && upper_col %in% base::colnames(mean_df)) {
        .hc_as_numeric_safely(mean_df[[upper_col]])
    } else {
        val
    }
    keep <- !base::is.na(panels) & base::nzchar(panels) &
        (base::is.finite(val) | base::is.finite(low) | base::is.finite(high))
    if (!base::any(keep)) {
        return(base::data.frame(
            panel_label = character(0),
            y_lower = numeric(0),
            y_upper = numeric(0),
            stringsAsFactors = FALSE
        ))
    }
    tmp <- base::data.frame(
        panel_label = panels[keep],
        value = val[keep],
        lower = low[keep],
        upper = high[keep],
        stringsAsFactors = FALSE
    )
    split_df <- base::split(tmp, tmp$panel_label)
    out <- lapply(split_df, function(df) {
        lower_now <- min(
            df$lower[base::is.finite(df$lower)],
            df$value[base::is.finite(df$value)],
            na.rm = TRUE
        )
        upper_now <- max(
            df$upper[base::is.finite(df$upper)],
            df$value[base::is.finite(df$value)],
            na.rm = TRUE
        )
        span <- upper_now - lower_now
        if (!base::is.finite(span) || span < min_span) {
            center <- base::mean(c(lower_now, upper_now), na.rm = TRUE)
            half <- min_span / 2
            lower_now <- center - half
            upper_now <- center + half
            span <- upper_now - lower_now
        }
        pad <- span * pad_frac
        base::data.frame(
            panel_label = base::as.character(df$panel_label[[1]]),
            y_lower = lower_now - pad,
            y_upper = upper_now + pad,
            stringsAsFactors = FALSE
        )
    })
    base::do.call(base::rbind, out)
}

.hc_normalize_emmeans_summary <- function(
    df,
    estimate_candidates = c(
        "emmean",
        "response"
    ),
    lower_candidates = c(
        "lower.CL",
        "asymp.LCL",
        "lower.HPD",
        "lower"
    ),
    upper_candidates = c(
        "upper.CL",
        "asymp.UCL",
        "upper.HPD",
        "upper"
    )
) {
    if (!base::is.data.frame(df) || base::nrow(df) == 0) {
        return(df)
    }

    pick_first_col <- function(candidates) {
        hits <- candidates[candidates %in% base::colnames(df)]
        if (base::length(hits) == 0) {
            return(NULL)
        }
        hits[[1]]
    }

    est_col <- pick_first_col(estimate_candidates)
    if (base::is.null(est_col)) {
        stop("Could not find an estimate column in `emmeans` summary output.")
    }
    low_col <- pick_first_col(lower_candidates)
    up_col <- pick_first_col(upper_candidates)

    df$emmean <- .hc_as_numeric_safely(df[[est_col]])
    if (!base::is.null(low_col)) {
        df$lower.CL <- .hc_as_numeric_safely(df[[low_col]])
    } else {
        df$lower.CL <- df$emmean
    }
    if (!base::is.null(up_col)) {
        df$upper.CL <- .hc_as_numeric_safely(df[[up_col]])
    } else {
        df$upper.CL <- df$emmean
    }

    df
}

.hc_align_longitudinal_panel_factors <- function(
    df,
    panel_levels,
    term_display_levels = NULL
) {
    if (!base::is.data.frame(df) || base::nrow(df) == 0) {
        return(df)
    }

    is_valid <- function(x) {
        x <- base::as.character(x)
        !base::is.na(x) & base::nzchar(base::trimws(x)) & x != "NA"
    }

    if ("panel_label" %in% base::colnames(df)) {
        panel_chr <- base::as.character(df$panel_label)
        keep <- is_valid(panel_chr)
        if (!base::is.null(panel_levels) && base::length(panel_levels) > 0) {
            keep <- keep & panel_chr %in% base::as.character(panel_levels)
        }
        df <- df[keep, , drop = FALSE]
        panel_chr <- base::as.character(df$panel_label)
        df$panel_label <- base::factor(
            panel_chr,
            levels = base::as.character(panel_levels)
        )
        df <- df[!base::is.na(df$panel_label), , drop = FALSE]
    }

    if ("term_display" %in% base::colnames(df) &&
        !base::is.null(term_display_levels) &&
        base::length(term_display_levels) > 0) {
        term_chr <- base::as.character(df$term_display)
        term_chr[!is_valid(term_chr)] <- "Term unavailable"
        df$term_display <- base::factor(
            term_chr,
            levels = base::as.character(term_display_levels)
        )
    }

    df
}

#' Build longitudinal meta-clustering report tables
#' @noRd
.hc_meta_report_tables <- function(obj, detail = c("simple", "full")) {
    detail <- base::match.arg(detail)
    if (is.null(obj) || is.null(obj$meta_cluster)) {
        return(list())
    }

    meta_cluster <- base::as.data.frame(
        obj$meta_cluster,
        stringsAsFactors = FALSE
    )
    n_donors <- base::nrow(meta_cluster)
    n_meta <- base::length(base::unique(meta_cluster$meta_cluster))
    selected_k <- if (!is.null(obj$meta_best_k)) {
        as.integer(
            obj$meta_best_k[[1]]
        )
    } else {
        NA_integer_
    }
    selected_method <- if (!is.null(obj$meta_method)) as.character(obj$meta_method[[1]]) else NA_character_
    use_consensus <- isTRUE(obj$meta_consensus)

    score_table <- if (!is.null(obj$meta_score_table)) {
        base::as.data.frame(obj$meta_score_table, stringsAsFactors = FALSE)
    } else {
        NULL
    }

    selected_score <- NA_real_
    score_name <- "ch_index"
    selection_rule <- "Maximum CH index (tie-break: smaller k)."
    consensus_explanation <- "Consensus not used."

    if (!is.null(score_table) && base::nrow(score_table) > 0) {
        if (use_consensus &&
            "consensus_delta" %in% base::colnames(score_table)) {
            score_name <- "consensus_delta"
            selection_rule <- "Maximum consensus_delta (within-between); tie-break: lower PAC, then smaller k."
            consensus_explanation <- base::paste0(
                "Consensus uses repeated donor/feature subsampling per k (runs=",
                as.integer(obj$meta_consensus_runs[[1]]),
                "). For each k, higher within-cluster and lower between-cluster co-assignment are preferred."
            )
            idx <- base::match(selected_k, score_table$k)
            if (!base::is.na(idx)) {
                selected_score <- as.numeric(score_table$consensus_delta[[idx]])
            }
        } else {
            idx <- base::match(selected_k, score_table$k)
            if (!base::is.na(idx) &&
                "ch_index" %in% base::colnames(score_table)) {
                selected_score <- as.numeric(score_table$ch_index[[idx]])
            }
        }
    }

    overview <- base::data.frame(
        selected_method = selected_method,
        selected_k = selected_k,
        n_meta_clusters = n_meta,
        n_donors = n_donors,
        feature_source = if (!is.null(obj$meta_feature_source)) as.character(obj$meta_feature_source[[1]]) else NA_character_,
        consensus_used = use_consensus,
        selected_score_name = score_name,
        selected_score = selected_score,
        selection_rule = selection_rule,
        consensus_runs = if (use_consensus &&
            !is.null(obj$meta_consensus_runs)) {
            as.integer(obj$meta_consensus_runs[[1]])
        } else {
            NA_integer_
        },
        consensus_sample_fraction = if (use_consensus &&
            !is.null(obj$meta_consensus_sample_fraction)) {
            as.numeric(obj$meta_consensus_sample_fraction[[1]])
        } else {
            NA_real_
        },
        consensus_feature_fraction = if (use_consensus &&
            !is.null(obj$meta_consensus_feature_fraction)) {
            as.numeric(obj$meta_consensus_feature_fraction[[1]])
        } else {
            NA_real_
        },
        consensus_linkage = if (use_consensus &&
            !is.null(obj$meta_consensus_linkage)) {
            as.character(obj$meta_consensus_linkage[[1]])
        } else {
            NA_character_
        },
        consensus_explanation = consensus_explanation,
        stringsAsFactors = FALSE
    )

    method_comparison <- NULL
    if (!is.null(obj$meta_method_comparison)) {
        method_comparison <- base::as.data.frame(
            obj$meta_method_comparison,
            stringsAsFactors = FALSE
        )
    } else if (!is.null(obj$meta_feature_matrix_used) &&
        !is.null(obj$meta_candidate_k)) {
        x_use <- base::as.matrix(obj$meta_feature_matrix_used)
        k_vec <- base::as.integer(obj$meta_candidate_k)
        nstart <- if (!is.null(obj$meta_nstart)) {
            as.integer(
                obj$meta_nstart[[1]]
            )
        } else {
            50L
        }
        seed <- if (!is.null(obj$meta_seed)) {
            as.integer(
                obj$meta_seed[[1]]
            )
        } else {
            42L
        }
        mr <- list()
        for (mm in c("kmeans", "hclust")) {
            cmp <- tryCatch(
                .hc_cluster_with_scoring(
                    x = x_use,
                    k = k_vec,
                    method = mm,
                    nstart = nstart,
                    seed = seed
                ),
                error = function(e) e
            )
            if (inherits(cmp, "error")) {
                mr[[base::length(mr) + 1]] <- base::data.frame(
                    method = mm,
                    best_k_ch = NA_integer_,
                    best_ch_index = NA_real_,
                    n_clusters_at_best_k = NA_integer_,
                    status = base::conditionMessage(cmp),
                    stringsAsFactors = FALSE
                )
            } else {
                st <- base::as.data.frame(
                    cmp$score_table,
                    stringsAsFactors = FALSE
                )
                idx <- base::match(as.integer(cmp$best_k), st$k)
                mr[[base::length(mr) + 1]] <- base::data.frame(
                    method = mm,
                    best_k_ch = as.integer(cmp$best_k),
                    best_ch_index = if (!base::is.na(idx)) as.numeric(st$ch_index[[idx]]) else NA_real_,
                    n_clusters_at_best_k = base::length(
                        base::unique(cmp$cluster)
                    ),
                    status = "ok",
                    stringsAsFactors = FALSE
                )
            }
        }
        method_comparison <- base::do.call(base::rbind, mr)
        method_comparison$selected_method <- method_comparison$method == selected_method
        method_comparison$selected_k_pipeline <- ifelse(
            method_comparison$selected_method,
            selected_k,
            NA_integer_
        )
        method_comparison$n_meta_clusters_pipeline <- ifelse(
            method_comparison$selected_method,
            n_meta,
            NA_integer_
        )
        method_comparison$selection_mode <- if (use_consensus) "consensus" else "ch_index"
    }

    k_candidates <- NULL
    if (!is.null(score_table)) {
        k_candidates <- score_table
        if (use_consensus &&
            "consensus_delta" %in% base::colnames(k_candidates)) {
            sel <- as.numeric(k_candidates$consensus_delta)
            sel[!base::is.finite(sel)] <- -Inf
            pac <- if ("pac" %in% base::colnames(k_candidates)) as.numeric(k_candidates$pac) else base::rep(Inf, base::nrow(k_candidates))
            pac[!base::is.finite(pac)] <- Inf
            ord <- base::order(-sel, pac, as.numeric(k_candidates$k))
            k_candidates <- k_candidates[ord, , drop = FALSE]
            k_candidates$selection_score <- sel[ord]
            k_candidates$selection_score_name <- "consensus_delta"
        } else if ("ch_index" %in% base::colnames(k_candidates)) {
            sel <- as.numeric(k_candidates$ch_index)
            sel[!base::is.finite(sel)] <- -Inf
            ord <- base::order(-sel, as.numeric(k_candidates$k))
            k_candidates <- k_candidates[ord, , drop = FALSE]
            k_candidates$selection_score <- sel[ord]
            k_candidates$selection_score_name <- "ch_index"
        }
        k_candidates$selection_rank <- base::seq_len(base::nrow(k_candidates))
        k_candidates$selected <- as.integer(k_candidates$k) == selected_k
    }

    cluster_sizes <- NULL
    if (base::nrow(meta_cluster) > 0) {
        size_df <- stats::aggregate(
            donor ~ meta_cluster,
            data = meta_cluster,
            FUN = base::length
        )
        base::colnames(
            size_df
        )[base::colnames(size_df) == "donor"] <- "n_donors"
        if ("stability" %in% base::colnames(meta_cluster)) {
            stab_df <- stats::aggregate(
                stability ~ meta_cluster,
                data = meta_cluster,
                FUN = function(x) base::mean(as.numeric(x), na.rm = TRUE)
            )
            base::colnames(stab_df)[base::colnames(stab_df) == "stability"] <- "mean_stability"
            size_df <- base::merge(
                size_df,
                stab_df,
                by = "meta_cluster",
                all.x = TRUE,
                sort = FALSE
            )
        }
        cluster_sizes <- size_df[base::order(
            size_df$meta_cluster
        ), , drop = FALSE]
    }

    donor_clusterings <- NULL
    if (!is.null(obj$meta_donor_clusterings)) {
        donor_clusterings <- base::as.data.frame(
            obj$meta_donor_clusterings,
            stringsAsFactors = FALSE
        )
    } else if (base::nrow(meta_cluster) > 0) {
        donor_clusterings <- base::data.frame(
            donor = base::as.character(meta_cluster$donor),
            selected_method = selected_method,
            selected_k = selected_k,
            selected_cluster_id = base::as.integer(meta_cluster$cluster),
            selected_cluster = base::as.character(meta_cluster$meta_cluster),
            stringsAsFactors = FALSE
        )
        if ("stability" %in% base::colnames(meta_cluster)) {
            donor_clusterings$selected_stability <- .hc_as_numeric_safely(
                meta_cluster$stability
            )
        }
    }

    method_clusters_tbl <- NULL
    if (!base::is.null(method_comparison) &&
        base::nrow(method_comparison) > 0) {
        method_clusters_tbl <- method_comparison[, base::c(
            "method",
            "best_k_ch",
            "n_clusters_at_best_k",
            "selected_method"
        ), drop = FALSE]
        base::colnames(method_clusters_tbl) <- c(
            "clustering",
            "best_k",
            "meta_clusters_found",
            "used_in_pipeline"
        )
    }

    consensus_decision_tbl <- base::data.frame(
        selected_clustering = selected_method,
        selected_k = selected_k,
        selected_meta_clusters = n_meta,
        consensus_used = use_consensus,
        selection_mode = if (use_consensus) "consensus" else "ch_index",
        decision_rule = if (use_consensus) {
            "max(consensus_delta), tie-break: min(PAC), then smaller k"
        } else {
            "max(CH index), tie-break: smaller k"
        },
        stringsAsFactors = FALSE
    )

    if (identical(detail, "simple")) {
        return(list(
            Method_Clusters = method_clusters_tbl,
            Consensus_Decision = consensus_decision_tbl
        ))
    }

    list(
        Meta_Overview = overview,
        Method_Comparison = method_comparison,
        K_Candidates = k_candidates,
        Cluster_Sizes = cluster_sizes,
        Donor_Clusterings = donor_clusterings
    )
}

#' Resolve output directory from hc config
#' @noRd
.hc_resolve_output_dir <- function(hc) {
    out_dir <- "."
    if (base::nrow(hc@config@paths) > 0 &&
        "dir_output" %in% base::colnames(hc@config@paths)) {
        cand <- as.character(hc@config@paths$dir_output[[1]])
        if (base::length(cand) == 1 &&
            !base::is.na(cand) &&
            base::nzchar(cand) &&
            !identical(cand, "FALSE")) {
            out_dir <- cand
        }
    }
    if (base::nrow(hc@config@global) > 0 &&
        "save_folder" %in% base::colnames(hc@config@global)) {
        sf <- as.character(hc@config@global$save_folder[[1]])
        if (base::length(sf) == 1 && !base::is.na(sf) && base::nzchar(sf)) {
            out_dir <- base::file.path(out_dir, sf)
        }
    }
    if (!base::dir.exists(out_dir)) {
        base::dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
    out_dir
}

#' Cluster matrix rows with CH-based k selection
#' @noRd
.hc_cluster_with_scoring <- function(
    x,
    k,
    method = c("kmeans", "hclust"),
    nstart = 50,
    seed = 42
) {
    method <- base::match.arg(method)
    x <- base::as.matrix(x)
    n <- base::nrow(x)

    k <- base::sort(base::unique(base::as.integer(k)))
    k <- k[is.finite(k) & k >= 2 & k < n]
    if (base::length(k) == 0) {
        stop("No valid `k` left. Need values in [2, n_rows-1].")
    }

    score_rows <- list()
    fit_list <- list()
    h_tree <- NULL
    if (identical(method, "hclust")) {
        h_tree <- stats::hclust(stats::dist(x), method = "ward.D2")
    }

    for (kk in k) {
        if (identical(method, "kmeans")) {
            fit <- .hc_with_seed(seed + kk, tryCatch(
                stats::kmeans(x, centers = kk, nstart = nstart, iter.max = 100),
                error = function(e) NULL
            ))

            # Robust fallback when kmeans cannot place centers (e.g. duplicate
            # rows).
            if (is.null(fit)) {
                if (is.null(h_tree)) {
                    h_tree <- stats::hclust(stats::dist(x), method = "ward.D2")
                }
                cl <- stats::cutree(h_tree, k = kk)
                tw <- NA_real_
                fit_list[[as.character(kk)]] <- cl
            } else {
                cl <- fit$cluster
                tw <- fit$tot.withinss
                fit_list[[as.character(kk)]] <- fit
            }
        } else {
            cl <- stats::cutree(h_tree, k = kk)
            tw <- NA_real_
            fit_list[[as.character(kk)]] <- cl
        }

        score_rows[[base::length(score_rows) + 1]] <- base::data.frame(
            k = kk,
            ch_index = .hc_ch_index(x, cl),
            tot_withinss = tw,
            stringsAsFactors = FALSE
        )
    }

    score_df <- base::do.call(base::rbind, score_rows)
    score_df$score_for_rank <- score_df$ch_index
    score_df$score_for_rank[!is.finite(score_df$score_for_rank)] <- -Inf
    score_df <- score_df[base::order(
        -score_df$score_for_rank,
        score_df$k
    ), , drop = FALSE]
    score_df$score_for_rank <- NULL

    best_k <- score_df$k[[1]]
    if (!is.finite(score_df$ch_index[[1]])) {
        warning(
            "CH index is non-finite for all candidate k. Using smallest ",
            "candidate k = ",
            best_k, "."
        )
    }

    if (identical(method, "kmeans")) {
        best_fit <- fit_list[[as.character(best_k)]]
        if (base::is.list(best_fit) && !is.null(best_fit$cluster)) {
            best_cluster <- best_fit$cluster
        } else {
            best_cluster <- base::as.integer(best_fit)
        }
    } else {
        best_fit <- fit_list[[as.character(best_k)]]
        best_cluster <- base::as.integer(best_fit)
    }

    list(
        score_table = score_df,
        best_k = best_k,
        cluster = base::as.integer(best_cluster),
        fit = best_fit
    )
}

#' Build module-cluster color palette (shades per module)
#' @noRd
.hc_module_cluster_palette <- function(module_lookup, module_best_k) {
    pal <- c()
    for (i in base::seq_len(base::nrow(module_best_k))) {
        mod <- as.character(module_best_k$module[[i]])
        kk <- as.integer(module_best_k$best_k[[i]])
        if (!is.finite(kk) || kk < 1) {
            next
        }
        base_col <- module_lookup$module_color[base::match(
            mod,
            module_lookup$module
        )]
        if (base::length(base_col) == 0 || is.na(base_col)) {
            base_col <- "#4E79A7"
        }
        shades <- grDevices::colorRampPalette(c("#F5F5F5", base_col))(kk + 1)
        shades <- shades[2:(kk + 1)]
        base::names(shades) <- base::paste0(mod, "__", base::seq_len(kk))
        pal <- base::c(pal, shades)
    }
    pal
}

#' Build donor x time matrix for one module
#' @noRd
.hc_module_time_matrix <- function(
    donor_time_module,
    donors,
    module_id,
    time_levels,
    traj_impute_mode = c(
        "none",
        "linear",
        "locf"
    ),
    na_impute = c("median", "zero")
) {
    traj_impute_mode <- base::match.arg(traj_impute_mode)
    na_impute <- base::match.arg(na_impute)

    m_df <- donor_time_module[donor_time_module$module == module_id, , drop = FALSE]
    mat <- base::matrix(
        NA_real_,
        nrow = base::length(donors),
        ncol = base::length(time_levels),
        dimnames = list(donors, time_levels)
    )
    if (base::nrow(m_df) > 0) {
        row_idx <- base::match(base::as.character(m_df$donor), donors)
        col_idx <- base::match(base::as.character(m_df$time), time_levels)
        ok <- !base::is.na(row_idx) & !base::is.na(col_idx)
        mat[base::cbind(row_idx[ok], col_idx[ok])] <- as.numeric(m_df$value[ok])
    }

    for (rr in base::seq_len(base::nrow(mat))) {
        mat[rr, ] <- .hc_impute_series(mat[rr, ], method = traj_impute_mode)
    }

    if (identical(na_impute, "median")) {
        for (cc in base::seq_len(base::ncol(mat))) {
            v <- mat[, cc]
            if (base::any(base::is.na(v))) {
                med <- stats::median(v, na.rm = TRUE)
                if (!base::is.finite(med)) {
                    med <- 0
                }
                v[base::is.na(v)] <- med
                mat[, cc] <- v
            }
        }
    } else {
        mat[base::is.na(mat)] <- 0
    }

    keep_cols <- base::apply(mat, 2, stats::sd, na.rm = TRUE) > 0
    mat_use <- mat[, keep_cols, drop = FALSE]
    if (base::ncol(mat_use) == 0) {
        mat_use <- mat
    }

    list(raw = mat, use = mat_use)
}

#' Cluster one matrix into k labels
#' @noRd
.hc_cluster_labels <- function(
    x,
    k,
    method = c("kmeans", "hclust"),
    seed = 42,
    nstart = 30
) {
    method <- base::match.arg(method)
    if (k <= 1 || base::nrow(x) <= 1) {
        return(base::rep(1L, base::nrow(x)))
    }
    if (identical(method, "kmeans")) {
        fit <- .hc_with_seed(seed, tryCatch(
            stats::kmeans(x, centers = k, nstart = nstart, iter.max = 100),
            error = function(e) NULL
        ))
        if (!base::is.null(fit) && !base::is.null(fit$cluster)) {
            return(base::as.integer(fit$cluster))
        }
    }
    h_tree <- stats::hclust(stats::dist(x), method = "ward.D2")
    base::as.integer(stats::cutree(h_tree, k = k))
}

#' Compute cluster centroids
#' @noRd
.hc_cluster_centroids <- function(x, labels, k) {
    x <- base::as.matrix(x)
    labels <- base::as.integer(labels)
    out <- base::matrix(
        NA_real_,
        nrow = k,
        ncol = base::ncol(x),
        dimnames = list(base::as.character(base::seq_len(k)), base::colnames(x))
    )
    for (cl in base::seq_len(k)) {
        idx <- base::which(labels == cl)
        if (base::length(idx) > 0) {
            out[cl, ] <- base::colMeans(x[idx, , drop = FALSE], na.rm = TRUE)
        }
    }
    out
}

#' Build PCA axis labels with explained variance
#' @noRd
.hc_pca_axis_labels <- function(var_explained = NULL) {
    x_lab <- "PC1"
    y_lab <- "PC2"
    if (!is.null(var_explained)) {
        vv <- .hc_as_numeric_safely(var_explained)
        if (base::length(vv) >= 2 &&
            base::all(base::is.finite(vv[base::seq_len(2L)]))) {
            x_lab <- base::sprintf("PC1 (%.1f%%)", vv[[1]])
            y_lab <- base::sprintf("PC2 (%.1f%%)", vv[[2]])
        }
    }
    list(x = x_lab, y = y_lab)
}

#' Align cluster labels to reference centroids
#' @noRd
.hc_align_labels_to_reference <- function(labels, x, ref_centroids) {
    labels <- base::as.integer(labels)
    k <- base::nrow(ref_centroids)
    if (k <= 1) {
        return(base::rep(1L, base::length(labels)))
    }

    cur_centroids <- .hc_cluster_centroids(x = x, labels = labels, k = k)
    if (base::any(!base::is.finite(ref_centroids)) ||
        base::any(!base::is.finite(cur_centroids))) {
        return(labels)
    }

    perms <- .hc_permutations(k)
    best_cost <- Inf
    best_perm <- base::seq_len(k)
    for (i in base::seq_len(base::nrow(perms))) {
        p <- perms[i, ]
        cst <- 0
        for (cl in base::seq_len(k)) {
            d <- cur_centroids[cl, ] - ref_centroids[p[[cl]], ]
            cst <- cst + base::sum(d * d)
        }
        if (base::is.finite(cst) && cst < best_cost) {
            best_cost <- cst
            best_perm <- p
        }
    }

    out <- labels
    for (cl in base::seq_len(k)) {
        out[labels == cl] <- base::as.integer(best_perm[[cl]])
    }
    base::as.integer(out)
}

#' Interpolate a module color by numeric proportion
#' @noRd
.hc_mix_with_white <- function(base_color, p) {
    p <- base::pmin(base::pmax(as.numeric(p), 0), 1)
    rgb_base <- grDevices::col2rgb(base_color) / 255
    rgb_out <- (1 - p) * 1 + p * rgb_base
    grDevices::rgb(rgb_out[1], rgb_out[2], rgb_out[3])
}

#' Build consensus clustering for a single k
#' @noRd
.hc_consensus_one_k <- function(
    x,
    k,
    method = c("kmeans", "hclust"),
    runs = 200,
    sample_fraction = 0.8,
    feature_fraction = 0.8,
    nstart = 50,
    seed = 42,
    linkage = "average"
) {
    method <- base::match.arg(method)
    x <- base::as.matrix(x)
    n <- base::nrow(x)
    p <- base::ncol(x)
    if (n < 3 || p < 1 || k < 2 || k >= n) {
        stop("Invalid dimensions/k for consensus clustering.")
    }

    runs <- base::max(1L, as.integer(runs))
    sample_fraction <- base::min(1, base::max(0.3, as.numeric(sample_fraction)))
    feature_fraction <- base::min(
        1,
        base::max(0.2, as.numeric(feature_fraction))
    )

    row_n <- base::min(
        n,
        base::max(k + 1L, as.integer(base::floor(n * sample_fraction)))
    )
    col_n <- base::min(
        p,
        base::max(1L, as.integer(base::floor(p * feature_fraction)))
    )

    co_count <- base::matrix(0, nrow = n, ncol = n)
    co_total <- base::matrix(0, nrow = n, ncol = n)

    for (rr in base::seq_len(runs)) {
        sample_idx <- .hc_with_seed(seed + rr, {
            list(
                rows = base::sort(
                    base::sample.int(n = n, size = row_n, replace = FALSE)
                ),
                cols = base::sort(
                    base::sample.int(n = p, size = col_n, replace = FALSE)
                )
            )
        })
        idx_rows <- sample_idx$rows
        idx_cols <- sample_idx$cols
        x_sub <- x[idx_rows, idx_cols, drop = FALSE]

        lbl <- .hc_cluster_labels(
            x = x_sub,
            k = k,
            method = method,
            seed = seed + rr * 31L,
            nstart = nstart
        )

        co_total[idx_rows, idx_rows] <- co_total[idx_rows, idx_rows] + 1

        for (cl in base::sort(base::unique(lbl))) {
            ids <- idx_rows[lbl == cl]
            if (base::length(ids) > 0) {
                co_count[ids, ids] <- co_count[ids, ids] + 1
            }
        }
    }

    cons <- base::matrix(
        0,
        nrow = n,
        ncol = n,
        dimnames = list(base::rownames(x), base::rownames(x))
    )
    obs <- co_total > 0
    cons[obs] <- co_count[obs] / co_total[obs]
    cons <- (cons + base::t(cons)) / 2
    base::diag(cons) <- 1

    d <- stats::as.dist(1 - cons)
    h <- stats::hclust(d, method = linkage)
    lbl_final <- base::as.integer(stats::cutree(h, k = k))

    up <- upper.tri(cons, diag = FALSE)
    same <- up & outer(lbl_final, lbl_final, FUN = "==")
    diff <- up & !outer(lbl_final, lbl_final, FUN = "==")

    within <- if (base::any(same)) {
        base::mean(
            cons[same],
            na.rm = TRUE
        )
    } else {
        NA_real_
    }
    between <- if (base::any(diff)) {
        base::mean(
            cons[diff],
            na.rm = TRUE
        )
    } else {
        NA_real_
    }
    delta <- within - between
    pac <- if (base::any(up)) {
        base::mean(
            cons[up] > 0.1 & cons[up] < 0.9,
            na.rm = TRUE
        )
    } else {
        NA_real_
    }
    observed_pair_fraction <- if (base::any(up)) {
        base::mean(
            obs[up],
            na.rm = TRUE
        )
    } else {
        NA_real_
    }

    stability <- base::vapply(base::seq_len(n), function(i) {
        idx <- base::which(lbl_final == lbl_final[[i]] & base::seq_len(n) != i)
        if (base::length(idx) == 0) {
            return(1)
        }
        base::mean(cons[i, idx], na.rm = TRUE)
    }, numeric(1))

    list(
        labels = lbl_final,
        consensus_matrix = cons,
        within = within,
        between = between,
        delta = delta,
        pac = pac,
        observed_pair_fraction = observed_pair_fraction,
        stability = stability
    )
}
