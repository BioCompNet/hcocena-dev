#' Display an `HCoCenaExperiment`
#'
#' Prints a short summary of the analysis state: the layers with their
#' dimensions and cutoffs, the grouping variable, the integrated network, the
#' modules and the names of the stored downstream results.
#' @param object An `HCoCenaExperiment`.
#' @examples
#' hc <- hc_example_data("clustered")
#' hc
#' @return `object`, invisibly.
#' @aliases show,HCoCenaExperiment-method
#' @importMethodsFrom methods show
#' @export
setMethod("show", "HCoCenaExperiment", function(object) {
    .hc_show_list <- function(label, x, max_n = 6) {
        n <- base::length(x)
        shown <- if (n > max_n) {
            c(
                utils::head(x, max_n - 1),
                "...",
                utils::tail(x, 1)
            )
        } else {
            x
        }
        base::cat(
            label,
            "(",
            n,
            "): ",
            base::paste(shown, collapse = " "),
            "\n",
            sep = ""
        )
    }

    base::cat("class: HCoCenaExperiment\n")

    exps <- MultiAssayExperiment::experiments(object@mae)
    layer_cfg <- object@config@layer
    if (base::length(exps) > 0) {
        ids <- base::names(exps)
        labels <- ids
        if (base::nrow(layer_cfg) > 0 &&
            base::all(
                c("layer_id", "layer_name") %in% base::colnames(layer_cfg)
            )) {
            idx <- base::match(ids, layer_cfg$layer_id)
            labels[!base::is.na(idx)] <- base::as.character(
                layer_cfg$layer_name[idx[!base::is.na(idx)]]
            )
        }
        dims <- base::vapply(exps, function(se) {
            base::sprintf(
                "%d genes x %d samples",
                base::nrow(se),
                base::ncol(se)
            )
        }, character(1))
        cutoffs <- if ("cutoff" %in% base::colnames(layer_cfg)) {
            layer_cfg$cutoff[base::match(ids, layer_cfg$layer_id)]
        } else {
            base::rep(NA_real_, base::length(ids))
        }
        base::cat("layers(", base::length(ids), "):\n", sep = "")
        for (i in base::seq_along(ids)) {
            cut_txt <- if (base::is.na(cutoffs[[i]])) {
                ""
            } else {
                base::sprintf(
                    ", cutoff %.3f",
                    cutoffs[[i]]
                )
            }
            base::cat(
                "  ",
                labels[[i]],
                ": ",
                dims[[i]],
                cut_txt,
                "\n",
                sep = ""
            )
        }
    } else if (base::nrow(layer_cfg) > 0 &&
        "layer_name" %in% base::colnames(layer_cfg)) {
        .hc_show_list(
            "layers defined, data not read",
            base::as.character(layer_cfg$layer_name)
        )
    } else {
        base::cat("layers: none (use hc_define_layers() and hc_read_data())\n")
    }

    glob <- object@config@global
    if (base::nrow(glob) > 0 && "voi" %in% base::colnames(glob)) {
        ctrl <- if ("control" %in% base::colnames(glob)) base::as.character(glob$control[[1]]) else "none"
        base::cat("variable of interest: ", base::as.character(glob$voi[[1]]),
            " (control: ", ctrl, ")\n",
            sep = ""
        )
    }

    g <- object@integration@graph
    if (inherits(g, "igraph")) {
        base::cat(
            "integrated network: ",
            igraph::vcount(g),
            " genes, ",
            igraph::ecount(g),
            " edges\n",
            sep = ""
        )
    } else {
        base::cat("integrated network: not built\n")
    }

    ci <- hc_clusters(object)
    if (!base::is.null(ci) &&
        base::nrow(ci) > 0 &&
        "color" %in% base::colnames(ci)) {
        keep <- if ("cluster_included" %in% base::colnames(ci)) ci$cluster_included == "yes" else base::rep(TRUE, base::nrow(ci))
        sizes <- if ("gene_no" %in% base::colnames(
            ci
        )) {
            ci$gene_no[keep]
        } else {
            NULL
        }
        mods <- base::as.character(ci$color[keep])
        if (!base::is.null(sizes)) mods <- base::paste0(mods, " (", sizes, ")")
        .hc_show_list("modules", mods)
    } else {
        base::cat("modules: not computed\n")
    }

    sat <- base::names(object@satellite)
    if (base::length(sat) > 0) {
        .hc_show_list("results", sat)
    }
    base::invisible(object)
})
