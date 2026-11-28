# Bridge between the S4 API and the internal list representation.
#
# The internal analysis functions work on a plain list (`hcobject`, see
# as_hcobject()). They receive it as an argument; functions that change it
# return `.hc_legacy_out(hcobject, result)`, which .hc_run_driver_capture()
# converts back into an `HCoCenaExperiment`. Nothing is stored outside the
# call: no package-level state, no environment shared between calls.

.hc_set_nested_list_value <- function(x, path, value) {
    if (base::length(path) == 0) {
        return(value)
    }

    key <- path[[1]]
    if (!base::is.list(x)) {
        x <- list()
    }

    if (base::length(path) == 1) {
        x[[key]] <- value
        return(x)
    }

    child <- x[[key]]
    if (base::is.null(child) || !base::is.list(child)) {
        child <- list()
    }
    x[[key]] <- .hc_set_nested_list_value(child, path[-1], value)
    x
}

#' Set an entry of the internal list
#'
#' Returns the updated list; callers keep it with
#' `hcobject <- .hc_set_hcobject_slot(hcobject, path, value)`.
#' Missing top-level entries are filled from the defaults first, as for an
#' object created by hc_init().
#' @noRd
.hc_set_hcobject_slot <- function(hcobject, path, value) {
    if (!base::is.list(hcobject)) {
        hcobject <- list()
    }
    defaults <- .hc_default_object()
    for (nm in base::setdiff(base::names(defaults), base::names(hcobject))) {
        hcobject[[nm]] <- defaults[[nm]]
    }
    .hc_set_nested_list_value(
        hcobject,
        path = base::as.list(path),
        value = value
    )
}

#' Return value of an internal function that changes the object
#' @noRd
.hc_legacy_out <- function(hcobject, result) {
    base::force(result)
    base::structure(
        list(hcobject = hcobject, result = result),
        class = "hc_legacy_out"
    )
}

#' Split the return value of an internal function into object and result
#'
#' Functions that only read the object return their result directly; then
#' the object is unchanged.
#' @noRd
.hc_legacy_split <- function(out, hcobject) {
    if (inherits(out, "hc_legacy_out")) {
        return(list(hcobject = out$hcobject, result = out$result))
    }
    list(hcobject = hcobject, result = out)
}

#' Run an internal function on the list form of `hc`
#'
#' `fun` gets the object as its `hcobject` argument. Returns the updated
#' `HCoCenaExperiment` and the function's result.
#' @noRd
.hc_run_driver_capture <- function(hc, fun, ...) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment` object.")
    }
    fun_name <- if (base::is.character(fun)) fun[[1]] else "<function>"
    if (base::is.character(fun)) {
        fun <- base::get(
            fun_name,
            envir = base::asNamespace("hcocena"),
            mode = "function"
        )
    }

    dot_args <- list(...)
    formal_names <- base::names(base::formals(fun))
    if (!("..." %in% formal_names)) {
        arg_names <- base::names(dot_args)
        extra_args <- arg_names[base::nzchar(
            arg_names
        ) & !(arg_names %in% formal_names)]
        if (base::length(extra_args) > 0) {
            stop(
                "Internal function `",
                fun_name,
                "` does not accept argument(s): ",
                base::paste(extra_args, collapse = ", "), ".",
                call. = FALSE
            )
        }
    }

    hcobject <- as_hcobject(hc)
    # The arguments become promises of the evaluation environment. An empty
    # environment keeps plots built by the driver from holding on to this
    # frame, and with it to `hc` and all plots stored in it.
    out <- .hc_legacy_split(
        base::do.call(
            fun,
            c(dot_args, list(hcobject = hcobject)),
            envir = base::new.env(parent = base::baseenv())
        ),
        hcobject
    )
    list(hc = as_hcocena(out$hcobject), result = out$result)
}

.hc_run_driver <- function(hc, fun, ...) {
    .hc_run_driver_capture(hc = hc, fun = fun, ...)[["hc"]]
}

.hc_as_bridge_object_for_cluster_plot <- function(hc) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment` object.")
    }

    out <- .hc_default_object()
    out[["working_directory"]] <- .hc_row_to_list(hc@config@paths)
    out[["global_settings"]] <- .hc_row_to_list(hc@config@global)
    out[["integrated_output"]][["GFC_all_layers"]] <- .hc_to_base_data_frame_preserve_names(hc@integration@gfc)
    out[["integrated_output"]][["cluster_calc"]] <- as.list(
        hc@integration@cluster
    )
    out[["satellite_outputs"]] <- as.list(hc@satellite)

    exps <- MultiAssayExperiment::experiments(hc@mae)
    if (base::length(exps) > 0) {
        layer_ids <- base::names(exps)
        if (is.null(layer_ids)) {
            layer_ids <- base::paste0("set", base::seq_along(exps))
        }
        out[["layers_names"]] <- layer_ids
        if (base::nrow(hc@config@layer) > 0 &&
            base::all(
                c("layer_id", "layer_name") %in% base::colnames(hc@config@layer)
            )) {
            cfg_ids <- base::as.character(hc@config@layer$layer_id)
            cfg_names <- base::as.character(hc@config@layer$layer_name)
            match_idx <- base::match(layer_ids, cfg_ids)
            if (base::all(!base::is.na(match_idx))) {
                out[["layers_names"]] <- cfg_names[match_idx]
            }
        }
        out[["layers"]] <- stats::setNames(
            base::replicate(
                base::length(layer_ids),
                base::character(0),
                simplify = FALSE
            ),
            layer_ids
        )
        for (nm in layer_ids) {
            se <- exps[[nm]]
            out[["data"]][[base::paste0(nm, "_anno")]] <- base::as.data.frame(
                SummarizedExperiment::colData(se)
            )
        }
    } else if (base::nrow(hc@config@layer) > 0 &&
        "layer_id" %in% base::colnames(hc@config@layer)) {
        layer_ids <- base::as.character(hc@config@layer$layer_id)
        if ("layer_name" %in% base::colnames(hc@config@layer)) {
            out[["layers_names"]] <- base::as.character(
                hc@config@layer$layer_name
            )
        } else {
            out[["layers_names"]] <- layer_ids
        }
        out[["layers"]] <- stats::setNames(
            base::replicate(
                base::length(layer_ids),
                base::character(0),
                simplify = FALSE
            ),
            layer_ids
        )
    }

    if (base::length(hc@layer_results) > 0) {
        for (nm in base::names(hc@layer_results)) {
            lr <- hc@layer_results[[nm]]
            if (inherits(lr, "HCoCenaLayerResult")) {
                out[["layer_specific_outputs"]][[nm]] <- list(
                    part1 = as.list(lr@part1),
                    part2 = as.list(lr@part2)
                )
            } else {
                out[["layer_specific_outputs"]][[nm]] <- as.list(lr)
            }
        }
    }

    out
}

.hc_update_hc_from_cluster_plot <- function(hc, hcobject) {
    if (!inherits(hc, "HCoCenaExperiment")) {
        stop("`hc` must be a `HCoCenaExperiment` object.")
    }

    cluster_calc <- hcobject[["integrated_output"]][["cluster_calc"]] %||% list()
    satellite_outputs <- hcobject[["satellite_outputs"]] %||% list()

    hc@integration@cluster <- S4Vectors::SimpleList(cluster_calc)
    hc@satellite <- S4Vectors::SimpleList(satellite_outputs)
    methods::validObject(hc)
    .hc_sync_module_rowdata(hc)
}
