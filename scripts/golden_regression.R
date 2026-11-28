#!/usr/bin/env Rscript
# Golden-output regression for refactoring.
#
# Runs the main pipeline and most satellite functions on the bundled toy data
# and saves a plain-data snapshot of every step (returned values and the
# HCoCenaExperiment after the step). Two snapshots from different code states
# are compared with scripts/golden_compare.R; any difference in results shows
# which step changed.
#
# Usage: Rscript scripts/golden_regression.R <package_dir> <out.rds>
# Everything runs offline (no Enrichr, ChEA3, OmniPath or LLM calls).

args <- commandArgs(trailingOnly = TRUE)
pkg_dir <- if (length(args) >= 1) args[[1]] else "."
out_file <- if (length(args) >= 2) args[[2]] else "golden.rds"

suppressPackageStartupMessages(pkgload::load_all(pkg_dir, quiet = TRUE, export_all = FALSE))
grDevices::pdf(NULL)
options(warn = 1)

outdir <- normalizePath(file.path(tempdir(), "golden-out"), winslash = "/", mustWork = FALSE)
unlink(outdir, recursive = TRUE)
dir.create(outdir, recursive = TRUE)

# ---- plain-data snapshot ----------------------------------------------------
# Run-specific noise is masked: the temporary output directory, timestamps
# (also inside names) and `created_at`-like fields.
ts_pattern <- "[0-9]{4}-[0-9]{2}-[0-9]{2}[ T_][0-9]{2}[:-]?[0-9]{2}[:-]?[0-9]{2}([.][0-9]+)?|[0-9]{8}[_-]?[0-9]{4,6}"
volatile_names <- c("created_at", "timestamp", "run_time", "elapsed", "date", "time_stamp", "session_info")
pkg_norm <- gsub("\\\\", "/", normalizePath(pkg_dir, winslash = "/", mustWork = FALSE))
mask_chr <- function(x) {
  x <- gsub(outdir, "<OUT>", x, fixed = TRUE)
  x <- gsub(pkg_norm, "<PKG>", x, fixed = TRUE)
  x <- gsub(gsub("\\\\", "/", tempdir()), "<TMP>", gsub("\\\\", "/", x), fixed = TRUE)
  gsub(ts_pattern, "<TS>", x)
}
mask_names <- function(x) {
  if (!is.null(names(x))) names(x) <- mask_chr(names(x))
  x
}
snap <- function(x, depth = 0) {
  if (depth > 12) return("<deep>")
  if (is.null(x)) return(NULL)
  if (inherits(x, c("POSIXt", "Date", "difftime", "proc_time"))) return("<TIME>")
  if (inherits(x, "HCoCenaExperiment")) {
    exps <- MultiAssayExperiment::experiments(x@mae)
    return(list(
      layers = lapply(as.list(exps), function(se) list(
        assays = lapply(as.list(SummarizedExperiment::assays(se)), as.matrix),
        colData = as.data.frame(SummarizedExperiment::colData(se)),
        rowData = as.data.frame(SummarizedExperiment::rowData(se))
      )),
      config = list(paths = snap(x@config@paths, depth + 1), global = snap(x@config@global, depth + 1),
                    layer = snap(x@config@layer, depth + 1)),
      layer_results = snap(as.list(x@layer_results), depth + 1),
      integration = list(graph = snap(x@integration@graph, depth + 1),
                         gfc = snap(x@integration@gfc, depth + 1),
                         cluster = snap(as.list(x@integration@cluster), depth + 1)),
      satellite = snap(as.list(x@satellite), depth + 1)
    ))
  }
  if (inherits(x, "igraph")) {
    el <- igraph::as_data_frame(x, what = "edges")
    vx <- igraph::as_data_frame(x, what = "vertices")
    if (nrow(el)) {
      a <- pmin(el$from, el$to); b <- pmax(el$from, el$to); el$from <- a; el$to <- b
      el <- el[do.call(order, unname(as.list(el))), , drop = FALSE]
      rownames(el) <- NULL
    }
    return(list(edges = el, vertices = vx))
  }
  if (inherits(x, c("ggplot", "gg", "grob", "gtable", "gTree", "htmlwidget", "Heatmap",
                    "HeatmapList", "recordedplot", "trellis", "ComplexHeatmap"))) {
    return(paste0("<", class(x)[[1]], ">"))
  }
  if (is.function(x) || is.environment(x)) return(paste0("<", class(x)[[1]], ">"))
  if (methods::is(x, "DataFrame")) x <- as.data.frame(x)
  if (methods::is(x, "SimpleList") || methods::is(x, "List")) x <- as.list(x)
  if (methods::is(x, "dist")) x <- as.matrix(x)
  if (is.data.frame(x)) {
    x <- x[, !(names(x) %in% volatile_names), drop = FALSE]
    x[] <- lapply(x, function(col) {
      if (is.list(col)) snap(col, depth + 1)
      else if (inherits(col, c("POSIXt", "Date"))) rep("<TIME>", length(col))
      else if (is.character(col)) mask_chr(col)
      else if (is.factor(col)) factor(mask_chr(as.character(col)))
      else col
    })
    rownames(x) <- mask_chr(rownames(x))
    return(mask_names(x))
  }
  if (is.list(x)) {
    x <- x[!(names(x) %in% volatile_names) | is.null(names(x))]
    return(mask_names(lapply(x, snap, depth = depth + 1)))
  }
  if (isS4(x)) {
    sl <- methods::slotNames(x)
    return(stats::setNames(lapply(sl, function(s) snap(methods::slot(x, s), depth + 1)), sl))
  }
  if (is.character(x)) return(mask_names(stats::setNames(mask_chr(x), names(x))))
  if (is.matrix(x)) dimnames(x) <- lapply(dimnames(x), function(d) if (is.null(d)) d else mask_chr(d))
  mask_names(x)
}

steps <- list()
hc <- NULL
step <- function(name, expr) {
  set.seed(1)
  t_start <- Sys.time()
  msgs <- character(0)
  res <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(list(message = conditionMessage(e)), class = "golden_error")),
    warning = function(w) { msgs <<- c(msgs, paste("W:", conditionMessage(w))); invokeRestart("muffleWarning") }
  )
  rec <- list(error = NULL, value = NULL, hc = NULL, warnings = msgs)
  if (inherits(res, "golden_error")) {
    rec$error <- res$message
  } else if (inherits(res, "HCoCenaExperiment")) {
    hc <<- res
  } else {
    rec$value <- snap(res)
  }
  rec$hc <- if (!is.null(hc)) snap(hc) else NULL
  steps[[name]] <<- rec
  cat(sprintf("%-40s %s\n", name, if (is.null(rec$error)) "ok" else paste("ERROR:", rec$error)))
  if (identical(name, Sys.getenv("GOLDEN_STOP_AFTER"))) {
    saveRDS(list(steps = steps, files = character(0), partial = TRUE), out_file)
    cat("stopped after", name, "\n")
    quit(save = "no")
  }
  invisible(NULL)
}

extdir <- system.file("extdata", package = "hcocena")
gmt <- file.path(extdir, "toy_celltype_markers.gmt")

# ---- main pipeline -----------------------------------------------------------
step("init", hc_init())
step("set_paths", hc_set_paths(hc, dir_count_data = paste0(extdir, "/"), dir_annotation = paste0(extdir, "/"),
                               dir_reference_files = paste0(extdir, "/"), dir_output = outdir))
step("init_save_folder", hc_init_save_folder(hc, name = "golden"))
step("define_layers", hc_define_layers(hc, data_sets = list(
  Layer1 = c("toy_layer1_counts.tsv", "toy_layer1_anno.tsv"),
  Layer2 = c("toy_layer2_counts.tsv", "toy_layer2_anno.tsv"))))
step("read_data", hc_read_data(hc, sep_counts = "\t", sep_anno = "\t", gene_symbol_col = "SYMBOL",
                               sample_col = "SampleID", count_has_rn = FALSE, anno_has_rn = FALSE,
                               auto_setup_output = FALSE))
step("global_settings", hc_set_global_settings(hc, organism = "human", control_keyword = "control",
                                                variable_of_interest = "group", min_nodes_number_for_network = 1,
                                                min_nodes_number_for_cluster = 1, range_GFC = 2,
                                                layout_algorithm = "layout_with_stress", data_in_log = FALSE))
step("layer_settings", hc_set_layer_settings(hc, top_var = c(40, 40), min_corr = c(0.5, 0.5),
                                              range_cutoff_length = c(50, 50),
                                              print_distribution_plots = c(FALSE, FALSE)))
step("suggest_topvar", hc_suggest_topvar(hc))
step("sample_distributions", hc_plot_sample_distributions(hc, plot = FALSE))
step("part1", hc_run_expression_analysis_1(hc, corr_method = "pearson"))
step("set_cutoff", hc_set_cutoff(hc, auto = TRUE))
step("tune_cutoff", hc_tune_cutoff(hc, apply = FALSE, verbose = FALSE))
step("plot_cutoffs", hc_plot_cutoffs(hc, interactive = FALSE))
step("plot_deg_dist", hc_plot_deg_dist(hc))
step("part2", hc_run_expression_analysis_2(hc, plot_HM = FALSE))
step("integrate", hc_build_integrated_network(hc, mode = "u", multi_edges = "min"))
step("cluster", hc_cluster_calculation(hc, cluster_algo = "cluster_leiden", no_of_iterations = 5, resolution = 1))
step("tune_resolution", hc_tune_resolution(hc, apply = FALSE, verbose = FALSE))
step("heatmap", hc_plot_cluster_heatmap(hc, file_name = FALSE))
step("gene_to_cluster", hc_gene_to_cluster(hc))
step("export_clusters", hc_export_clusters(hc))
step("heatmap_view", hc_plot_cluster_heatmap_view(hc, modules = hc_satellite(hc, "module_gene_list")$module[1], file_name = FALSE))
step("change_grouping", hc_change_grouping_parameter(hc, group_by = "batch"))
step("change_grouping_back", hc_change_grouping_parameter(hc, group_by = "group"))
step("col_anno_cat", hc_col_anno_categorical(hc, variables = c("batch", "batch"), variable_label = "batch"))
step("col_anno_num", hc_col_anno_numerical(hc, variables = c("age", "age"), variable_label = "age"))
step("integrated_network", hc_plot_integrated_network(hc, save = FALSE))
step("gfc_network", hc_plot_gfc_network(hc))
step("highlight_geneset", hc_highlight_geneset(hc, gene_set = c("CD3D", "CD3E", "CD19"), name = "set", plot = FALSE, save = FALSE))
step("colour_single_cluster", hc_colour_single_cluster(hc, cluster = hc_gene_to_cluster(hc)$color[1]))
step("visualize_gene_expression", hc_visualize_gene_expression(hc, genes = c("CD3D", "CD19", "CD14"), save = FALSE))
step("pca", hc_pca(hc))
step("pca_algo_compare", hc_pca_algo_compare(hc))
step("algo_alluvial", hc_algo_alluvial(hc))
step("meta_plot", hc_meta_plot(hc, set = 1, group_col = "group", meta_col = "batch", type = "abs"))
step("meta_corr_num", hc_meta_correlation_num(hc, set = 1, meta = "age"))
step("meta_corr_cat", hc_meta_correlation_cat(hc, set = 1, meta = "batch"))
step("enrichment", hc_functional_enrichment(hc, gene_sets = character(0), custom_gmt_files = c(CellTypes = gmt),
                                             universe = "network"))
step("enrichment_panels", hc_plot_enrichment_panels(hc))
step("user_profiling", hc_user_specific_cluster_profiling(hc, enrichment_keys = c("T cells")))
step("module_significance", hc_module_condition_significance(hc, condition_col = "group", run_limma = TRUE,
                                                              standardize_modules = TRUE, export_excel = FALSE))
step("module_significance_lmm", hc_module_condition_significance(hc, condition_col = "group", donor_col = "donor",
                                                                  run_lmm = TRUE, export_excel = FALSE,
                                                                  slot_name = "mcs_lmm"))
step("gfc_tables", hc_module_gfc_tables(hc, export_xlsx = FALSE))
step("find_hubs", hc_find_hubs(hc, top = 5, plot = FALSE, save = FALSE))
step("module_scores", hc_get_module_scores(hc, save = FALSE))
step("check_tf", hc_check_tf(hc, TF = "CD3D"))
step("upstream", hc_upstream_inference(hc, resources = "TF", tf_resource = "dorothea", plot = FALSE,
                                       save_pdf = FALSE, min_overlap = 1))
step("knowledge_network", hc_plot_enrichment_upstream_network(hc, show_plot = FALSE, save_pdf = FALSE))
step("celltype_annotation_gmt", hc_celltype_annotation(hc, databases = character(0), custom_gmt_files = c(CellTypes = gmt),
                                                       export_excel = FALSE, plot_heatmap = FALSE))
step("celltype_activity_gmt", hc_celltype_activity_decoupler(hc, databases = character(0), custom_gmt_files = c(CellTypes = gmt),
                                                             export_excel = FALSE, plot_heatmap = FALSE))
step("regroup_samples", hc_regroup_samples(hc, layer = 1, k = 3, apply = FALSE, silent = TRUE))
step("cut_hclust", hc_cut_hclust(hc, set = 1, k = 3, save = FALSE))
step("merge_clusters", hc_merge_clusters(hc, k = 3, save = FALSE, verbose = FALSE))
step("split_modules", hc_split_modules(hc, modules = 1, no_of_iterations = 3, verbose = FALSE))
step("unsplit_modules", hc_unsplit_modules(hc, verbose = FALSE))
step("update_clustering", hc_update_clustering_algorithm(hc, new_algo = "cluster_louvain"))
step("write_session_info", hc_write_session_info(hc))

# ---- longitudinal ------------------------------------------------------------
step("long_module_means", hc_longitudinal_module_means(hc, donor_col = "donor", time_col = "timepoint", layer = 1))
step("long_step1", hc_longitudinal_step1_module_donor(hc, donor_col = "donor", time_col = "timepoint", layer = 1,
                                                      time_levels = c("T1", "T2"), k = 2, cap_runs = 5, impute = FALSE))
step("long_step2", hc_longitudinal_step2_meta_clustering(hc, compute_umap = FALSE))
step("long_step3", hc_longitudinal_step3_meta_module_trajectories(hc))
step("long_direct", hc_longitudinal_workflow_direct(hc, donor_col = "donor", time_col = "timepoint", layer = 1,
                                                    time_levels = c("T1", "T2"), k = 2, cap_runs = 5, impute = FALSE, output_slot = "long_direct"))

files <- sort(mask_chr(list.files(outdir, recursive = TRUE)))
saveRDS(list(steps = steps, files = files, version = as.character(utils::packageVersion("hcocena"))), out_file)
cat("saved", out_file, "with", length(steps), "steps and", length(files), "output files\n")
