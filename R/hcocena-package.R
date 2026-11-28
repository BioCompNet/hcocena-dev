#' hcocena: horizontal integration of multiple transcriptomics datasets
#'
#' `hcocena` finds co-expression modules that are shared by several expression
#' datasets ("layers"), for example different cohorts, tissues or platforms.
#' Each layer gets its own gene-gene correlation network with a cutoff chosen
#' from the scale-free fit and the network size; the layer networks are merged
#' into one integrated network, and modules are found on it by consensus
#' Leiden or Louvain clustering. Group fold changes (GFCs) make module
#' expression comparable across layers.
#'
#' The analysis is carried in an [HCoCenaExperiment][HCoCenaClasses] that holds
#' the expression data of all layers (a `MultiAssayExperiment`), the settings
#' and every result.
#'
#' @section Main workflow:
#' \enumerate{
#'   \item Set up the object: [hc_init()], [hc_set_paths()],
#'     [hc_define_layers()], [hc_read_data()], [hc_set_global_settings()],
#'     [hc_set_layer_settings()].
#'   \item Per-layer networks: [hc_run_expression_analysis_1()],
#'     [hc_set_cutoff()] (or [hc_tune_cutoff()]), [hc_plot_cutoffs()],
#'     [hc_run_expression_analysis_2()].
#'   \item Integration and modules: [hc_build_integrated_network()],
#'     [hc_cluster_calculation()], [hc_plot_cluster_heatmap()].
#' }
#'
#' @section Downstream analysis:
#' \itemize{
#'   \item Functional annotation: [hc_functional_enrichment()],
#'     [hc_celltype_annotation()], [hc_upstream_inference()],
#'     [hc_plot_enrichment_upstream_network()], [hc_llm_enrichment()].
#'   \item Modules and samples: [hc_module_condition_significance()],
#'     [hc_get_module_scores()], [hc_find_hubs()], [hc_module_gfc_tables()],
#'     [hc_split_modules()], [hc_regroup_samples()].
#'   \item Longitudinal designs: [hc_longitudinal_workflow_direct()].
#'   \item Export: [hc_export_to_cytoscape()], [hc_gene_to_cluster()].
#' }
#'
#' @section Accessing results:
#' [hc_mae()], [hc_global_settings()], [hc_layer_settings()], [hc_graph()],
#' [hc_clusters()], [hc_gene_to_cluster()] and [hc_satellite()] for the
#' results of the downstream functions.
#'
#' @section Getting started:
#' The vignette runs the whole analysis on bundled toy data:
#' `vignette("hcocena-s4-workflow", package = "hcocena")`.
#' [hc_example_data()] returns the toy object at several stages.
#'
#' @references
#' Oestreich M, Holsten L, Agrawal S, Dahm K, Koch P, Jin H, Becker M, Ulas T
#' (2022). hCoCena: horizontal integration and analysis of transcriptomics
#' datasets. Bioinformatics 38(20):4727-4734.
#' \doi{10.1093/bioinformatics/btac589}
#'
#' Holsten L, Dahm K, Oestreich M, Becker M, Ulas T (2024). hCoCena: A toolbox
#' for network-based co-expression analysis and horizontal integration of
#' transcriptomic datasets. STAR Protocols 5(1):102922.
#' \doi{10.1016/j.xpro.2024.102922}
#' @keywords internal
"_PACKAGE"
