## Fixes from an integrated RNA-seq + metabolomics network (genes and
## metabolites as nodes of one layer): the automatic cutoff, output paths
## without a trailing slash, feature names with commas and saveRDS() of the
## object after part 2.

stats_table <- function(cutoff, r2, edges, nodes, networks) {
    out <- data.frame(
        R.squared = r2, no_edges = edges, no_nodes = nodes,
        no_of_networks = networks
    )
    rownames(out) <- cutoff
    out
}

test_that("the optimal cutoff is not simply the lowest cutoff of a dense network", {
    # Dense data: one connected network at every low cutoff, the scale-free fit
    # improves with the cutoff. The size terms of the score used to win and
    # returned the lowest cutoff, a network without module structure.
    cs <- stats_table(
        cutoff = c(0.70, 0.75, 0.80, 0.85, 0.90, 0.95),
        r2 = c(0.70, 0.75, 0.80, 0.86, 0.90, 0.88),
        edges = c(300000, 150000, 60000, 20000, 8000, 2000),
        nodes = c(4700, 3800, 2800, 1900, 1300, 500),
        networks = c(1, 1, 1, 1, 1, 3)
    )
    expect_no_warning(chosen <- hcocena:::.hc_select_optimal_cutoff(cs))
    expect_equal(chosen, 0.85)
})

test_that("a tiny network with a high R2 does not set the reference fit", {
    cs <- stats_table(
        cutoff = c(0.70, 0.80, 0.90, 0.95),
        r2 = c(0.70, 0.85, 0.88, 0.99),
        edges = c(100000, 30000, 5000, 20),
        nodes = c(4000, 2500, 900, 15),
        networks = c(1, 1, 1, 1)
    )
    expect_equal(hcocena:::.hc_select_optimal_cutoff(cs), 0.80)
})

test_that("a choice at the lowest cutoff tested gives a warning", {
    cs <- stats_table(
        cutoff = c(0.70, 0.80, 0.90),
        r2 = c(0.90, 0.90, 0.90),
        edges = c(9000, 5000, 1000),
        nodes = c(2000, 1500, 600),
        networks = c(1, 1, 2)
    )
    expect_warning(
        chosen <- hcocena:::.hc_select_optimal_cutoff(cs),
        "lowest cutoff tested"
    )
    expect_equal(chosen, 0.70)
})

test_that("hc_set_paths stores directories with a trailing slash", {
    out <- file.path(tempdir(), "hc_paths_no_slash")
    hc <- hc_set_paths(hc_init(), dir_reference_files = tempdir(), dir_output = out)
    legacy <- hcocena:::as_hcobject(hc)
    expect_identical(legacy$working_directory$dir_output, paste0(gsub("\\\\", "/", out), "/"))
    expect_true(grepl("/$", legacy$working_directory$dir_reference_files))
    expect_identical(legacy$working_directory$dir_count_data, FALSE)
    expect_identical(legacy$working_directory$dir_annotation, FALSE)

    # The legacy writers combine dir_output and save_folder with paste0(); the
    # result has to lie inside dir_output, not next to it.
    hc <- suppressMessages(hc_init_save_folder(hc, name = "run1"))
    legacy <- hcocena:::as_hcobject(hc)
    target <- paste0(
        legacy$working_directory$dir_output,
        legacy$global_settings$save_folder
    )
    expect_identical(normalizePath(target, winslash = "/"), normalizePath(file.path(out, "run1"), winslash = "/"))
    expect_false(dir.exists(paste0(out, "run1")))
    unlink(out, recursive = TRUE, force = TRUE)
})

test_that("feature names with a comma are rejected when the layers are defined", {
    set.seed(1)
    x <- matrix(rnorm(40), nrow = 10,
                dimnames = list(c(paste0("g", 1:8), "MET_1,2-dipalmitoyl-GPC", "MET_N,N-dimethylglycine"),
                                paste0("s", 1:4)))
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(expr = x),
        colData = S4Vectors::DataFrame(group = c("a", "a", "b", "b"), row.names = colnames(x))
    )
    expect_error(
        hc_define_layers(hc_init(), data_sets = list(RNA_MET = se)),
        "2 feature name\\(s\\) of layer `RNA_MET` contain a comma"
    )

    rownames(se) <- gsub(",", ";", rownames(se), fixed = TRUE)
    expect_no_error(hc_define_layers(hc_init(), data_sets = list(RNA_MET = se)))
})

test_that("the stored heatmap of part 2 keeps no function frame", {
    # ComplexHeatmap keeps parent.frame() of Heatmap(). Stored in the object,
    # that frame made saveRDS() fail with "evaluation nested too deeply" on a
    # network of 1,300 nodes: BiocGenerics::saveRDS() walks every environment
    # in the object (containsOutOfMemoryData()), and one that leads back to
    # the object loops.
    hc <- hc_example_data("after_part1")
    hc <- suppressMessages(hc_run_expression_analysis_2(hc, plot_HM = FALSE))
    for (lr in as.list(hc@layer_results)) {
        ht <- as.list(lr@part2)[["heatmap_out"]][["heatmap"]]
        expect_s4_class(ht, "Heatmap")
        env <- ht@heatmap_param$calling_env
        expect_length(ls(env, all.names = TRUE), 0)
        expect_identical(parent.env(env), baseenv())
        grDevices::pdf(NULL)
        expect_no_error(ComplexHeatmap::draw(ht))
        grDevices::dev.off()
    }
    # as at top level of a user script: the object sits in the global
    # environment while it is saved
    assign(".hc_test_saverds_obj", hc, envir = globalenv())
    on.exit(
        rm(".hc_test_saverds_obj", envir = globalenv()),
        add = TRUE
    )
    tf <- tempfile(fileext = ".rds")
    on.exit(unlink(tf), add = TRUE)
    expect_false(BiocGenerics::containsOutOfMemoryData(hc))
    expect_no_error(BiocGenerics::saveRDS(hc, tf))
    expect_s4_class(readRDS(tf), "HCoCenaExperiment")
})
