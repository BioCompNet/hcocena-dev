## Output paths without a trailing slash, saveRDS() of the object after part 2
## and the clone step inside a function argument `hc`.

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

test_that("the module heatmap can be drawn inside a function argument `hc`", {
    # .hc_safe_deep_clone() read every `hc` of the calling frames and failed
    # with "promise already under evaluation" on the argument of keep().
    hc <- hc_example_data("clustered")
    keep <- function(hc) hc
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_s4_class(
        keep(suppressMessages(hc_plot_cluster_heatmap(hc, file_name = FALSE))),
        "HCoCenaExperiment"
    )
})
