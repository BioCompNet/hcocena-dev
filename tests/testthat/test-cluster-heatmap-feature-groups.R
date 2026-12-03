## Composition of the modules by feature type (e.g. genes and metabolites in
## one network), drawn next to the module boxes of the module heatmap.

test_that("feature groups are checked", {
    chk <- hcocena:::.hc_hm_check_feature_groups
    expect_null(chk(NULL))
    expect_error(chk(c("gene", "metabolite")), "named character vector")
    expect_error(chk(c(a = "gene", a = "metabolite")), "more than once")
    expect_error(
        chk(c(a = "gene", b = "metabolite"), c(gene = "red")),
        "colour for each of: gene, metabolite"
    )
    expect_error(chk(c(a = "gene"), c(gene = "no_colour")), "invalid colours")

    fg <- chk(factor(
        c(a = "gene", b = "metabolite"),
        levels = c("metabolite", "gene")
    ))
    expect_identical(fg$levels, c("metabolite", "gene"))
    expect_identical(names(fg$colors), c("metabolite", "gene"))
    expect_identical(fg$label, "feature type")
})

test_that("module members are counted per feature group", {
    fg <- hcocena:::.hc_hm_check_feature_groups(
        c(a = "gene", b = "metabolite", c = "gene", d = "gene")
    )
    entry <- hcocena:::.hc_hm_feature_group_entry(
        fg,
        cluster_gene_map = list(red = c("a", "b", "c"), blue = c("d", "e")),
        clusters = c("blue", "red")
    )
    expect_identical(entry$kind, "feature_groups")
    # "e" has no group
    expect_equal(
        entry$mat,
        matrix(
            c(1, 2, 0, 1, 1, 0),
            nrow = 2,
            dimnames = list(
                c("blue", "red"),
                c("gene", "metabolite", "no group")
            )
        )
    )
    expect_identical(entry$colors[[3]], "#BDBDBD")
    expect_error(
        hcocena:::.hc_hm_feature_group_entry(
            fg,
            cluster_gene_map = list(red = c("x", "y")),
            clusters = "red"
        ),
        "None of the module members"
    )
})

test_that("the module heatmap shows the feature groups next to the modules", {
    hc <- hc_example_data("clustered")
    nodes <- igraph::V(hc_graph(hc))$name
    type <- stats::setNames(
        ifelse(seq_along(nodes) %% 5 == 0, "metabolite", "gene"),
        nodes
    )
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    right_annos <- function(obj) {
        ht <- as.list(obj@integration@cluster)[["heatmap_cluster_raw"]]
        if (inherits(ht, "HeatmapList")) {
            ht <- ht@ht_list[[1]]
        }
        ht@right_annotation@anno_list
    }

    hc2 <- suppressMessages(hc_plot_cluster_heatmap(
        hc,
        file_name = FALSE,
        feature_groups = type,
        feature_group_label = "omics"
    ))
    annos <- right_annos(hc2)
    expect_identical(names(annos)[1:3], c("modules", "# features", "omics"))

    counts <- annos[["omics"]]@fun@var_env$value
    skip_if(is.null(counts), "ComplexHeatmap keeps the bar values elsewhere.")
    info <- as.data.frame(as.list(hc2@integration@cluster)[["cluster_information"]])
    expected <- t(vapply(seq_len(nrow(info)), function(i) {
        members <- trimws(strsplit(info$gene_n[[i]], ",", fixed = TRUE)[[1]])
        as.numeric(table(factor(type[members], levels = c("gene", "metabolite"))))
    }, numeric(2)))
    expect_equal(unname(counts), expected)
    expect_equal(unname(rowSums(counts)), as.numeric(info$gene_no))

    # without feature groups the heatmap stays as it was
    plain <- names(right_annos(suppressMessages(
        hc_plot_cluster_heatmap(hc, file_name = FALSE)
    )))
    expect_true("# genes" %in% plain)
    expect_false(any(c("# features", "omics") %in% plain))

    expect_error(
        hc_plot_cluster_heatmap(
            hc,
            file_name = FALSE,
            feature_groups = c("gene", "metabolite")
        ),
        "named character vector"
    )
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
