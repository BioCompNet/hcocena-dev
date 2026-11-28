# Deparsed source of an internal function together with its helpers (all
# namespace functions whose name matches `helper_pattern`), for tests that
# check how a step is implemented.
hc_test_source <- function(fun, helper_pattern = NULL) {
    ns <- asNamespace("hcocena")
    funs <- fun
    if (!is.null(helper_pattern)) {
        funs <- c(funs, grep(helper_pattern, ls(ns, all.names = TRUE), value = TRUE))
    }
    paste(unlist(lapply(unique(funs), function(f) deparse(get(f, envir = ns)))), collapse = "\n")
}

# Source file as one string with line breaks and indentation collapsed, so
# that pattern checks do not depend on how calls are wrapped.
hc_read_flat_source <- function(path) {
    x <- paste(readLines(path, warn = FALSE), collapse = "\n")
    x <- gsub("\\s+", " ", x)
    x <- gsub("\\( ", "(", x)
    x <- gsub(" \\)", ")", x)
    gsub(",\\)", ")", x)
}
