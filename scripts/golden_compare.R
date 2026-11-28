#!/usr/bin/env Rscript
# Compare two snapshots written by scripts/golden_regression.R.
# Usage: Rscript scripts/golden_compare.R <reference.rds> <new.rds>
# Exit status 1 if any step differs (results, errors or output file list).

args <- commandArgs(trailingOnly = TRUE)
ref <- readRDS(args[[1]])
new <- readRDS(args[[2]])

# Run-to-run noise not masked by the snapshot itself (date of the resource download).
drop_volatile <- function(x) {
  if (!is.list(x) || is.data.frame(x)) return(x)
  keep <- is.null(names(x)) | !(names(x) %in% "resource_date")
  lapply(x[keep], drop_volatile)
}

n_diff <- 0
report <- function(step, what, detail) {
  n_diff <<- n_diff + 1
  cat(sprintf("DIFF %-32s %-8s %s\n", step, what, paste(utils::head(detail, 5), collapse = " | ")))
}

step_names <- if (isTRUE(new$partial)) names(new$steps) else union(names(ref$steps), names(new$steps))
for (nm in step_names) {
  a <- ref$steps[[nm]]
  b <- new$steps[[nm]]
  if (is.null(a) || is.null(b)) {
    report(nm, "missing", if (is.null(a)) "not in reference" else "not in new run")
    next
  }
  if (!identical(a$error, b$error)) report(nm, "error", c(a$error %||% "<none>", b$error %||% "<none>"))
  for (part in c("value", "hc")) {
    a[[part]] <- drop_volatile(a[[part]])
    b[[part]] <- drop_volatile(b[[part]])
    eq <- all.equal(a[[part]], b[[part]], tolerance = 1e-8, check.attributes = TRUE)
    if (!isTRUE(eq)) report(nm, part, eq)
  }
}
if (!isTRUE(new$partial) && !identical(ref$files, new$files)) {
  report("files", "list", c(paste("only ref:", setdiff(ref$files, new$files)),
                             paste("only new:", setdiff(new$files, ref$files))))
}
cat(if (n_diff == 0) "IDENTICAL: all steps match\n" else sprintf("%d difference(s)\n", n_diff))
quit(status = if (n_diff == 0) 0 else 1)
