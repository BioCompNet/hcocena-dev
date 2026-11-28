#' Function That Reads Gene Expression Matrices
#'
#' Reads in the gene expression data from a matrix format. Files can be provided
#' in most common file formats (.txt, .csv).
#'  Rows must correspond to genes, columns must correspond to samples.
#' @param file A string defining the file path.
#' @param rown A Boolean. Whether or not the file has rownames. Default is TRUE.
#' @param sep The separator of the file. Default is "\t" for tab separated
#'   files.
#' @param gene_symbol_col A String. Name of the column that contains the gene
#'   symbols.
#' @noRd
# function to read expression files:
read_expression_data <- function(
    file,
    rown = TRUE,
    sep = "\t",
    gene_symbol_col
) {
    if (rown) {
        expression_data <- utils::read.table(
            file = file, row.names = 1,
            stringsAsFactors = FALSE,
            sep = sep,
            check.names = FALSE,
            header = TRUE,
            quote = ""
        )
    } else {
        expression_data <- utils::read.table(
            file = file,
            stringsAsFactors = FALSE,
            sep = sep,
            check.names = FALSE,
            header = TRUE,
            quote = ""
        )
    }
    expression_data <- make_rownames_unique(
        counts = expression_data,
        gene_symbol_col = gene_symbol_col
    )

    return(expression_data)
}

#' Remove Rows With Duplicate Rownames
#'
#' The function removes all duplicate genes and only keeps the first occurance.
#' It also drops all non-numeric columns.
#' @param counts The count matrix.
#' @param gene_symbol_col A String. Name of the column that contains the gene
#'   symbols.
#' @noRd
make_rownames_unique <- function(counts, gene_symbol_col) {
    counts <- counts[!base::duplicated(counts[gene_symbol_col]), ] %>%
        tibble::remove_rownames() %>%
        tibble::column_to_rownames(., gene_symbol_col)

    # remove all non-numeric columns (description, gene id, etc.):
    for (x in base::colnames(counts)) {
        if (!base::is.numeric(counts[[x]])) {
            counts[[x]] <- NULL
        }
    }

    if (base::ncol(counts) == 0) {
        warning(
            "All columns were deleted when removing non-numeric columns. ",
            "Please check the data type of your expression values.",
            call. = FALSE
        )
    }

    return(counts)
}

#' Function That Reads The Annotation File
#'
#' Reads in the annotation data from a matrix format. Files can be provided in
#' most common file formats (.txt, .csv).
#'  Rows must correspond to samples, columns must correspond to meta information
#'  categories.
#'  Transforms all columns to factors.
#' @param file A string defining the file path.
#' @param rown A Boolean. Whether or not the file has rownames. Default is TRUE.
#' @param sep The separator of the file. Default is "\t" for tab separated
#'   files.
#' @param sample_col A String. Name of the column that contains the sample IDs.
#' @noRd
read_anno <- function(file, rown = TRUE, sep = "\t", sample_col) {
    if (rown) {
        anno <- utils::read.table(
            file = file, row.names = 1,
            stringsAsFactors = FALSE,
            sep = sep,
            check.names = TRUE,
            header = TRUE
        )
    } else {
        anno <- utils::read.table(
            file = file,
            stringsAsFactors = FALSE,
            sep = sep,
            check.names = TRUE,
            header = TRUE
        )
    }
    base::rownames(anno) <- dplyr::pull(anno, sample_col)

    anno[] <- base::lapply(anno, base::factor)

    return(anno)
}
