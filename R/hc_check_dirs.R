#' Fixes Directories
#'
#' Iteratively calls fix_dir() on the provided working directory paths to fix
#' them if necessary or throw an error if they are invalid.
#' @param create_output_dir Boolean. If TRUE and `dir_output` does not exist, it
#'   will be created.
