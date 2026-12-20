## Reading and writing clone annotation tables ---------------------------

.clonal_infer_sep <- function(file, sep, default = "\t") {
    if (!is.null(sep)) {
        return(sep)
    }
    if (is.character(file) && length(file) == 1L && nzchar(file) &&
        grepl("\\.csv$", file, ignore.case = TRUE)) {
        return(",")
    }
    default
}

#' Read a clone annotation table
#'
#' Reads a delimited text file containing clone-level or tip-level
#' annotation (for example Change-O `data.tab`, an AIRR rearrangement TSV,
#' or any table with clone/sequence annotation columns) into a data frame.
#' No particular columns are required.
#'
#' @param file a path to a delimited text file, or a connection.
#' @param sep the field separator. When `NULL` (the default), `","` is used
#'   for `.csv` files (case-insensitive) and `"\t"` otherwise.
#' @param ... further arguments passed to [utils::read.table()].
#' @return a data frame.
#' @export
#' @examples
#' f <- tempfile(fileext = ".tsv")
#' x <- data.frame(clone_id = c("c1", "c2"), size = c(2L, 1L))
#' write_clonal(x, f)
#' read_clonal(f)
read_clonal <- function(file, sep = NULL, ...) {
    if (is.character(file)) {
        if (length(file) != 1L || !nzchar(file)) {
            stop("`file` must be a single non-empty path or a connection",
                 call. = FALSE)
        }
        if (!file.exists(file)) {
            stop("file does not exist: ", file, call. = FALSE)
        }
    } else if (!inherits(file, "connection")) {
        stop("`file` must be a file path or a connection", call. = FALSE)
    }
    sep <- .clonal_infer_sep(file, sep, default = "\t")
    dots <- list(...)
    defaults <- list(header = TRUE,
                     stringsAsFactors = FALSE,
                     check.names = FALSE,
                     comment.char = "",
                     quote = if (identical(sep, ",")) "\"" else "")
    missing_defaults <- defaults[setdiff(names(defaults), names(dots))]
    args <- c(list(file = file, sep = sep), dots, missing_defaults)
    do.call(utils::read.table, args)
}

#' Write a clone annotation table
#'
#' Writes a data frame of clone-level or tip-level annotation to a
#' delimited text file.
#'
#' @param x a data frame.
#' @param file a path to write to, or `""` (the default) to write to the
#'   console.
#' @param sep the field separator. When `NULL` (the default), `","` is used
#'   for `.csv` files (case-insensitive) and `"\t"` otherwise (including
#'   `file = ""`).
#' @param ... further arguments passed to [utils::write.table()].
#' @return invisibly, `file`.
#' @export
#' @examples
#' f <- tempfile(fileext = ".csv")
#' x <- data.frame(clone_id = c("c1", "c2"), size = c(2L, 1L))
#' write_clonal(x, f)
#' read_clonal(f)
write_clonal <- function(x, file = "", sep = NULL, ...) {
    if (!is.data.frame(x)) {
        stop("`x` must be a data frame", call. = FALSE)
    }
    sep <- .clonal_infer_sep(file, sep, default = "\t")
    dots <- list(...)
    defaults <- list(row.names = FALSE,
                     col.names = TRUE,
                     quote = identical(sep, ","))
    missing_defaults <- defaults[setdiff(names(defaults), names(dots))]
    args <- c(list(x = x, file = file, sep = sep), dots, missing_defaults)
    do.call(utils::write.table, args)
    invisible(file)
}
