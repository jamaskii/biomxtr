#' Read a BioMXt (.bmxt) file
#'
#' `read_bmxt()` reads a `.bmxt` file written by [save_bmxt()], `biomxt-cli`,
#' or `libbiomxt` into a dense R matrix.
#'
#' The returned matrix type follows the data type stored in the file:
#' `int16` and `int32` become integer matrices; `int64`, `float32`, and
#' `float64` become double matrices. `int64` values that cannot be represented
#' exactly as a double (beyond `+/- 2^53`) are rounded and trigger a warning.
#' Non-finite floating-point values (`NA`/`NaN`/`Inf`) are preserved. Because R
#' reserves the minimum 32-bit integer for `NA_integer_`, an `int32` value of
#' `-2147483648` is read back as `NA_integer_`.
#'
#' `rows` and `cols` restrict reading to a subset of rows/columns. Only the
#' blocks intersecting the selection are decompressed. Selections may be
#' positive 1-based integer indices or character names; repeated selections are
#' allowed and appear repeatedly in the result. Duplicate names in the file
#' resolve to their first occurrence, consistent with `libbiomxt`.
#'
#' @param file Path to the input `.bmxt` file.
#' @param rows Optional row selection: `NULL` (all rows), a positive integer
#'   vector (1-based indices), or a character vector of row names.
#' @param cols Optional column selection: `NULL` (all columns), a positive
#'   integer vector (1-based indices), or a character vector of column names.
#' @param verbose If `TRUE`, print progress for each block row read.
#'
#' @return A matrix with `dimnames` taken from the file (subset to `rows`/
#'   `cols` when given).
#' @examples
#' m <- matrix(1:6, nrow = 2, dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
#' f <- tempfile(fileext = ".bmxt")
#' save_bmxt(m, f)
#' read_bmxt(f)
#' read_bmxt(f, rows = "r2", cols = c("c3", "c1"))
#' unlink(f)
#' @export
read_bmxt <- function(file, rows = NULL, cols = NULL, verbose = FALSE) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
    stop("`file` must be a non-empty character string.", call. = FALSE)
  }
  file <- path.expand(file)
  if (dir.exists(file)) {
    stop("`file` points to a directory: ", file, call. = FALSE)
  }
  if (!file.exists(file)) {
    stop("File does not exist: ", file, call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("`verbose` must be TRUE or FALSE.", call. = FALSE)
  }
  res <- cpp_read_bmxt(file, rows, cols, verbose)
  if (res$lossy_int64 > 0) {
    warning(
      sprintf(
        "%s int64 value(s) cannot be represented exactly as a double (beyond 2^53) and were rounded.",
        format(res$lossy_int64, scientific = FALSE)
      ),
      call. = FALSE
    )
  }
  res$matrix
}
