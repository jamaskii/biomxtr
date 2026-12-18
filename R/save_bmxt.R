#' Save R data to a BioMXt (.bmxt) file
#'
#' `save_bmxt()` packs a matrix-like R object into the BioMXt block-compressed
#' matrix format (`.bmxt`). Supported inputs include dense matrices, data
#' frames with numeric/integer/logical columns, sparse matrices from the
#' Matrix package, and Seurat objects (an assay layer is extracted first).
#'
#' Missing row or column names are generated from the indices (`"1"`, `"2"`,
#' ...). Duplicate names are allowed by the `.bmxt` format; a warning is issued
#' because name-based lookups return the first occurrence.
#'
#' The output is written to a temporary file in the same directory and renamed
#' into place on success. A failed write therefore leaves no partial output and
#' does not destroy an existing file at `file`.
#'
#' Sparse matrices are stored densely inside `.bmxt` blocks: structural zeros
#' become explicit zeros in the compressed blocks. Very large sparse inputs
#' should therefore use an appropriate `dtype` (for example `"float32"` or
#' `"int32"`) to keep the file small.
#'
#' @param x A matrix, data frame, sparse matrix (Matrix package), or Seurat
#'   object.
#' @param file Path to the output `.bmxt` file.
#' @param dtype Data type stored in the file: one of `"int16"`, `"int32"`,
#'   `"int64"`, `"float32"`, `"float64"` (aliases `"float"`, `"double"`,
#'   `"integer"`, `"numeric"`). `NULL` (default) preserves the input storage
#'   type: integer/logical data is stored as `int32`, double data as `float64`.
#'   Explicit integer types require all values to be finite whole numbers
#'   within range; `NA` is not allowed for integer types. Non-finite values
#'   (`NA`/`NaN`/`Inf`) in floating-point types are stored as IEEE-754 values
#'   and trigger a warning.
#' @param algorithm Compression algorithm: `"zstd"` (default), `"gzip"`, or
#'   `"lz4"`.
#' @param block_width Width of each block in cells. Defaults to `512`.
#' @param block_height Height of each block in cells. Defaults to `512`.
#' @param verbose If `TRUE`, print progress for each block row.
#' @param ... Unused; present for S3 method extensibility.
#' @param assay For Seurat objects, the assay to extract. `NULL` uses the
#'   default assay.
#' @param layer For Seurat objects, the layer to extract. `NULL` uses `"data"`
#'   if present, otherwise `"counts"`.
#'
#' @return Invisibly, an object of class `"bmxt_info"`: a list with `file`,
#'   `nrow`, `ncol`, `dtype`, `algorithm`, `block_width`, `block_height`,
#'   `block_count`, and `bytes`.
#' @examples
#' m <- matrix(1:6, nrow = 2, dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
#' f <- tempfile(fileext = ".bmxt")
#' save_bmxt(m, f)
#' unlink(f)
#' @export
save_bmxt <- function(x, file, ...) {
  UseMethod("save_bmxt")
}

#' @rdname save_bmxt
#' @export
save_bmxt.default <- function(x, file, ...) {
  stop(
    "`x` must be a matrix, data frame, sparse Matrix, or Seurat object (got class ",
    paste(class(x), collapse = "/"), ").",
    call. = FALSE
  )
}

#' @rdname save_bmxt
#' @export
save_bmxt.matrix <- function(x, file, dtype = NULL, algorithm = "zstd",
                             block_width = 512L, block_height = 512L,
                             verbose = FALSE, ...) {
  opts <- bmxt_options(dtype, algorithm, block_width, block_height, verbose)
  bmxt_write_dense(x, file, opts)
}

#' @rdname save_bmxt
#' @export
save_bmxt.data.frame <- function(x, file, dtype = NULL, algorithm = "zstd",
                                 block_width = 512L, block_height = 512L,
                                 verbose = FALSE, ...) {
  opts <- bmxt_options(dtype, algorithm, block_width, block_height, verbose)
  bmxt_check_file(file)
  if (ncol(x) == 0L) {
    stop("`x` has no columns.", call. = FALSE)
  }
  col_ok <- vapply(x, function(col) is.numeric(col) || is.logical(col), logical(1))
  if (!all(col_ok)) {
    bad <- names(x)[!col_ok]
    bad_classes <- vapply(
      x[bad],
      function(col) paste(class(col), collapse = "/"),
      character(1)
    )
    stop(
      "All columns of `x` must be numeric, integer, or logical; unsupported column(s): ",
      paste(sprintf("'%s' (%s)", bad, bad_classes), collapse = ", "), ".",
      call. = FALSE
    )
  }
  logical_cols <- which(vapply(x, is.logical, logical(1)))
  for (j in logical_cols) {
    x[[j]] <- as.integer(x[[j]])
  }
  nr <- nrow(x)
  nc <- ncol(x)
  if (is.null(nr) || is.null(nc) || nr < 1L || nc < 1L) {
    stop("`x` must have at least one row and one column.", call. = FALSE)
  }
  rn <- bmxt_resolve_names(rownames(x), nr, "row")
  cn <- bmxt_resolve_names(colnames(x), nc, "column")
  mat <- as.matrix(x)
  dtype_value <- opts$dtype
  if (is.null(dtype_value)) {
    dtype_value <- if (typeof(mat) == "integer") "int32" else "float64"
  }
  bmxt_write_impl(
    mat, file, dtype_value, opts$algorithm, opts$block_width, opts$block_height,
    opts$verbose, rn, cn
  )
}

#' @rdname save_bmxt
#' @export
save_bmxt.Matrix <- function(x, file, dtype = NULL, algorithm = "zstd",
                             block_width = 512L, block_height = 512L,
                             verbose = FALSE, ...) {
  opts <- bmxt_options(dtype, algorithm, block_width, block_height, verbose)
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The Matrix package is required for sparse matrix inputs.", call. = FALSE)
  }
  was_logical <- inherits(x, "lMatrix") || inherits(x, "nMatrix")

  if (!inherits(x, "sparseMatrix")) {
    # Dense Matrix classes (dgeMatrix, dsyMatrix, ...) are handled as dense matrices.
    mat <- as.matrix(x)
    return(bmxt_write_dense(mat, file, opts))
  }

  if (!inherits(x, "dgCMatrix")) {
    x <- methods::as(methods::as(methods::as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
    if (!inherits(x, "dgCMatrix")) {
      x <- methods::as(x, "dgCMatrix")
    }
  }
  bmxt_write_sparse(x, file, opts, was_logical)
}

#' @rdname save_bmxt
#' @export
save_bmxt.Seurat <- function(x, file, assay = NULL, layer = NULL, dtype = NULL,
                             algorithm = "zstd", block_width = 512L,
                             block_height = 512L, verbose = FALSE, ...) {
  opts <- bmxt_options(dtype, algorithm, block_width, block_height, verbose)
  bmxt_check_file(file)
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("The SeuratObject package is required for Seurat inputs.", call. = FALSE)
  }
  if (is.null(assay)) {
    assay <- SeuratObject::DefaultAssay(x)
  }
  if (!is.character(assay) || length(assay) != 1L || is.na(assay)) {
    stop("`assay` must be a single assay name.", call. = FALSE)
  }
  available_assays <- SeuratObject::Assays(x)
  if (!assay %in% available_assays) {
    stop(
      "Assay '", assay, "' not found. Available assays: ",
      paste(available_assays, collapse = ", "), ".",
      call. = FALSE
    )
  }
  layers <- SeuratObject::Layers(x, assay = assay)
  if (is.null(layer)) {
    if ("data" %in% layers) {
      layer <- "data"
    } else if ("counts" %in% layers) {
      layer <- "counts"
    } else {
      stop(
        "No \"data\" or \"counts\" layer found in assay '", assay,
        "'; specify `layer` explicitly. Available layers: ",
        paste(layers, collapse = ", "), ".",
        call. = FALSE
      )
    }
  } else {
    if (!is.character(layer) || length(layer) != 1L || is.na(layer)) {
      stop("`layer` must be a single layer name.", call. = FALSE)
    }
    if (!layer %in% layers) {
      stop(
        "Layer '", layer, "' not found in assay '", assay, "'. Available layers: ",
        paste(layers, collapse = ", "), ".",
        call. = FALSE
      )
    }
  }
  mat <- SeuratObject::LayerData(x, layer = layer, assay = assay)
  save_bmxt(
    mat, file,
    dtype = opts$dtype, algorithm = opts$algorithm,
    block_width = opts$block_width, block_height = opts$block_height,
    verbose = opts$verbose
  )
}
