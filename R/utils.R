# Internal helpers for option validation and writing.

bmxt_normalize_dtype <- function(dtype) {
  if (!is.character(dtype) || length(dtype) != 1L || is.na(dtype)) {
    stop("`dtype` must be NULL or a single character string.", call. = FALSE)
  }
  key <- tolower(trimws(dtype))
  aliases <- c(
    int16 = "int16", int32 = "int32", int64 = "int64",
    float32 = "float32", float64 = "float64",
    float = "float32", double = "float64",
    integer = "int32", numeric = "float64"
  )
  if (!key %in% names(aliases)) {
    stop(
      "Unsupported `dtype` \"", dtype,
      "\". Use one of: int16, int32, int64, float32, float64.",
      call. = FALSE
    )
  }
  unname(aliases[[key]])
}

bmxt_normalize_algorithm <- function(algorithm) {
  if (!is.character(algorithm) || length(algorithm) != 1L || is.na(algorithm)) {
    stop("`algorithm` must be one of \"zstd\", \"gzip\", \"lz4\".", call. = FALSE)
  }
  key <- tolower(trimws(algorithm))
  if (!key %in% c("zstd", "gzip", "lz4")) {
    stop("`algorithm` must be one of \"zstd\", \"gzip\", \"lz4\".", call. = FALSE)
  }
  key
}

bmxt_positive_int <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || !is.finite(value) ||
      value < 1 || value != floor(value) || value > .Machine$integer.max) {
    stop("`", name, "` must be a positive integer.", call. = FALSE)
  }
  as.integer(value)
}

bmxt_options <- function(dtype, algorithm, block_width, block_height, verbose) {
  if (!is.null(dtype)) {
    dtype <- bmxt_normalize_dtype(dtype)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("`verbose` must be TRUE or FALSE.", call. = FALSE)
  }
  list(
    dtype = dtype,
    algorithm = bmxt_normalize_algorithm(algorithm),
    block_width = bmxt_positive_int(block_width, "block_width"),
    block_height = bmxt_positive_int(block_height, "block_height"),
    verbose = verbose
  )
}

bmxt_check_file <- function(file) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
    stop("`file` must be a non-empty character string.", call. = FALSE)
  }
  if (dir.exists(file)) {
    stop("`file` points to a directory: ", file, call. = FALSE)
  }
  dir <- dirname(file)
  if (!dir.exists(dir)) {
    stop("Output directory does not exist: ", dir, call. = FALSE)
  }
  invisible(file)
}

bmxt_resolve_names <- function(names, n, kind) {
  if (is.null(names)) {
    return(as.character(seq_len(n)))
  }
  if (length(names) != n) {
    stop(
      "The number of ", kind, " names (", length(names),
      ") does not match the number of ", kind, "s (", n, ").",
      call. = FALSE
    )
  }
  names <- as.character(names)
  if (anyNA(names)) {
    stop("`", kind, " names` contains NA values.", call. = FALSE)
  }
  names
}

bmxt_warn_duplicates <- function(names, kind) {
  if (length(names) < 2L) {
    return(invisible(NULL))
  }
  dup_flag <- duplicated(names)
  if (!any(dup_flag)) {
    return(invisible(NULL))
  }
  dup_names <- unique(names[dup_flag])
  max_reported <- 20L
  shown <- utils::head(dup_names, max_reported)
  lines <- vapply(shown, function(nm) {
    idx <- which(names == nm)
    sprintf(
      "Duplicate %s name [%s] (first at index %d, %d occurrences); lookups return the first occurrence.",
      kind, nm, idx[[1L]], length(idx)
    )
  }, character(1), USE.NAMES = FALSE)
  if (length(dup_names) > max_reported) {
    lines <- c(
      lines,
      sprintf("%d more duplicated %s names not shown.", length(dup_names) - max_reported, kind)
    )
  }
  warning(paste(lines, collapse = "\n"), call. = FALSE)
  invisible(NULL)
}

bmxt_write_impl <- function(x, file, dtype, algorithm, block_width, block_height,
                            verbose, rn, cn) {
  bmxt_check_file(file)
  dtype_codes <- c(int16 = 1L, int32 = 2L, int64 = 3L, float32 = 4L, float64 = 5L)
  algo_codes <- c(zstd = 0L, gzip = 1L, lz4 = 2L)

  tmp <- tempfile(
    pattern = paste0(".", basename(file), "-"),
    tmpdir = dirname(file),
    fileext = ".temp"
  )
  on.exit(unlink(tmp), add = TRUE)

  res <- cpp_write_bmxt(
    x, rn, cn, tmp,
    unname(dtype_codes[[dtype]]), unname(algo_codes[[algorithm]]),
    block_width, block_height, isTRUE(verbose)
  )

  if (!file.rename(tmp, file)) {
    # Windows rename does not replace an existing target.
    if (file.exists(file)) {
      unlink(file)
      if (!file.rename(tmp, file)) {
        stop("Failed to move temporary file into place: ", file, call. = FALSE)
      }
    } else {
      stop("Failed to move temporary file into place: ", file, call. = FALSE)
    }
  }

  if (res$nonfinite > 0) {
    warning(
      sprintf(
        "Input contains %s non-finite value(s) (NA/NaN/Inf); they are stored as IEEE-754 values.",
        format(res$nonfinite, scientific = FALSE)
      ),
      call. = FALSE
    )
  }
  bmxt_warn_duplicates(rn, "row")
  bmxt_warn_duplicates(cn, "column")

  invisible(structure(
    list(
      file = file,
      nrow = nrow(x),
      ncol = ncol(x),
      dtype = dtype,
      algorithm = algorithm,
      block_width = block_width,
      block_height = block_height,
      block_count = res$block_count,
      bytes = unname(file.size(file))
    ),
    class = "bmxt_info"
  ))
}

bmxt_write_dense <- function(x, file, opts) {
  bmxt_check_file(file)
  if (is.logical(x)) {
    storage.mode(x) <- "integer"
  }
  if (!(typeof(x) %in% c("double", "integer"))) {
    stop(
      "`x` must contain numeric or integer values (got storage mode \"",
      typeof(x), "\").",
      call. = FALSE
    )
  }
  nr <- nrow(x)
  nc <- ncol(x)
  if (is.null(nr) || is.null(nc) || nr < 1L || nc < 1L) {
    stop("`x` must have at least one row and one column.", call. = FALSE)
  }
  dtype <- opts$dtype
  if (is.null(dtype)) {
    dtype <- if (typeof(x) == "integer") "int32" else "float64"
  }
  rn <- bmxt_resolve_names(rownames(x), nr, "row")
  cn <- bmxt_resolve_names(colnames(x), nc, "column")
  bmxt_write_impl(
    x, file, dtype, opts$algorithm, opts$block_width, opts$block_height,
    opts$verbose, rn, cn
  )
}

bmxt_write_sparse <- function(x, file, opts, was_logical) {
  bmxt_check_file(file)
  if (!inherits(x, "dgCMatrix")) {
    stop("Internal error: sparse input was not normalized to dgCMatrix.", call. = FALSE)
  }
  nr <- nrow(x)
  nc <- ncol(x)
  if (is.null(nr) || is.null(nc) || nr < 1L || nc < 1L) {
    stop("`x` must have at least one row and one column.", call. = FALSE)
  }
  dtype <- opts$dtype
  if (is.null(dtype)) {
    dtype <- if (was_logical) "int32" else "float64"
  }
  rn <- bmxt_resolve_names(rownames(x), nr, "row")
  cn <- bmxt_resolve_names(colnames(x), nc, "column")
  bmxt_write_impl(
    x, file, dtype, opts$algorithm, opts$block_width, opts$block_height,
    opts$verbose, rn, cn
  )
}
