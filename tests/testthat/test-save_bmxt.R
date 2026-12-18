test_that("dense double matrices round-trip through gzip blocks", {
  set.seed(42)
  m <- matrix(round(rnorm(7 * 5), 6), nrow = 7,
              dimnames = list(paste0("r", 1:7), paste0("c", 1:5)))
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)

  info <- save_bmxt(m, f, algorithm = "gzip", block_width = 3, block_height = 2)
  expect_s3_class(info, "bmxt_info")
  expect_equal(info$nrow, 7L)
  expect_equal(info$ncol, 5L)
  expect_equal(info$dtype, "float64")
  expect_equal(info$algorithm, "gzip")
  expect_equal(info$block_width, 3L)
  expect_equal(info$block_height, 2L)
  expect_equal(info$block_count, 4 * 2)
  expect_equal(info$bytes, file.size(f))
  expect_output(print(info), "bmxt file")

  expect_valid_bmxt(
    f, nrow = 7, ncol = 5, dtype = 5, algo = 1,
    block_width = 3, block_height = 2,
    row_names = paste0("r", 1:7), col_names = paste0("c", 1:5)
  )
  decoded <- bmxt_decode_gzip(f)
  dimnames(decoded) <- dimnames(m)
  expect_equal(decoded, m)
})

test_that("dtypes and compression algorithms produce valid files", {
  m_int <- matrix(c(-32768L, 32767L, 0L, 1L, -1L, 42L), nrow = 2,
                  dimnames = list(c("a", "b"), c("c1", "c2", "c3")))
  m_dbl <- matrix(c(-1.5, 0.25, 1e9, -1e-9, 3.5, 2.25), nrow = 2,
                  dimnames = list(c("a", "b"), c("c1", "c2", "c3")))
  m_i64 <- matrix(c(1, 2, 3, 4, 5, 6) * 1e12, nrow = 2,
                  dimnames = list(c("a", "b"), c("c1", "c2", "c3")))

  cases <- list(
    list(x = m_int, dtype = "int16", code = 1L),
    list(x = m_int, dtype = "int32", code = 2L),
    list(x = m_i64, dtype = "int64", code = 3L),
    list(x = m_dbl, dtype = "float32", code = 4L),
    list(x = m_dbl, dtype = "float64", code = 5L)
  )
  algo_codes <- c(zstd = 0L, gzip = 1L, lz4 = 2L)

  for (case in cases) {
    for (algo in names(algo_codes)) {
      f <- tempfile(fileext = ".bmxt")
      on.exit(unlink(f), add = TRUE)
      info <- save_bmxt(case$x, f, dtype = case$dtype, algorithm = algo,
                        block_width = 2, block_height = 1)
      expect_equal(info$dtype, case$dtype)
      expect_equal(info$algorithm, algo)
      expect_valid_bmxt(
        f, nrow = 2, ncol = 3, dtype = case$code, algo = algo_codes[[algo]],
        block_width = 2, block_height = 1,
        row_names = c("a", "b"), col_names = c("c1", "c2", "c3")
      )
      if (algo == "gzip" && case$dtype %in% c("int16", "int32", "float32", "float64")) {
        decoded <- bmxt_decode_gzip(f)
        if (case$dtype == "float32") {
          expect_equal(decoded, case$x, tolerance = 1e-6)
        } else {
          expect_equal(decoded, case$x)
        }
      }
    }
  }
})

test_that("auto dtype preserves storage type and supports aliases", {
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  m_int <- matrix(1:4, 2, 2)
  info <- save_bmxt(m_int, f)
  expect_equal(info$dtype, "int32")
  expect_valid_bmxt(f, 2, 2, dtype = 2, algo = 0, block_width = 512, block_height = 512,
                    row_names = c("1", "2"), col_names = c("1", "2"))

  info2 <- save_bmxt(m_int, f, dtype = "float32", algorithm = "GZIP")
  expect_equal(info2$dtype, "float32")
  expect_equal(info2$algorithm, "gzip")
  expect_equal(bmxt_header(f)$algo, 1L)

  info3 <- save_bmxt(matrix(c(1.5, 2.5, 3.5, 4.5), 2, 2), f, dtype = "double")
  expect_equal(info3$dtype, "float64")
  info4 <- save_bmxt(matrix(c(1.5, 2.5, 3.5, 4.5), 2, 2), f, dtype = "numeric")
  expect_equal(info4$dtype, "float64")

  m_logical <- matrix(c(TRUE, FALSE, FALSE, TRUE), 2, 2,
                      dimnames = list(c("l1", "l2"), c("k1", "k2")))
  info5 <- save_bmxt(m_logical, f, algorithm = "gzip")
  expect_equal(info5$dtype, "int32")
  expect_equal(unname(bmxt_decode_gzip(f)), matrix(c(1L, 0L, 0L, 1L), 2, 2))
})

test_that("data frames accept numeric, integer and logical columns", {
  df <- data.frame(
    a = c(1.5, 2.5),
    b = c(3L, 4L),
    c = c(TRUE, FALSE),
    row.names = c("r1", "r2")
  )
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  info <- save_bmxt(df, f, algorithm = "gzip", block_width = 2, block_height = 1)
  expect_equal(info$dtype, "float64")
  expect_valid_bmxt(f, 2, 3, dtype = 5, algo = 1, block_width = 2, block_height = 1,
                    row_names = c("r1", "r2"), col_names = c("a", "b", "c"))
  decoded <- bmxt_decode_gzip(f)
  expected_df <- matrix(c(1.5, 2.5, 3, 4, 1, 0), nrow = 2,
                        dimnames = list(c("r1", "r2"), c("a", "b", "c")))
  expect_equal(decoded, expected_df)

  df_int <- data.frame(x = 1:3, y = c(TRUE, FALSE, TRUE))
  info2 <- save_bmxt(df_int, f)
  expect_equal(info2$dtype, "int32")
  expect_equal(bmxt_names(bmxt_header(f))$row, c("1", "2", "3"))
  expect_equal(bmxt_names(bmxt_header(f))$col, c("x", "y"))

  df_bad <- data.frame(a = 1:2, b = c("x", "y"), c = factor(c("u", "v")))
  expect_error(save_bmxt(df_bad, f), "unsupported column")
  expect_error(save_bmxt(df_bad, f), "'b' \\(character\\)")
  expect_error(save_bmxt(data.frame(), f), "no columns|at least one row")
})

test_that("sparse matrices are packed through their CSC representation", {
  skip_if_not_installed("Matrix")
  suppressPackageStartupMessages(library(Matrix))
  dense <- matrix(c(0, 1, 0, 0, 2, 0, 3, 0, 0, 0, 0, 4), nrow = 4, ncol = 3,
                  dimnames = list(paste0("g", 1:4), paste0("c", 1:3)))
  sp <- Matrix::Matrix(dense, sparse = TRUE)
  expect_s4_class(sp, "dgCMatrix")

  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  info <- save_bmxt(sp, f, algorithm = "gzip", block_width = 2, block_height = 3)
  expect_equal(info$nrow, 4L)
  expect_equal(info$ncol, 3L)
  expect_equal(info$dtype, "float64")
  expect_valid_bmxt(f, 4, 3, dtype = 5, algo = 1, block_width = 2, block_height = 3,
                    row_names = paste0("g", 1:4), col_names = paste0("c", 1:3))
  expect_equal(bmxt_decode_gzip(f), dense)

  # Triplet and symmetric sparse classes are coerced to dgCMatrix.
  sp_t <- as(sp, "TsparseMatrix")
  save_bmxt(sp_t, f, algorithm = "gzip", block_width = 2, block_height = 2)
  expect_equal(bmxt_decode_gzip(f), dense)

  sym <- Matrix::forceSymmetric(Matrix::Matrix(c(1, 0, 0, 2), 2, 2, sparse = TRUE))
  save_bmxt(sym, f, algorithm = "gzip", block_width = 1, block_height = 1)
  expect_equal(unname(bmxt_decode_gzip(f)), unname(as.matrix(sym)))

  # Dense Matrix classes fall back to the dense writer.
  dm <- Matrix::Matrix(dense)
  info_dm <- save_bmxt(dm, f, algorithm = "gzip", block_width = 3, block_height = 2)
  expect_equal(info_dm$dtype, "float64")
  expect_equal(bmxt_decode_gzip(f), dense)

  # Logical sparse matrices are written as int32 0/1.
  lg_dense <- matrix(c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE), nrow = 3, ncol = 2)
  lg <- Matrix::Matrix(lg_dense, sparse = TRUE)
  info_lg <- save_bmxt(lg, f, algorithm = "gzip")
  expect_equal(info_lg$dtype, "int32")
  expect_equal(unname(bmxt_decode_gzip(f)), matrix(as.integer(lg_dense), 3, 2))

  # An all-zero sparse matrix is valid.
  zero <- Matrix::Matrix(0, nrow = 2, ncol = 3, sparse = TRUE)
  save_bmxt(zero, f, algorithm = "gzip")
  expect_equal(unname(bmxt_decode_gzip(f)), matrix(0, 2, 3))
})

test_that("names are generated, preserved, and checked", {
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)

  m <- matrix(1:6, 2, 3)
  save_bmxt(m, f)
  nms <- bmxt_names(bmxt_header(f))
  expect_equal(nms$row, c("1", "2"))
  expect_equal(nms$col, c("1", "2", "3"))

  rn <- c("row a", "\u57fa\u56e0")
  cn <- c("x\ty", "q\"z", "row,b")
  m2 <- matrix(1:6, 2, 3, dimnames = list(rn, cn))
  save_bmxt(m2, f, algorithm = "gzip")
  nms2 <- bmxt_names(bmxt_header(f))
  expect_equal(nms2$row, rn)
  expect_equal(nms2$col, cn)
  expect_equal(bmxt_decode_gzip(f), m2)

  # Duplicate names are allowed but warned about.
  m_dup_row <- matrix(1:4, 2, 2, dimnames = list(c("a", "a"), c("c1", "c2")))
  expect_warning(save_bmxt(m_dup_row, f), "Duplicate row name \\[a\\]")
  m_dup_col <- matrix(1:4, 2, 2, dimnames = list(c("r1", "r2"), c("b", "b")))
  expect_warning(save_bmxt(m_dup_col, f), "Duplicate column name \\[b\\]")

  m_na <- matrix(1:4, 2, 2, dimnames = list(c("r1", NA), c("c1", "c2")))
  expect_error(save_bmxt(m_na, f), "contains NA")
})

test_that("integer dtypes validate values and failures keep existing files", {
  dir <- tempfile("bmxt_atomic_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  target <- file.path(dir, "out.bmxt")
  writeBin(charToRaw("keep-me"), target)

  # The invalid value is in the last block, after some blocks were already written.
  m <- matrix(c(1, 2, 3, 1.5), nrow = 2)
  expect_error(
    save_bmxt(m, target, dtype = "int32", algorithm = "gzip",
              block_width = 1, block_height = 1),
    "not an integer"
  )
  expect_identical(readBin(target, "raw", n = 100), charToRaw("keep-me"))
  expect_length(list.files(dir, pattern = "\\.temp$", all.files = TRUE), 0L)

  expect_error(save_bmxt(matrix(c(1, 2, 40000, 4), 2, 2), target, dtype = "int16"),
               "out of range for int16")
  expect_error(save_bmxt(matrix(c(1, NaN, 3, 4), 2, 2), target, dtype = "int32"),
               "NA/NaN/Inf")
  expect_error(save_bmxt(matrix(c(1L, NA, 3L, 4L), 2, 2), target, dtype = "int32"),
               "is NA")
  expect_error(save_bmxt(matrix(c(1, 2, 3, 4) * 1e12, 2, 2), target, dtype = "int32"),
               "out of range")

  # A failing write must not create a new partial file either.
  absent <- file.path(dir, "absent.bmxt")
  expect_error(save_bmxt(matrix(c(1, 2, 3, 1.5), 2, 2), absent, dtype = "int32"))
  expect_false(file.exists(absent))
  expect_length(list.files(dir, pattern = "\\.temp$", all.files = TRUE), 0L)
})

test_that("floating dtypes warn about non-finite values and preserve them", {
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  m <- matrix(c(1, NaN, Inf, -Inf), 2, 2)
  expect_warning(save_bmxt(m, f, algorithm = "gzip"), "non-finite")
  decoded <- bmxt_decode_gzip(f)
  expect_true(is.nan(decoded[2, 1]))
  expect_true(is.infinite(decoded[1, 2]) && decoded[1, 2] > 0)
  expect_true(is.infinite(decoded[2, 2]) && decoded[2, 2] < 0)
  expect_equal(decoded[1, 1], 1)

  # NA_integer_ becomes NaN in floating output and triggers the warning.
  mi <- matrix(c(1L, NA, 3L, 4L), 2, 2)
  expect_warning(save_bmxt(mi, f, dtype = "float64", algorithm = "gzip"), "non-finite")
  decoded_i <- bmxt_decode_gzip(f)
  expect_true(is.nan(decoded_i[2, 1]))
  expect_equal(decoded_i[1, 1], 1)
})

test_that("argument validation rejects bad options", {
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  m <- matrix(1:4, 2, 2)

  expect_error(save_bmxt(m, f, dtype = "uint8"), "Unsupported `dtype`")
  expect_error(save_bmxt(m, f, algorithm = "snappy"), "`algorithm` must be one of")
  expect_error(save_bmxt(m, f, block_width = 0), "`block_width` must be a positive integer")
  expect_error(save_bmxt(m, f, block_width = 2.5), "`block_width` must be a positive integer")
  expect_error(save_bmxt(m, f, block_height = -1), "`block_height` must be a positive integer")
  expect_error(save_bmxt(m, f, verbose = NA), "`verbose` must be TRUE or FALSE")
  expect_error(save_bmxt(m, ""), "non-empty character string")
  expect_error(save_bmxt(m, file.path(tempdir(), "no-such-dir", "a.bmxt")),
               "Output directory does not exist")
  expect_error(save_bmxt(m, tempdir()), "points to a directory")

  expect_error(save_bmxt(1:4, f), "must be a matrix")
  expect_error(save_bmxt(list(a = 1), f), "must be a matrix")
  expect_error(save_bmxt(matrix(1:4 + 1i, 2, 2), f), "numeric or integer")
  expect_error(save_bmxt(matrix(0, 0, 2), f), "at least one row")
  expect_error(save_bmxt(matrix(0, 2, 0), f), "at least one row")
})

test_that("Seurat objects save the requested assay layer", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("Matrix")
  suppressPackageStartupMessages(library(Matrix))

  counts <- Matrix::Matrix(
    c(1, 0, 2, 0, 3, 0), nrow = 3, ncol = 2, sparse = TRUE,
    dimnames = list(paste0("g", 1:3), paste0("cell", 1:2))
  )
  obj <- suppressMessages(SeuratObject::CreateSeuratObject(counts = counts))
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)

  expected_counts <- as.matrix(counts)
  info <- save_bmxt(obj, f, layer = "counts", algorithm = "gzip",
                    block_width = 2, block_height = 2)
  expect_equal(info$dtype, "float64")
  expect_valid_bmxt(f, 3, 2, dtype = 5, algo = 1, block_width = 2, block_height = 2,
                    row_names = rownames(expected_counts),
                    col_names = colnames(expected_counts))
  expect_equal(bmxt_decode_gzip(f), expected_counts)

  # Counts-only objects have no "data" layer, so the default falls back to counts.
  save_bmxt(obj, f, algorithm = "gzip", block_width = 2, block_height = 2)
  expect_equal(bmxt_decode_gzip(f), expected_counts)

  # When a data layer exists, the default selects it.
  obj_norm <- suppressMessages(Seurat::NormalizeData(obj, verbose = FALSE))
  expected_data <- as.matrix(SeuratObject::LayerData(obj_norm, layer = "data", assay = "RNA"))
  save_bmxt(obj_norm, f, algorithm = "gzip", block_width = 2, block_height = 2)
  expect_equal(bmxt_decode_gzip(f), expected_data)
  expect_false(isTRUE(all.equal(expected_data, expected_counts)))

  expect_error(save_bmxt(obj, f, assay = "missing"), "Assay 'missing' not found")
  expect_error(save_bmxt(obj, f, layer = "missing"), "Layer 'missing' not found")
})
