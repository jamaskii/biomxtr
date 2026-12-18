test_that("read_bmxt round-trips all dtypes and algorithms", {
  set.seed(123)
  dn <- list(paste0("r", 1:5), paste0("c", 1:7))

  cases <- list(
    list(x = matrix(sample(-30000:30000, 35), 5, 7, dimnames = dn),
         dtype = "int16", integer = TRUE),
    list(x = matrix(sample(-1e6:1e6, 35), 5, 7, dimnames = dn),
         dtype = "int32", integer = TRUE),
    list(x = matrix(round(rnorm(35), 4) * 1e6, 5, 7, dimnames = dn),
         dtype = "float64", integer = FALSE),
    list(x = matrix(round(rnorm(35), 3) * 1e3, 5, 7, dimnames = dn),
         dtype = "float32", integer = FALSE)
  )
  # Values beyond int32 range that are still exact in a double.
  cases[[5]] <- list(
    x = matrix(c(1, -2, 3, 4, 5, 6, 7, 8, 9, 10) * 1e12, 5, 2,
               dimnames = list(paste0("r", 1:5), c("a", "b"))),
    dtype = "int64", integer = FALSE
  )

  for (case in cases) {
    for (algo in c("zstd", "gzip", "lz4")) {
      f <- tempfile(fileext = ".bmxt")
      on.exit(unlink(f), add = TRUE)
      save_bmxt(case$x, f, dtype = case$dtype, algorithm = algo,
                block_width = 2, block_height = 3)
      res <- read_bmxt(f)
      expect_equal(dim(res), dim(case$x))
      expect_identical(dimnames(res), dimnames(case$x))
      if (case$integer) {
        expect_type(res, "integer")
        expect_identical(res, case$x)
      } else {
        expect_type(res, "double")
        if (case$dtype == "float32") {
          expect_equal(res, case$x, tolerance = 1e-5)
        } else {
          expect_identical(res, case$x)
        }
      }
      # Selection path works for every dtype/algorithm combination.
      row_sel <- c(nrow(case$x), 1L, nrow(case$x))
      col_sel <- c(ncol(case$x), 1L)
      sub <- read_bmxt(f, rows = row_sel, cols = col_sel)
      expected_sub <- case$x[row_sel, col_sel, drop = FALSE]
      if (case$dtype == "float32") {
        expect_equal(sub, expected_sub, tolerance = 1e-5)
      } else {
        expect_identical(sub, expected_sub)
      }
    }
  }

  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  m <- matrix(1:6, 2, 3, dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
  save_bmxt(m, f, block_width = 2, block_height = 1)
  out <- capture.output(res <- read_bmxt(f, verbose = TRUE))
  expect_identical(res, m)
  expect_length(out, 2L)
  expect_true(all(grepl("reading row block", out)))
})

test_that("save_bmxt without names is read with generated dimnames", {
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  m <- matrix(1:6, 2, 3)
  save_bmxt(m, f)
  res <- read_bmxt(f)
  expect_equal(unname(res), m)
  expect_identical(dimnames(res), list(c("1", "2"), c("1", "2", "3")))
})

test_that("read_bmxt supports row and column selections", {
  m <- matrix(seq_len(35), 5, 7,
              dimnames = list(paste0("r", 1:5), paste0("c", 1:7)))
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  save_bmxt(m, f, algorithm = "gzip", block_width = 2, block_height = 3)

  # Out-of-order and repeated selection.
  expect_identical(
    read_bmxt(f, rows = c(5, 1, 5), cols = c("c7", "c2")),
    m[c(5, 1, 5), c("c7", "c2"), drop = FALSE]
  )
  # Numeric indices and single-cell selections keep matrix dimensions/names.
  expect_identical(
    read_bmxt(f, rows = c(2, 4), cols = c(6, 1, 3)),
    m[c(2, 4), c(6, 1, 3), drop = FALSE]
  )
  expect_identical(
    read_bmxt(f, rows = 2, cols = 4),
    m[2, 4, drop = FALSE]
  )
  expect_identical(read_bmxt(f, rows = c(3, 1)), m[c(3, 1), , drop = FALSE])
  expect_identical(read_bmxt(f, cols = c("c5", "c2")), m[, c("c5", "c2"), drop = FALSE])
  expect_identical(
    read_bmxt(f, rows = c("r4", "r2"), cols = c(7, 2)),
    m[c("r4", "r2"), c(7, 2), drop = FALSE]
  )

  # Empty selections produce zero-row / zero-column matrices.
  r0 <- read_bmxt(f, rows = integer(0))
  expect_equal(dim(r0), c(0L, 7L))
  expect_identical(dimnames(r0), list(NULL, colnames(m)))
  c0 <- read_bmxt(f, cols = character(0))
  expect_equal(dim(c0), c(5L, 0L))
  expect_identical(dimnames(c0), list(rownames(m), NULL))

  # Verbose progress only visits block rows that contain selected rows.
  out <- capture.output(
    res <- read_bmxt(f, rows = c(1, 2), cols = "c1", verbose = TRUE)
  )
  expect_identical(res, m[1:2, "c1", drop = FALSE])
  expect_length(out, 1L)

  # Duplicate names in the file resolve to their first occurrence.
  dup <- matrix(c(1, 2, 3, 4), 2, 2,
                dimnames = list(c("a", "a"), c("x", "y")))
  f_dup <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f_dup), add = TRUE)
  expect_warning(save_bmxt(dup, f_dup), "Duplicate row name")
  res_dup <- read_bmxt(f_dup, rows = "a")
  expect_identical(unname(res_dup), unname(dup[1, , drop = FALSE]))
  expect_identical(dimnames(res_dup), list("a", c("x", "y")))
})

test_that("read_bmxt validates row and column selections", {
  m <- matrix(1:6, 2, 3, dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  save_bmxt(m, f)

  for (bad in list(0, -1, 4, NA_integer_, 1.5, NA_real_, Inf,
                   c(TRUE, FALSE), list(1))) {
    expect_error(read_bmxt(f, rows = bad), "`rows`")
    expect_error(read_bmxt(f, cols = bad), "`cols`")
  }
  expect_error(read_bmxt(f, rows = 3), "out of bounds \\[1, 2\\]")
  expect_error(read_bmxt(f, rows = "nope"), "Unknown row name 'nope'")
  expect_error(read_bmxt(f, cols = "missing"), "Unknown column name 'missing'")
  expect_error(read_bmxt(f, rows = NA_integer_), "contains NA")
  expect_error(read_bmxt(f, rows = 1.5), "not a whole number")
  expect_error(read_bmxt(f, rows = c(TRUE, FALSE)), "must be NULL")
})

test_that("read_bmxt preserves special values and unusual names", {
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)

  dn <- list(c("", "\u57fa\u56e0"), c("a\tb", "c,d", "e\"f"))
  m <- matrix(c(1, NaN, Inf, -Inf, NA_real_, -0), 2, 3, dimnames = dn)
  expect_warning(save_bmxt(m, f, algorithm = "lz4", block_width = 1, block_height = 1),
                 "non-finite")
  res <- read_bmxt(f)
  expect_identical(dimnames(res), dn)
  expect_identical(is.na(res), is.na(m))
  expect_true(is.nan(res[2, 1]))
  expect_identical(res[1, 2], Inf)
  expect_identical(res[2, 2], -Inf)
  expect_true(is.na(res[1, 3]))
  expect_identical(res[2, 3], 0)
  expect_identical(read_bmxt(f, rows = "\u57fa\u56e0", cols = "c,d"),
                   m["\u57fa\u56e0", "c,d", drop = FALSE])
})

test_that("read_bmxt warns when int64 values are not exactly representable", {
  # Build a minimal 1x1 gzip-compressed int64 file containing 2^53 + 1.
  u32_raw <- function(x) {
    x <- as.numeric(x)
    as.raw(c(x %% 256, (x %/% 256) %% 256, (x %/% 65536) %% 256,
             (x %/% 16777216) %% 256))
  }
  u64_raw <- function(x) {
    c(u32_raw(x %% 4294967296), u32_raw((x %/% 4294967296) %% 4294967296))
  }
  raw_block <- as.raw(c(0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x20, 0x00))
  gz_path <- tempfile(fileext = ".gz")
  con <- gzfile(gz_path, "wb")
  writeBin(raw_block, con)
  close(con)
  gzip_block <- readBin(gz_path, "raw", n = file.size(gz_path))
  unlink(gz_path)
  block_len <- length(gzip_block)
  names_base <- 64L + block_len
  names_data <- c(charToRaw("r1"), charToRaw("c1"))
  block_table_offset <- names_base + length(names_data)
  name_table_offset <- block_table_offset + 16L
  header <- c(
    charToRaw("BMXt"),
    as.raw(c(1, 0)),
    as.raw(3), # int64
    as.raw(1), # gzip
    u32_raw(1), u32_raw(1),
    u32_raw(1), u32_raw(1),
    u32_raw(1), u32_raw(0),
    u64_raw(block_table_offset), u64_raw(name_table_offset),
    raw(16)
  )
  expect_length(header, 64L)
  block_table <- c(u64_raw(64), u32_raw(block_len), u32_raw(8))
  name_table <- c(
    u64_raw(names_base), u32_raw(2), u32_raw(2),
    u64_raw(names_base + 2), u32_raw(2), u32_raw(2)
  )
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  writeBin(c(header, gzip_block, names_data, block_table, name_table), f)

  expect_warning(res <- read_bmxt(f), "cannot be represented exactly")
  expect_identical(dimnames(res), list("r1", "c1"))
  expect_identical(unname(res[1, 1]), 2^53)
})

test_that("read_bmxt rejects corrupted files and reports the problem", {
  m <- matrix(1:6, 2, 3, dimnames = list(c("r1", "r2"), c("c1", "c2", "c3")))
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  save_bmxt(m, f, algorithm = "gzip", block_width = 2, block_height = 2)
  good <- readBin(f, "raw", n = file.size(f))

  write_raw <- function(bytes) {
    p <- tempfile(fileext = ".bmxt")
    writeBin(bytes, p)
    p
  }
  patch <- function(pos, values) {
    out <- good
    out[pos] <- values
    write_raw(out)
  }

  expect_error(read_bmxt(write_raw(good[1:10])), "smaller than the 64-byte header")
  expect_error(read_bmxt(write_raw(raw(0))), "smaller than the 64-byte header")
  expect_error(read_bmxt(patch(1, charToRaw("X"))), "bad magic")
  expect_error(read_bmxt(patch(5, as.raw(2))), "unsupported version \\[2\\]")
  expect_error(read_bmxt(patch(7, as.raw(99))), "unsupported data type \\[99\\]")
  expect_error(read_bmxt(patch(8, as.raw(9))), "unsupported compression algorithm \\[9\\]")
  expect_error(read_bmxt(patch(17:20, raw(4))), "block width or height is zero")
  expect_error(read_bmxt(patch(25, as.raw(99))), "block count .* does not match expected")
  expect_error(read_bmxt(write_raw(good[1:64])), "block table exceeds file size")

  # Corrupted compressed payload.
  bad_block <- good
  bad_block[65:70] <- as.raw(rep(0xff, 6))
  expect_error(read_bmxt(write_raw(bad_block)), "decompression failed|Corrupted")

  # Wrong raw_size in the block table.
  block_table_offset <- bmxt_u64(good, 32)
  bad_size <- good
  bad_size[(block_table_offset + 13):(block_table_offset + 16)] <- as.raw(c(1, 0, 0, 0))
  expect_error(read_bmxt(write_raw(bad_size)), "raw size .* does not match expected")

  # Truncated name table data.
  expect_error(read_bmxt(write_raw(good[1:(length(good) - 1L)])),
               "name table exceeds file size|name \\[.*\\] exceeds file size")
})

test_that("read_bmxt validates arguments and file paths", {
  m <- matrix(1:4, 2, 2)
  f <- tempfile(fileext = ".bmxt")
  on.exit(unlink(f), add = TRUE)
  save_bmxt(m, f)

  expect_error(read_bmxt(""), "non-empty character string")
  expect_error(read_bmxt(NA_character_), "non-empty character string")
  expect_error(read_bmxt(1), "non-empty character string")
  expect_error(read_bmxt(c(f, f)), "non-empty character string")
  expect_error(read_bmxt(tempdir()), "points to a directory")
  expect_error(read_bmxt(file.path(tempdir(), "no-such-file.bmxt")),
               "File does not exist")
  expect_error(read_bmxt(f, verbose = NA), "`verbose` must be TRUE or FALSE")
  expect_error(read_bmxt(f, verbose = "yes"), "`verbose` must be TRUE or FALSE")
})
