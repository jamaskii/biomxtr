# Small readers for validating the .bmxt binary layout in tests.

bmxt_u8 <- function(raw, off) {
  as.integer(raw[[off + 1L]])
}

bmxt_u16 <- function(raw, off) {
  bytes <- as.integer(raw[(off + 1L):(off + 2L)])
  sum(bytes * c(1, 256))
}

bmxt_u32 <- function(raw, off) {
  bytes <- as.integer(raw[(off + 1L):(off + 4L)])
  sum(bytes * 256^(0:3))
}

bmxt_u64 <- function(raw, off) {
  lo <- bmxt_u32(raw, off)
  hi <- bmxt_u32(raw, off + 4L)
  lo + hi * 2^32
}

bmxt_read <- function(path) {
  size <- file.size(path)
  readBin(path, "raw", n = size)
}

bmxt_header <- function(path) {
  raw <- bmxt_read(path)
  list(
    raw = raw,
    size = length(raw),
    magic = rawToChar(raw[1:4]),
    version = bmxt_u16(raw, 4L),
    dtype = bmxt_u8(raw, 6L),
    algo = bmxt_u8(raw, 7L),
    nrow = bmxt_u32(raw, 8L),
    ncol = bmxt_u32(raw, 12L),
    block_width = bmxt_u32(raw, 16L),
    block_height = bmxt_u32(raw, 20L),
    block_count = bmxt_u32(raw, 24L),
    padding = bmxt_u32(raw, 28L),
    block_table_offset = bmxt_u64(raw, 32L),
    name_table_offset = bmxt_u64(raw, 40L),
    uuid = raw[49:64]
  )
}

bmxt_read_table <- function(raw, offset, count) {
  if (count == 0L) {
    return(data.frame(offset = numeric(), size = numeric(), raw_size = numeric()))
  }
  rows <- lapply(seq_len(count), function(k) {
    base <- offset + (k - 1L) * 16L
    data.frame(
      offset = bmxt_u64(raw, base),
      size = bmxt_u32(raw, base + 8L),
      raw_size = bmxt_u32(raw, base + 12L)
    )
  })
  do.call(rbind, rows)
}

bmxt_names <- function(h) {
  tab <- bmxt_read_table(h$raw, h$name_table_offset, h$nrow + h$ncol)
  nms <- vapply(seq_len(nrow(tab)), function(i) {
    off <- tab$offset[[i]]
    sz <- tab$size[[i]]
    if (sz == 0) {
      ""
    } else {
      value <- rawToChar(h$raw[(off + 1):(off + sz)])
      Encoding(value) <- "UTF-8"
      value
    }
  }, character(1))
  list(
    table = tab,
    row = nms[seq_len(h$nrow)],
    col = nms[h$nrow + seq_len(h$ncol)]
  )
}

bmxt_block_table <- function(h) {
  bmxt_read_table(h$raw, h$block_table_offset, h$block_count)
}

bmxt_decode_gzip <- function(path) {
  h <- bmxt_header(path)
  stopifnot(h$algo == 1L)
  table <- bmxt_block_table(h)
  out <- matrix(
    switch(
      as.character(h$dtype),
      `1` = NA_integer_, `2` = NA_integer_,
      `4` = NA_real_, `5` = NA_real_,
      stop("Unsupported dtype for decoding: ", h$dtype)
    ),
    nrow = h$nrow, ncol = h$ncol
  )
  nby <- ceiling(h$nrow / h$block_height)
  nbx <- ceiling(h$ncol / h$block_width)
  for (by in seq_len(nby)) {
    r0 <- (by - 1L) * h$block_height + 1L
    bh <- min(h$block_height, h$nrow - r0 + 1L)
    for (bx in seq_len(nbx)) {
      c0 <- (bx - 1L) * h$block_width + 1L
      bw <- min(h$block_width, h$ncol - c0 + 1L)
      idx <- (by - 1L) * nbx + bx
      entry <- table[idx, ]
      compressed <- h$raw[(entry$offset + 1):(entry$offset + entry$size)]
      raw_block <- memDecompress(compressed, type = "gzip")
      expect_equal(length(raw_block), entry$raw_size)
      values <- switch(
        as.character(h$dtype),
        `1` = readBin(raw_block, "integer", n = bw * bh, size = 2L, signed = TRUE, endian = "little"),
        `2` = readBin(raw_block, "integer", n = bw * bh, size = 4L, signed = TRUE, endian = "little"),
        `4` = readBin(raw_block, "numeric", n = bw * bh, size = 4L, endian = "little"),
        `5` = readBin(raw_block, "numeric", n = bw * bh, size = 8L, endian = "little"),
        stop("Unsupported dtype for decoding: ", h$dtype)
      )
      out[r0:(r0 + bh - 1L), c0:(c0 + bw - 1L)] <- matrix(values, nrow = bh, ncol = bw, byrow = TRUE)
    }
  }
  nms <- bmxt_names(h)
  dimnames(out) <- list(nms$row, nms$col)
  out
}

expect_valid_bmxt <- function(path, nrow, ncol, dtype, algo, block_width, block_height,
                              row_names, col_names) {
  h <- bmxt_header(path)
  expect_equal(h$magic, "BMXt")
  expect_equal(h$version, 1L)
  expect_equal(h$dtype, dtype)
  expect_equal(h$algo, algo)
  expect_equal(h$nrow, nrow)
  expect_equal(h$ncol, ncol)
  expect_equal(h$block_width, block_width)
  expect_equal(h$block_height, block_height)
  expected_blocks <- ceiling(nrow / block_height) * ceiling(ncol / block_width)
  expect_equal(h$block_count, expected_blocks)
  expect_equal(h$padding, 0)

  elem_size <- c(`1` = 2, `2` = 4, `3` = 8, `4` = 4, `5` = 8)[[as.character(dtype)]]
  table <- bmxt_block_table(h)
  expect_equal(nrow(table), expected_blocks)
  nby <- ceiling(nrow / block_height)
  nbx <- ceiling(ncol / block_width)
  for (b in seq_len(expected_blocks)) {
    by <- (b - 1L) %/% nbx + 1L
    bx <- (b - 1L) %% nbx + 1L
    bh <- min(block_height, nrow - (by - 1L) * block_height)
    bw <- min(block_width, ncol - (bx - 1L) * block_width)
    expect_equal(table$raw_size[[b]], bh * bw * elem_size)
    expect_lte(table$offset[[b]] + table$size[[b]], h$name_table_offset)
  }
  expect_equal(table$offset[[1]], 64)

  # Name table follows the block table.
  expect_equal(
    h$name_table_offset,
    h$block_table_offset + expected_blocks * 16
  )
  expect_equal(h$size, h$name_table_offset + (nrow + ncol) * 16)
  nms <- bmxt_names(h)
  expect_equal(nms$row, row_names)
  expect_equal(nms$col, col_names)
  # Name data lives between blocks and the block table.
  expect_true(all(nms$table$offset >= 64))
  expect_true(all(nms$table$offset + nms$table$size <= h$block_table_offset))
  invisible(h)
}
