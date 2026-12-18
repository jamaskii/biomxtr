#' Print a BioMXt save summary
#'
#' @param x An object of class `"bmxt_info"`, returned invisibly by
#'   [save_bmxt()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.bmxt_info <- function(x, ...) {
  cat("<bmxt file> ", x$file, "\n", sep = "")
  cat(sprintf(
    "  %s x %s, %s, %s, block %s x %s (%s blocks), %s\n",
    format(x$nrow, scientific = FALSE, big.mark = ","),
    format(x$ncol, scientific = FALSE, big.mark = ","),
    x$dtype, x$algorithm,
    format(x$block_width, scientific = FALSE, big.mark = ","),
    format(x$block_height, scientific = FALSE, big.mark = ","),
    format(x$block_count, scientific = FALSE, big.mark = ","),
    bmxt_format_bytes(x$bytes)
  ))
  invisible(x)
}

bmxt_format_bytes <- function(bytes) {
  units <- c("B", "KB", "MB", "GB", "TB")
  value <- as.numeric(bytes)
  i <- 1L
  while (value >= 1024 && i < length(units)) {
    value <- value / 1024
    i <- i + 1L
  }
  if (i == 1L) {
    sprintf("%.0f %s", value, units[[i]])
  } else {
    sprintf("%.2f %s", value, units[[i]])
  }
}
