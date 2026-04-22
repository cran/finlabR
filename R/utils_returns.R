#' Compute Asset Returns from a Price Series
#'
#' Converts a matrix or data frame of asset prices into a matrix of
#' period returns.  The first row is dropped (no prior price to diff
#' against), so the result has one fewer row than the input.
#'
#' @param prices Numeric matrix, data.frame, xts, or zoo of prices (T x N).
#'   Remove any non-numeric columns (e.g. a \code{date} column) before calling:
#'   \code{calc_returns(prices[, -1])}.
#' @param method Character. Return type: \code{"log"} (default, continuously
#'   compounded) or \code{"simple"} (arithmetic).
#' @param na.rm Logical. If \code{TRUE} (default), rows that still contain
#'   \code{NA} after differencing are dropped.
#'
#' @return A numeric matrix of returns with \code{nrow(prices) - 1} rows
#'   and \code{ncol(prices)} columns.  Column names are preserved.
#'
#' @examples
#' prices <- get_example_prices()
#' rets   <- calc_returns(prices[, -1])
#' rets_s <- calc_returns(prices[, -1], method = "simple")
#' dim(rets)
#'
#' @importFrom stats complete.cases
#' @export
calc_returns <- function(prices, method = c("log", "simple"), na.rm = TRUE) {
  method <- match.arg(method)
  px <- .as_matrix(prices)
  if (nrow(px) < 2) {
    stop("Need at least two rows of prices to compute returns.")
  }
  if (method == "log") {
    rets <- diff(log(px))
  } else {
    rets <- diff(px) / px[-nrow(px), , drop = FALSE]
  }
  colnames(rets) <- .safe_colnames(px)
  if (na.rm) {
    rets <- rets[stats::complete.cases(rets), , drop = FALSE]
  }
  rets
}