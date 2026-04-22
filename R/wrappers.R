#' Fetch Yahoo Finance close prices (wrapper around quantmod)
#'
#' @param symbols Character vector of tickers.
#' @param from Start date.
#' @param to End date.
#' @return xts object of close prices.
fetch_yahoo_prices <- function(symbols, from, to) {
  if (!requireNamespace("quantmod", quietly = TRUE)) {
    stop("Package 'quantmod' is required for fetch_yahoo_prices.")
  }
  prices <- lapply(symbols, function(sym) {
    xt <- quantmod::getSymbols(sym, src = "yahoo", from = from, to = to,
                              auto.assign = FALSE)
    close <- quantmod::Cl(xt)
    colnames(close) <- sym
    close
  })
  do.call(merge, prices)
}

#' Performance summary using PerformanceAnalytics
#'
#' @param returns Matrix/data.frame/xts of returns.
#' @return PerformanceAnalytics table of annualized returns.
performance_summary <- function(returns) {
  if (!requireNamespace("PerformanceAnalytics", quietly = TRUE)) {
    stop("Package 'PerformanceAnalytics' is required for performance_summary.")
  }
  PerformanceAnalytics::table.AnnualizedReturns(returns)
}
