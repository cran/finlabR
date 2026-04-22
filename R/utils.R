# ============================================================
#  R/utils.R  –  Utility Functions
# ============================================================

#' Compute Returns from Prices
#'
#' @param prices   Numeric vector, matrix, or xts of prices.
#' @param type     Character. "log" or "simple". Default "log".
#' @param lag      Integer. Return lag. Default 1.
#'
#' @return Returns of the same type as input.
#'
#' @examples
#' prices <- c(100, 102, 101, 105, 103)
#' get_returns(prices)
#' get_returns(prices, type = "simple")
#'
#' @export
get_returns <- function(prices, type = "log", lag = 1) {
  if (is.null(dim(prices))) {
    # Vector
    p <- as.numeric(prices)
    p <- p[!is.na(p)]
    if (type == "log") {
      r <- diff(log(p), lag = lag)
    } else {
      r <- diff(p, lag = lag) / p[seq_len(length(p) - lag)]
    }
    return(r)
  }
  
  # Matrix or xts
  m <- as.matrix(prices)
  apply(m, 2, function(col) {
    p <- col[!is.na(col)]
    if (type == "log") diff(log(p), lag = lag)
    else diff(p, lag = lag) / p[seq_len(length(p) - lag)]
  })
}

# ─────────────────────────────────────────────────────────────────────────────

#' Annualise Returns
#'
#' @param returns Numeric. Per-period returns.
#' @param freq    Integer. Periods per year. Default 252.
#' @param type    Character. "arithmetic" or "geometric". Default "geometric".
#'
#' @return Numeric. Annualised return.
#'
#' @export
annualize_returns <- function(returns, freq = 252, type = "geometric") {
  r <- as.numeric(returns)
  r <- r[!is.na(r)]
  if (type == "geometric") {
    prod(1 + r)^(freq / length(r)) - 1
  } else {
    mean(r) * freq
  }
}

# ─────────────────────────────────────────────────────────────────────────────

#' Portfolio Performance Summary
#'
#' Computes key performance metrics for a portfolio.
#'
#' @param returns  Numeric vector of portfolio returns.
#' @param weights  Optional weight vector (for display).
#' @param risk_free Numeric. Risk-free rate. Default 0.02.
#' @param freq     Integer. Periods per year. Default 252.
#'
#' @return A named list of performance metrics.
#'
#' @examples
#' set.seed(1)
#' r <- rnorm(252, 0.0004, 0.012)
#' portfolio_performance(r, risk_free = 0.02)
#'
#' @export
portfolio_performance <- function(returns,
                                  weights   = NULL,
                                  risk_free = 0.02,
                                  freq      = 252) {
  r  <- as.numeric(returns)
  r  <- r[!is.na(r)]
  T_ <- length(r)
  
  ann_ret  <- mean(r) * freq
  ann_vol  <- sd(r) * sqrt(freq)
  sharpe   <- (ann_ret - risk_free) / ann_vol
  
  # Max drawdown
  cum_r    <- cumprod(1 + r)
  peak     <- cummax(cum_r)
  dd       <- (cum_r - peak) / peak
  max_dd   <- min(dd)
  
  # Sortino ratio (downside deviation)
  down_r   <- r[r < risk_free / freq]
  down_dev <- if (length(down_r) > 1) sd(down_r) * sqrt(freq) else ann_vol
  sortino  <- (ann_ret - risk_free) / down_dev
  
  # Calmar ratio
  calmar   <- if (abs(max_dd) > 0) ann_ret / abs(max_dd) else NA
  
  # Hit rate
  hit_rate <- mean(r > 0)
  
  # Skewness and excess kurtosis
  n      <- length(r)
  mu_r   <- mean(r); sg_r <- sd(r)
  skew   <- mean(((r - mu_r) / sg_r)^3)
  kurt   <- mean(((r - mu_r) / sg_r)^4) - 3
  
  list(
    Annual_Return  = round(ann_ret,  4),
    Annual_Vol     = round(ann_vol,  4),
    Sharpe_Ratio   = round(sharpe,   4),
    Sortino_Ratio  = round(sortino,  4),
    Calmar_Ratio   = round(calmar,   4),
    Max_Drawdown   = round(max_dd,   4),
    Hit_Rate       = round(hit_rate, 4),
    Skewness       = round(skew,     4),
    Excess_Kurtosis = round(kurt,    4),
    N_Obs          = T_
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Download Prices via quantmod
#'
#' Wraps \code{quantmod::getSymbols} for clean price downloads.
#'
#' @param symbols  Character vector of ticker symbols.
#' @param from     Date string "YYYY-MM-DD". Default "2020-01-01".
#' @param to       Date string. Default today.
#' @param src      Character. Data source. Default "yahoo".
#' @param return_type Character. "prices" or "returns". Default "returns".
#'
#' @return An xts object.
#'
#' @examples
#' \donttest{
#' prices <- download_prices(c("SPY","GLD","BTC-USD"), from="2021-01-01")
#' }
#'
#' @importFrom quantmod getSymbols Ad
#' @export
download_prices <- function(symbols,
                            from        = "2020-01-01",
                            to          = Sys.Date(),
                            src         = "yahoo",
                            return_type = "returns") {
  if (!requireNamespace("quantmod", quietly = TRUE))
    stop("Package 'quantmod' is needed.")
  
  env <- new.env()
  quantmod::getSymbols(symbols, src = src, from = from, to = to,
                       auto.assign = TRUE, env = env)
  
  prices <- do.call(cbind, lapply(symbols, function(s) {
    s_clean <- gsub("-", ".", s)
    tryCatch(
      quantmod::Ad(get(s_clean, envir = env)),
      error = function(e) {
        message("Could not get adjusted prices for ", s)
        NULL
      }
    )
  }))
  
  prices <- prices[, !sapply(prices, is.null)]
  colnames(prices) <- symbols[seq_len(ncol(prices))]
  
  if (return_type == "returns") {
    ret <- xts::xts(apply(prices, 2, function(p) {
      diff(log(as.numeric(p)))
    }), order.by = zoo::index(prices)[-1])
    colnames(ret) <- colnames(prices)
    return(ret)
  }
  prices
}

# ─────────────────────────────────────────────────────────────────────────────

#' Format Portfolio Weights
#'
#' Prints a formatted weight table with percentages.
#'
#' @param weights Named numeric vector of portfolio weights.
#' @param digits  Integer. Decimal places. Default 4.
#'
#' @return Invisibly returns the formatted data.frame.
#' @export
format_weights <- function(weights, digits = 4) {
  w  <- as.numeric(weights)
  nm <- names(weights)
  if (is.null(nm)) nm <- paste0("Asset", seq_along(w))
  
  df <- data.frame(
    Asset   = nm,
    Weight  = round(w, digits),
    Pct     = paste0(round(w * 100, 2), "%"),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$Weight, decreasing = TRUE), ]
  rownames(df) <- NULL
  print(df)
  invisible(df)
}
