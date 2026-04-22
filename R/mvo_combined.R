# ============================================================
#  mvo_combined.R  -  Mean-Variance Optimization (MVO)
# ============================================================
#
#  Implements:
#    * compute_efficient_frontier()  - full frontier via QP (annualised)
#    * max_sharpe_portfolio()        - tangency portfolio via L-BFGS-B
#    * min_variance_portfolio()      - global minimum-variance via QP
#    * plot_efficient_frontier()     - ggplot2 frontier visualisation
#    * mvo_summary()                 - formatted summary of key portfolios
#    * mvo_min_variance()            - lightweight GMV (raw-scale, quadprog)
#    * mvo_efficient_frontier()      - frontier scan (raw-scale, quadprog)
#    * mvo_max_sharpe()              - max-Sharpe via frontier scan
#
# ============================================================


# -- Internal helpers ----------------------------------------------------------

#' @keywords internal
.as_matrix <- function(x) {
  if (is.data.frame(x)) x <- as.matrix(x)
  storage.mode(x) <- "double"
  x[stats::complete.cases(x), , drop = FALSE]
}

#' @keywords internal
.safe_colnames <- function(x) {
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(ncol(x)))
  nm
}

#' @keywords internal
.qp_min_var <- function(Sig, n, allow_short) {
  Dmat <- 2 * Sig
  dvec <- rep(0, n)
  Amat <- matrix(rep(1, n), n, 1)
  bvec <- 1
  if (!allow_short) {
    Amat <- cbind(Amat, diag(n))
    bvec <- c(1, rep(0, n))
  }
  quadprog::solve.QP(Dmat, dvec, Amat, bvec, meq = 1)$solution
}

#' @keywords internal
.qp_target_return <- function(Sig, mu, target, n, allow_short) {
  Dmat <- 2 * Sig
  dvec <- rep(0, n)
  Amat <- cbind(rep(1, n), mu)
  bvec <- c(1, target)
  if (!allow_short) {
    Amat <- cbind(Amat, diag(n))
    bvec <- c(bvec, rep(0, n))
  }
  quadprog::solve.QP(Dmat, dvec, Amat, bvec, meq = 2)$solution
}


# -----------------------------------------------------------------------------

#' Compute the Efficient Frontier
#'
#' Solves a sequence of minimum-variance QP problems (via quadprog) across a
#' grid of target returns to trace the efficient frontier. Returns and risk
#' are annualised.
#'
#' @param returns     Numeric matrix or xts of asset returns (T x N).
#' @param n_points    Integer. Number of frontier points. Default 100.
#' @param allow_short Logical. Allow short selling? Default FALSE.
#' @param risk_free   Numeric. Risk-free rate (annualised). Default 0.
#' @param freq        Integer. Periods per year (252 = daily, 12 = monthly).
#'                    Default 252.
#'
#' @return A list with:
#'   \item{frontier}{data.frame of Return, Risk, Sharpe, and asset weights.}
#'   \item{cov_matrix}{Annualised sample covariance matrix.}
#'   \item{mu}{Annualised expected return vector.}
#'   \item{assets}{Asset names.}
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(500 * 5, 0.0005, 0.01), 500, 5)
#' colnames(R) <- paste0("Asset", 1:5)
#' ef <- compute_efficient_frontier(R)
#' head(ef$frontier)
#'
#' @importFrom quadprog solve.QP
#' @importFrom stats cov complete.cases 
#' @export
compute_efficient_frontier <- function(returns,
                                       n_points    = 100,
                                       allow_short = FALSE,
                                       risk_free   = 0,
                                       freq        = 252) {

  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  n  <- ncol(R)
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))

  mu  <- colMeans(R) * freq
  Sig <- cov(R)      * freq

  w_min   <- .qp_min_var(Sig, n, allow_short)
  ret_min <- sum(w_min * mu)
  ret_max <- max(mu)
  targets <- seq(ret_min, ret_max, length.out = n_points)

  frontier <- lapply(targets, function(tgt) {
    w <- tryCatch(
      .qp_target_return(Sig, mu, tgt, n, allow_short),
      error = function(e) NULL
    )
    if (is.null(w)) return(NULL)
    port_ret <- sum(w * mu)
    port_sd  <- sqrt(t(w) %*% Sig %*% w)[1, 1]
    data.frame(
      Return = port_ret,
      Risk   = port_sd,
      Sharpe = (port_ret - risk_free) / port_sd,
      t(setNames(as.numeric(w), nm))
    )
  })

  frontier <- do.call(rbind, frontier[!sapply(frontier, is.null)])

  list(
    frontier   = frontier,
    cov_matrix = Sig,
    mu         = mu,
    n          = n,
    assets     = nm,
    freq       = freq,
    risk_free  = risk_free
  )
}


# -----------------------------------------------------------------------------

#' Maximum Sharpe Ratio Portfolio
#'
#' Finds the tangency portfolio by minimising negative Sharpe ratio via
#' L-BFGS-B optimisation with box constraints.
#'
#' @param returns     Numeric matrix or xts of asset returns (T x N).
#' @param risk_free   Numeric. Annualised risk-free rate. Default 0.02.
#' @param freq        Integer. Periods per year. Default 252.
#' @param allow_short Logical. Allow short selling? Default FALSE.
#'
#' @return A list: weights, return, risk, sharpe, method.
#'
#' @examples
#' set.seed(1)
#' R <- matrix(rnorm(252 * 4, 0.0003, 0.012), 252, 4)
#' colnames(R) <- c("SPY", "GLD", "BTC", "BND")
#' ms <- max_sharpe_portfolio(R, risk_free = 0.05)
#' ms$sharpe
#'
#' @importFrom stats optim complete.cases  cov
#' @export
max_sharpe_portfolio <- function(returns,
                                 risk_free   = 0.02,
                                 freq        = 252,
                                 allow_short = FALSE) {

  R   <- as.matrix(returns)
  R   <- R[complete.cases(R), ]
  n   <- ncol(R)
  nm  <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))

  mu  <- colMeans(R) * freq
  Sig <- cov(R)      * freq

  neg_sharpe <- function(w) {
    w  <- w / sum(w)
    pr <- sum(w * mu)
    ps <- sqrt(t(w) %*% Sig %*% w)[1, 1]
    -(pr - risk_free) / ps
  }

  w0  <- rep(1 / n, n)
  lo  <- if (allow_short) rep(-1, n) else rep(0, n)
  hi  <- rep(1, n)

  sol   <- stats::optim(w0, neg_sharpe, method = "L-BFGS-B",
                        lower = lo, upper = hi)
  w_opt <- sol$par / sum(sol$par)
  names(w_opt) <- nm
  pr <- sum(w_opt * mu)
  ps <- sqrt(t(w_opt) %*% Sig %*% w_opt)[1, 1]

  list(
    weights = w_opt,
    return  = pr,
    risk    = ps,
    sharpe  = (pr - risk_free) / ps,
    method  = "Maximum Sharpe Ratio"
  )
}


# -----------------------------------------------------------------------------

#' Global Minimum Variance Portfolio
#'
#' Solves the unconstrained (or long-only) minimum-variance QP problem.
#' Returns and risk are annualised.
#'
#' @param returns     Numeric matrix or xts of asset returns (T x N).
#' @param freq        Integer. Periods per year. Default 252.
#' @param allow_short Logical. Allow short selling? Default FALSE.
#'
#' @return A list: weights, return, risk, sharpe, method.
#'
#' @examples
#' set.seed(7)
#' R <- matrix(rnorm(252 * 6, 0.0002, 0.01), 252, 6)
#' colnames(R) <- paste0("A", 1:6)
#' mv <- min_variance_portfolio(R)
#' mv$risk
#'
#' @importFrom quadprog solve.QP
#' @importFrom stats cov complete.cases 
#' @export
min_variance_portfolio <- function(returns,
                                   freq        = 252,
                                   allow_short = FALSE) {

  R   <- as.matrix(returns)
  R   <- R[complete.cases(R), ]
  n   <- ncol(R)
  nm  <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))

  mu  <- colMeans(R) * freq
  Sig <- cov(R)      * freq

  w        <- .qp_min_var(Sig, n, allow_short)
  names(w) <- nm
  pr       <- sum(w * mu)
  ps       <- sqrt(t(w) %*% Sig %*% w)[1, 1]

  list(
    weights = w,
    return  = pr,
    risk    = ps,
    sharpe  = pr / ps,
    method  = "Minimum Variance"
  )
}


# -----------------------------------------------------------------------------

#' Plot the Efficient Frontier
#'
#' Visualises the efficient frontier with optional overlays for max-Sharpe
#' and min-variance portfolios, and individual asset positions.
#'
#' @param ef_obj               Output from \code{compute_efficient_frontier()}.
#' @param highlight_portfolios Logical. Overlay max-Sharpe and min-var
#'                             portfolios. Default TRUE.
#' @param risk_free            Numeric. Risk-free rate. Default 0.02.
#' @param show_assets          Logical. Show individual assets. Default TRUE.
#' @param title                Character. Plot title.
#'
#' @return A ggplot2 object.
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_text
#'   scale_color_gradient labs theme_minimal theme element_text
#' @export
plot_efficient_frontier <- function(ef_obj,
                                    highlight_portfolios = TRUE,
                                    risk_free            = 0.02,
                                    show_assets          = TRUE,
                                    title                = "Efficient Frontier") {

  frontier <- ef_obj$frontier
  if (is.null(frontier)) stop("ef_obj must contain a frontier data.frame.")

  if (all(c("Risk", "Return", "Sharpe") %in% names(frontier))) {
    plot_df <- frontier[, c("Risk", "Return", "Sharpe")]
  } else if (all(c("vol", "target_return", "sharpe") %in% names(frontier))) {
    plot_df <- data.frame(
      Risk   = frontier$vol,
      Return = frontier$target_return,
      Sharpe = frontier$sharpe
    )
  } else {
    stop("frontier must have columns (Risk, Return, Sharpe) or (vol, target_return, sharpe).")
  }

  mu <- ef_obj$mu
  nm <- ef_obj$assets
  Sig <- ef_obj$cov_matrix
  if (is.null(Sig)) Sig <- ef_obj$Sigma

  p <- ggplot2::ggplot(plot_df,
                       ggplot2::aes(x = Risk, y = Return, colour = Sharpe)) +
    ggplot2::geom_line(size = 1.2) +
    ggplot2::scale_color_gradient(low  = "#1a6faf", high = "#f4a52d",
                                  name = "Sharpe\nRatio") +
    ggplot2::labs(title = title,
                  x     = "Annualised Volatility (Risk)",
                  y     = "Annualised Return") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  if (show_assets) {
    if (is.null(Sig) || is.null(mu)) {
      show_assets <- FALSE
    } else {
      if (is.null(nm)) nm <- colnames(Sig)
      if (is.null(nm)) nm <- paste0("Asset", seq_along(mu))
      asset_df <- data.frame(Risk = sqrt(diag(Sig)), Return = mu, Label = nm)
    }
  }

  if (show_assets) {
    p <- p +
      ggplot2::geom_point(data = asset_df,
                          ggplot2::aes(x = Risk, y = Return),
                          colour = "black", shape = 17, size = 3,
                          inherit.aes = FALSE) +
      ggplot2::geom_text(data = asset_df,
                         ggplot2::aes(x = Risk, y = Return, label = Label),
                         vjust = -0.8, size = 3.5, colour = "black",
                         inherit.aes = FALSE)
  }

  if (highlight_portfolios) {
    max_s_idx <- which.max(plot_df$Sharpe)
    min_v_idx <- which.min(plot_df$Risk)
    pts       <- plot_df[c(max_s_idx, min_v_idx), ]
    pts$Label <- c("Max Sharpe", "Min Variance")
    p <- p +
      ggplot2::geom_point(data = pts,
                          ggplot2::aes(x = Risk, y = Return),
                          colour = c("#e63946", "#2dc653"),
                          shape = 8, size = 5,
                          inherit.aes = FALSE) +
      ggplot2::geom_text(data = pts,
                         ggplot2::aes(x = Risk, y = Return, label = Label),
                         hjust = -0.1, size = 3.5,
                         colour = c("#e63946", "#2dc653"),
                         inherit.aes = FALSE)
  }
  p
}


# -----------------------------------------------------------------------------

#' MVO Summary
#'
#' Prints a formatted summary of the max-Sharpe and min-variance portfolios
#' derived from an efficient frontier object.
#'
#' @param ef_obj   Output of \code{compute_efficient_frontier()}.
#' @param risk_free Numeric. Risk-free rate. Default 0.02.
#'
#' @return Invisibly returns a list with max_sharpe and min_variance rows.
#' @export
mvo_summary <- function(ef_obj, risk_free = 0.02) {
  frontier <- ef_obj$frontier
  ms_idx   <- which.max(frontier$Sharpe)
  mv_idx   <- which.min(frontier$Risk)
  wt_cols  <- ef_obj$assets

  cat("=======================================\n")
  cat("  MEAN-VARIANCE OPTIMIZATION SUMMARY   \n")
  cat("=======================================\n\n")

  cat("-- Max Sharpe Portfolio ----------------\n")
  cat(sprintf("  Return     : %.4f\n", frontier$Return[ms_idx]))
  cat(sprintf("  Risk       : %.4f\n", frontier$Risk[ms_idx]))
  cat(sprintf("  Sharpe     : %.4f\n", frontier$Sharpe[ms_idx]))
  w <- as.numeric(frontier[ms_idx, wt_cols]); names(w) <- wt_cols
  cat("  Weights    :\n"); print(round(w, 4))

  cat("\n-- Min Variance Portfolio --------------\n")
  cat(sprintf("  Return     : %.4f\n", frontier$Return[mv_idx]))
  cat(sprintf("  Risk       : %.4f\n", frontier$Risk[mv_idx]))
  cat(sprintf("  Sharpe     : %.4f\n", frontier$Sharpe[mv_idx]))
  w2 <- as.numeric(frontier[mv_idx, wt_cols]); names(w2) <- wt_cols
  cat("  Weights    :\n"); print(round(w2, 4))
  cat("\n")

  invisible(list(
    max_sharpe   = frontier[ms_idx, ],
    min_variance = frontier[mv_idx, ]
  ))
}


# -----------------------------------------------------------------------------

#' Minimum Variance Portfolio - Lightweight (Raw Scale)
#'
#' A simpler GMV solver that works on raw (non-annualised) return scale.
#' Uses \code{quadprog} directly with a ridge-regularised covariance matrix.
#' Prefer \code{min_variance_portfolio()} for annualised results.
#'
#' @param returns     Matrix or data.frame of asset returns (T x N).
#' @param allow_short Logical. Allow short selling? Default FALSE.
#'
#' @return A list: weights, mean (raw-scale), vol (raw-scale).
#'
#' @examples
#' set.seed(3)
#' R <- matrix(rnorm(300 * 4, 0.0003, 0.01), 300, 4)
#' colnames(R) <- c("A", "B", "C", "D")
#' mvo_min_variance(R)
#'
#' @importFrom quadprog solve.QP
#' @importFrom stats cov
#' @export
mvo_min_variance <- function(returns, allow_short = FALSE) {
  rets  <- .as_matrix(returns)
  mu    <- colMeans(rets, na.rm = TRUE)
  Sigma <- stats::cov(rets, use = "pairwise.complete.obs")
  n     <- ncol(rets)
  Sigma <- Sigma + diag(1e-8, n)

  if (!allow_short) {
    Amat <- cbind(rep(1, n), diag(n))
    bvec <- c(1, rep(0, n))
    res  <- quadprog::solve.QP(Dmat = Sigma, dvec = rep(0, n),
                               Amat = Amat, bvec = bvec, meq = 1)
  } else {
    Amat <- matrix(rep(1, n), ncol = 1)
    bvec <- 1
    res  <- quadprog::solve.QP(Dmat = Sigma, dvec = rep(0, n),
                               Amat = Amat, bvec = bvec, meq = 1)
  }

  w        <- as.numeric(res$solution)
  names(w) <- .safe_colnames(rets)
  list(
    weights = w,
    mean    = sum(w * mu),
    vol     = sqrt(as.numeric(t(w) %*% Sigma %*% w))
  )
}


# -----------------------------------------------------------------------------

#' Efficient Frontier - Lightweight Scan (Raw Scale)
#'
#' Traces the efficient frontier by solving a target-return QP at each point.
#' Works on raw (non-annualised) return scale. Prefer
#' \code{compute_efficient_frontier()} for annualised, production-grade output.
#'
#' @param returns        Matrix or data.frame of asset returns (T x N).
#' @param n              Integer. Number of frontier points. Default 50.
#' @param rf             Numeric. Risk-free rate for Sharpe. Default 0.
#' @param allow_short    Logical. Default FALSE.
#' @param target_returns Optional numeric vector of specific target returns.
#'
#' @return A list: frontier (data.frame), weights (list), mu, Sigma.
#'
#' @examples
#' set.seed(5)
#' R <- matrix(rnorm(300 * 4, 0.0003, 0.01), 300, 4)
#' colnames(R) <- c("A", "B", "C", "D")
#' ef <- mvo_efficient_frontier(R, n = 30)
#' head(ef$frontier)
#'
#' @importFrom quadprog solve.QP
#' @importFrom stats cov
#' @export
mvo_efficient_frontier <- function(returns, n = 50, rf = 0,
                                   allow_short = FALSE,
                                   target_returns = NULL) {
  rets     <- .as_matrix(returns)
  mu       <- colMeans(rets, na.rm = TRUE)
  Sigma    <- stats::cov(rets, use = "pairwise.complete.obs")
  n_assets <- ncol(rets)
  Sigma    <- Sigma + diag(1e-8, n_assets)

  if (is.null(target_returns))
    target_returns <- seq(min(mu), max(mu), length.out = n)

  weights_list <- vector("list", length(target_returns))
  vol_vec      <- rep(NA_real_, length(target_returns))

  for (i in seq_along(target_returns)) {
    target <- target_returns[i]
    if (!allow_short) {
      Amat <- cbind(rep(1, n_assets), mu, diag(n_assets))
      bvec <- c(1, target, rep(0, n_assets))
      meq  <- 2
    } else {
      Amat <- cbind(rep(1, n_assets), mu)
      bvec <- c(1, target)
      meq  <- 2
    }
    res <- tryCatch(
      quadprog::solve.QP(Dmat = Sigma, dvec = rep(0, n_assets),
                         Amat = Amat, bvec = bvec, meq = meq),
      error = function(e) NULL
    )
    if (!is.null(res)) {
      w                <- as.numeric(res$solution)
      w                <- w / sum(w)
      weights_list[[i]] <- w
      vol_vec[i]       <- sqrt(as.numeric(t(w) %*% Sigma %*% w))
    } else {
      weights_list[[i]] <- rep(NA_real_, n_assets)
      vol_vec[i]        <- NA_real_
    }
  }

  frontier <- data.frame(
    target_return = target_returns,
    vol           = vol_vec,
    sharpe        = (target_returns - rf) / vol_vec
  )
  list(frontier = frontier, weights = weights_list, mu = mu, Sigma = Sigma)
}


# -----------------------------------------------------------------------------

#' Maximum Sharpe Portfolio - Frontier Scan
#'
#' Identifies the max-Sharpe portfolio by scanning the efficient frontier
#' computed via \code{mvo_efficient_frontier()}. A simpler alternative to
#' \code{max_sharpe_portfolio()} when a frontier object is already available.
#'
#' @param returns     Matrix or data.frame of asset returns (T x N).
#' @param rf          Numeric. Risk-free rate. Default 0.
#' @param allow_short Logical. Default FALSE.
#' @param n           Integer. Number of frontier points. Default 50.
#'
#' @return A list: weights, mean (raw-scale), vol (raw-scale), sharpe.
#'
#' @examples
#' set.seed(9)
#' R <- matrix(rnorm(300 * 4, 0.0003, 0.01), 300, 4)
#' colnames(R) <- c("A", "B", "C", "D")
#' mvo_max_sharpe(R)
#'
#' @export
mvo_max_sharpe <- function(returns, rf = 0, allow_short = FALSE, n = 50) {
  ef     <- mvo_efficient_frontier(returns, n = n, rf = rf,
                                   allow_short = allow_short)
  sharpe <- ef$frontier$sharpe
  idx    <- which.max(sharpe)

  if (length(idx) == 0 || is.na(sharpe[idx])) {
    w <- rep(NA_real_, ncol(.as_matrix(returns)))
    return(list(weights = w, mean = NA_real_, vol = NA_real_,
                sharpe = NA_real_))
  }

  w        <- ef$weights[[idx]]
  names(w) <- .safe_colnames(.as_matrix(returns))
  list(
    weights = w,
    mean    = ef$frontier$target_return[idx],
    vol     = ef$frontier$vol[idx],
    sharpe  = sharpe[idx]
  )
}
