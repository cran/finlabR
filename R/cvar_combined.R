# ============================================================
#  cvar_combined.R  –  Conditional Value-at-Risk (CVaR) Toolkit
# ============================================================
#
#  Implements:
#    • portfolio_cvar()     – compute CVaR for a given weight vector
#    • minimize_cvar()      – optimise weights to minimise CVaR (multi-restart)
#    • cvar_minimize()      – lightweight CVaR minimiser (softmax / L-BFGS-B)
#    • cvar_frontier()      – trace CVaR-return frontier
#    • plot_cvar_frontier() – visualise CVaR frontier
#    • var_cvar_analysis()  – full VaR/CVaR report
#
# ============================================================


# ── Internal helpers ──────────────────────────────────────────────────────────

#' @keywords internal
.as_matrix <- function(x) {
  if (is.data.frame(x)) x <- as.matrix(x)
  storage.mode(x) <- "double"
  x[stats::complete.cases(x), , drop = FALSE]
}

#' @keywords internal
.softmax <- function(x) {
  e <- exp(x - max(x))
  e / sum(e)
}

#' @keywords internal
.cvar_loss <- function(port_returns, alpha) {
  var_ <- stats::quantile(port_returns, 1 - alpha, names = FALSE)
  -mean(port_returns[port_returns <= var_])
}

#' @keywords internal
.safe_colnames <- function(x) {
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(ncol(x)))
  nm
}


# ─────────────────────────────────────────────────────────────────────────────

#' Portfolio CVaR (Expected Shortfall)
#'
#' Computes the Conditional Value-at-Risk (CVaR / Expected Shortfall)
#' for a given weight vector using historical simulation.
#'
#' @param returns Numeric matrix (T x N) of asset returns.
#' @param weights Numeric vector of portfolio weights (length N).
#' @param alpha   Confidence level (e.g. 0.95). Default 0.95.
#' @param method  Character. "historical", "parametric", or "monte_carlo".
#' @param n_sim   Integer. Number of MC simulations (if method = "monte_carlo").
#'
#' @return A named numeric vector: VaR, CVaR (both as positive loss figures).
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(500 * 4, 0.0003, 0.012), 500, 4)
#' w <- c(0.25, 0.25, 0.25, 0.25)
#' portfolio_cvar(R, w, alpha = 0.95)
#'
#' @importFrom stats quantile cov  rnorm
#' @export
portfolio_cvar <- function(returns,
                           weights,
                           alpha  = 0.95,
                           method = c("historical", "parametric", "monte_carlo"),
                           n_sim  = 10000) {

  method  <- match.arg(method)
  R       <- as.matrix(returns)
  R       <- R[complete.cases(R), ]
  weights <- weights / sum(weights)      # normalise
  port_r  <- R %*% weights              # T x 1 portfolio returns

  if (method == "historical") {
    var_h  <- -stats::quantile(port_r, 1 - alpha, names = FALSE)
    cvar_h <- -mean(port_r[port_r <= -var_h])
    return(c(VaR = var_h, CVaR = cvar_h))
  }

  if (method == "parametric") {
    mu_p  <- mean(port_r)
    sd_p  <- sd(port_r)
    z     <- stats::qnorm(1 - alpha)
    var_p <- -(mu_p + z * sd_p)
    cvar_p <- -(mu_p - sd_p * stats::dnorm(z) / (1 - alpha))
    return(c(VaR = var_p, CVaR = cvar_p))
  }

  if (method == "monte_carlo") {
    mu_p  <- mean(port_r)
    sd_p  <- sd(port_r)
    sim   <- stats::rnorm(n_sim, mu_p, sd_p)
    var_m <- -stats::quantile(sim, 1 - alpha, names = FALSE)
    cvar_m <- -mean(sim[sim <= -var_m])
    return(c(VaR = var_m, CVaR = cvar_m))
  }
}


# ─────────────────────────────────────────────────────────────────────────────

#' Minimise Portfolio CVaR (Multi-Restart)
#'
#' Uses the Rockafellar-Uryasev linear programming reformulation of CVaR
#' minimisation with multiple random restarts via \code{stats::optim}.
#'
#' @param returns     Numeric matrix (T x N) of asset returns.
#' @param alpha       Confidence level. Default 0.95.
#' @param target_ret  Optional numeric. Minimum target return constraint.
#' @param allow_short Logical. Default FALSE.
#' @param freq        Integer. Periods per year. Default 252.
#' @param n_restarts  Integer. Number of random restarts. Default 5.
#'
#' @return A list: weights, CVaR, VaR, return, risk.
#'
#' @examples
#' set.seed(1)
#' R <- matrix(rnorm(300 * 5, 0.0004, 0.011), 300, 5)
#' colnames(R) <- paste0("Asset", 1:5)
#' result <- minimize_cvar(R, alpha = 0.95)
#' result$CVaR
#'
#' @importFrom stats optim cov
#' @export
minimize_cvar <- function(returns,
                          alpha       = 0.95,
                          target_ret  = NULL,
                          allow_short = FALSE,
                          freq        = 252,
                          n_restarts  = 5) {

  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  n  <- ncol(R)
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))

  mu  <- colMeans(R) * freq
  Sig <- cov(R) * freq

  cvar_obj <- function(w) {
    w      <- pmax(w, if (allow_short) -1 else 0)
    w      <- w / sum(abs(w))
    port_r <- R %*% w
    var_   <- stats::quantile(port_r, 1 - alpha, names = FALSE)
    losses <- pmax(-port_r - var_, 0)
    cvar   <- var_ - mean(losses) / (1 - alpha)    # Rockafellar form
    penalty <- 1e4 * (sum(w) - 1)^2
    if (!is.null(target_ret)) {
      pen_ret <- 1e4 * max(0, target_ret - sum(w * mu))^2
      penalty <- penalty + pen_ret
    }
    -var_ + mean(losses) / (1 - alpha) + penalty
  }

  best <- Inf; best_w <- rep(1/n, n)
  lo <- if (allow_short) rep(-1, n) else rep(0, n)
  hi <- rep(1, n)

  for (i in seq_len(n_restarts)) {
    w0 <- stats::runif(n, 0, 1); w0 <- w0 / sum(w0)
    sol <- tryCatch(
      stats::optim(w0, cvar_obj, method = "L-BFGS-B",
                   lower = lo, upper = hi),
      error = function(e) list(value = Inf)
    )
    if (sol$value < best) {
      best   <- sol$value
      best_w <- sol$par
    }
  }

  best_w <- best_w / sum(best_w)
  names(best_w) <- nm
  cv <- portfolio_cvar(R, best_w, alpha, "historical")

  list(
    weights = best_w,
    CVaR    = cv["CVaR"],
    VaR     = cv["VaR"],
    return  = sum(best_w * mu),
    risk    = sqrt(t(best_w) %*% Sig %*% best_w)[1, 1],
    alpha   = alpha,
    method  = "CVaR Minimisation"
  )
}


# ─────────────────────────────────────────────────────────────────────────────

#' CVaR-Minimising Portfolio (Softmax / Lightweight)
#'
#' A simpler CVaR minimiser. For long-only portfolios the weights are
#' parameterised through a softmax transformation so the simplex constraint
#' is satisfied automatically (BFGS). For short-selling the weights are
#' optimised directly with box constraints and a quadratic penalty for
#' \eqn{\sum w = 1} (L-BFGS-B).
#'
#' @param returns     Matrix/data.frame of asset returns (T x N).
#' @param alpha       Confidence level (e.g. 0.95). Default 0.95.
#' @param allow_short Logical. Allow short positions. Default FALSE.
#' @param bounds      Length-2 numeric vector of \code{[lower, upper]} weight
#'                    bounds when \code{allow_short = TRUE}. Default \code{c(-1, 1)}.
#' @param penalty     Quadratic penalty weight for the sum-to-one constraint
#'                    when \code{allow_short = TRUE}. Default 1000.
#' @param max_iter    Maximum iterations passed to \code{stats::optim}. Default 500.
#'
#' @return A list with elements:
#'   \item{weights}{Named numeric vector of portfolio weights.}
#'   \item{cvar}{Scalar CVaR value at the optimal portfolio.}
#'
#' @examples
#' set.seed(7)
#' R <- matrix(rnorm(400 * 4, 0.0003, 0.01), 400, 4)
#' colnames(R) <- c("A", "B", "C", "D")
#' res <- cvar_minimize(R)
#' res$weights
#' res$cvar
#'
#' @export
cvar_minimize <- function(returns,
                          alpha       = 0.95,
                          allow_short = FALSE,
                          bounds      = c(-1, 1),
                          penalty     = 1000,
                          max_iter    = 500) {

  rets     <- .as_matrix(returns)
  n_assets <- ncol(rets)

  if (!allow_short) {
    obj_softmax <- function(x) {
      w    <- .softmax(x)
      port <- as.numeric(rets %*% w)
      .cvar_loss(port, alpha)
    }
    res <- stats::optim(rep(0, n_assets), obj_softmax, method = "BFGS",
                        control = list(maxit = max_iter))
    w <- .softmax(res$par)

  } else {
    if (length(bounds) != 2) stop("bounds must be a length-2 numeric vector.")
    obj_bounds <- function(w) {
      port <- as.numeric(rets %*% w)
      cvar <- .cvar_loss(port, alpha)
      penalty * (sum(w) - 1)^2 + cvar
    }
    res <- stats::optim(rep(1 / n_assets, n_assets), obj_bounds,
                        method   = "L-BFGS-B",
                        lower    = bounds[1],
                        upper    = bounds[2],
                        control  = list(maxit = max_iter))
    w <- res$par / sum(res$par)
  }

  names(w) <- .safe_colnames(rets)
  port     <- as.numeric(rets %*% w)
  list(weights = w, cvar = .cvar_loss(port, alpha))
}


# ─────────────────────────────────────────────────────────────────────────────

#' CVaR-Return Frontier
#'
#' Sweeps over target returns to build a CVaR-efficient frontier.
#'
#' @param returns  Numeric matrix of asset returns.
#' @param alpha    Confidence level. Default 0.95.
#' @param n_points Integer. Number of frontier points. Default 30.
#' @param freq     Integer. Periods per year. Default 252.
#'
#' @return A data.frame with columns: Return, Risk, CVaR, VaR, Sharpe, weights.
#'
#' @export
cvar_frontier <- function(returns,
                          alpha    = 0.95,
                          n_points = 30,
                          freq     = 252) {

  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  mu <- colMeans(R) * freq

  ret_min <- min(mu) * 0.5
  ret_max <- max(mu) * 0.95
  targets <- seq(ret_min, ret_max, length.out = n_points)

  rows <- lapply(targets, function(tgt) {
    res <- tryCatch(
      minimize_cvar(R, alpha = alpha, target_ret = tgt, freq = freq,
                    n_restarts = 3),
      error = function(e) NULL
    )
    if (is.null(res)) return(NULL)
    data.frame(
      Return = res$return,
      Risk   = res$risk,
      CVaR   = as.numeric(res$CVaR),
      VaR    = as.numeric(res$VaR),
      Sharpe = res$return / res$risk,
      t(res$weights)
    )
  })

  do.call(rbind, rows[!sapply(rows, is.null)])
}


# ─────────────────────────────────────────────────────────────────────────────

#' Plot CVaR Frontier
#'
#' @param cvar_obj Output from \code{cvar_frontier()}.
#' @param title    Character. Plot title.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_line geom_point labs theme_minimal
#'   scale_color_gradient theme element_text
#' @export
plot_cvar_frontier <- function(cvar_obj,
                               title = "CVaR-Efficient Frontier") {
  df <- cvar_obj
  ggplot2::ggplot(df, ggplot2::aes(x = CVaR, y = Return, colour = Sharpe)) +
    ggplot2::geom_line(size = 1.2) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_color_gradient(low  = "#d62828", high = "#f4d35e",
                                  name = "Sharpe") +
    ggplot2::labs(title = title,
                  x     = "Portfolio CVaR (Expected Shortfall)",
                  y     = "Annualised Return") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}


# ─────────────────────────────────────────────────────────────────────────────

#' Full VaR / CVaR Portfolio Analysis
#'
#' Computes VaR and CVaR using three methods and returns a comprehensive report.
#'
#' @param returns Numeric matrix (T x N) of asset returns.
#' @param weights Numeric vector of portfolio weights.
#' @param alphas  Numeric vector of confidence levels. Default c(0.90, 0.95, 0.99).
#' @param n_sim   Integer. MC simulations. Default 50000.
#' @param freq    Integer. Periods per year. Default 252.
#'
#' @return A list with tables and ggplot objects.
#'
#' @importFrom ggplot2 ggplot aes geom_histogram geom_vline labs theme_minimal
#'   after_stat scale_fill_manual
#' @export
var_cvar_analysis <- function(returns,
                              weights,
                              alphas = c(0.90, 0.95, 0.99),
                              n_sim  = 50000,
                              freq   = 252) {

  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  weights <- weights / sum(weights)
  port_r  <- R %*% weights

  methods <- c("historical", "parametric", "monte_carlo")

  results_list <- lapply(alphas, function(a) {
    lapply(methods, function(m) {
      cv <- portfolio_cvar(R, weights, a, m, n_sim)
      data.frame(Alpha  = a,
                 Method = m,
                 VaR    = round(cv["VaR"],  5),
                 CVaR   = round(cv["CVaR"], 5))
    })
  })

  summary_table <- do.call(rbind,
                            lapply(results_list, function(x) do.call(rbind, x)))
  rownames(summary_table) <- NULL

  # Distribution plot
  port_df <- data.frame(ret = as.numeric(port_r))
  var_95  <- -stats::quantile(port_r, 0.05)

  dist_plot <- ggplot2::ggplot(port_df, ggplot2::aes(x = ret)) +
    ggplot2::geom_histogram(ggplot2::aes(fill = ret < -var_95),
                            bins = 80, alpha = 0.8) +
    ggplot2::scale_fill_manual(
      values = c("FALSE" = "#4cc9f0", "TRUE" = "#e63946"),
      labels = c("Normal returns", "Tail losses"),
      name   = ""
    ) +
    ggplot2::geom_vline(xintercept = -var_95, colour = "#f72585",
                        linetype = "dashed", size = 1) +
    ggplot2::labs(title = "Portfolio Return Distribution with VaR (95%)",
                  x = "Portfolio Return", y = "Count") +
    ggplot2::theme_minimal(base_size = 13)

  list(
    summary      = summary_table,
    port_returns = port_r,
    dist_plot    = dist_plot,
    ann_return   = mean(port_r) * freq,
    ann_vol      = sd(port_r) * sqrt(freq)
  )
}
