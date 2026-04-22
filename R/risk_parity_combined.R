# ============================================================
#  risk_parity_combined.R  –  Risk Parity / Equal Risk Contribution
# ============================================================
#
#  Implements:
#    • risk_contribution()        – marginal & % risk contribution per asset
#    • risk_parity_weights()      – fast iterative ERC solver (covariance-only)
#    • equal_risk_contribution()  – full ERC solver with cyclical coord. descent
#    • risk_parity_portfolio()    – convenience wrapper with named budget support
#    • plot_risk_contribution()   – bar / pie visualisation of risk contributions
#
# ============================================================


# ─────────────────────────────────────────────────────────────────────────────

#' Compute Risk Contributions
#'
#' Computes the marginal and percentage risk contribution of each asset
#' to total portfolio volatility.
#'
#' @param weights    Numeric weight vector (length N).
#' @param cov_matrix N x N covariance matrix.
#'
#' @return A data.frame with columns: Asset, Weight, MargRC, RiskContrib, PercRC.
#'
#' @examples
#' Sig <- matrix(c(0.04, 0.02, 0.02, 0.09), 2, 2)
#' risk_contribution(c(0.5, 0.5), Sig)
#'
#' @export
risk_contribution <- function(weights, cov_matrix) {
  w   <- as.numeric(weights)
  Sig <- as.matrix(cov_matrix)
  n   <- length(w)
  nm  <- names(w)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))

  port_var  <- as.numeric(t(w) %*% Sig %*% w)
  port_vol  <- sqrt(port_var)
  marg_rc   <- as.numeric(Sig %*% w) / port_vol
  risk_cont <- w * marg_rc
  perc_rc   <- risk_cont / port_vol

  data.frame(
    Asset       = nm,
    Weight      = round(w, 6),
    MargRC      = round(marg_rc, 6),
    RiskContrib = round(risk_cont, 6),
    PercRC      = round(perc_rc, 4),
    stringsAsFactors = FALSE
  )
}


# ─────────────────────────────────────────────────────────────────────────────

#' Risk Parity Weights — Fast Iterative Solver
#'
#' Computes equal-risk-contribution weights directly from a covariance matrix
#' using a simple iterative proportional scaling algorithm. This is a
#' lightweight alternative to \code{equal_risk_contribution()} when only a
#' covariance matrix is available (no return series needed).
#'
#' @param covmat   Square numeric covariance matrix (N x N).
#' @param max_iter Integer. Maximum number of iterations. Default 1000.
#' @param tol      Numeric. Convergence tolerance on normalised risk
#'                 contribution deviation. Default 1e-8.
#'
#' @return A list with elements:
#'   \item{weights}{Named numeric vector of risk-parity weights.}
#'   \item{iterations}{Number of iterations until convergence.}
#'
#' @examples
#' Sig <- matrix(c(0.04, 0.02, 0.02, 0.09), 2, 2)
#' colnames(Sig) <- rownames(Sig) <- c("A", "B")
#' risk_parity_weights(Sig)
#'
#' @export
risk_parity_weights <- function(covmat, max_iter = 1000, tol = 1e-8) {
  Sigma <- as.matrix(covmat)
  if (ncol(Sigma) != nrow(Sigma)) stop("covmat must be a square matrix.")

  n <- ncol(Sigma)
  nm <- colnames(Sigma)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))

  w <- rep(1 / n, n)

  for (iter in seq_len(max_iter)) {
    m      <- as.numeric(Sigma %*% w)
    rc     <- w * m
    total  <- sum(rc)
    target <- total / n
    w_new  <- w * target / pmax(rc, 1e-12)
    w_new  <- pmax(w_new, 1e-10)
    w_new  <- w_new / sum(w_new)

    rc_new     <- w_new * as.numeric(Sigma %*% w_new)
    target_new <- mean(rc_new)

    if ((max(rc_new) - min(rc_new)) < tol) {
      w <- w_new
      names(w) <- nm
      return(list(weights = w, iterations = iter))
    }
    w <- w_new
  }

  # Fallback to unconstrained optimization if the iterative solver doesn't converge
  obj <- function(y) {
    w <- exp(y)
    w <- w / sum(w)
    rc <- w * as.numeric(Sigma %*% w)
    target <- mean(rc)
    sum((rc - target)^2)
  }
  opt <- stats::optim(rep(0, n), obj, method = "BFGS", control = list(maxit = 5000))
  w   <- exp(opt$par)
  w   <- w / sum(w)
  names(w) <- nm
  list(weights = w, iterations = max_iter)
}


# ─────────────────────────────────────────────────────────────────────────────

#' Equal Risk Contribution (Risk Parity) Portfolio
#'
#' Solves the equal-risk-contribution problem using cyclical coordinate
#' descent. Supports custom risk budgets. Each asset (by default) contributes
#' equally to total portfolio risk.
#'
#' @param returns  Numeric matrix (T x N) of asset returns.
#' @param budget   Numeric vector of risk budget weights (default: equal,
#'                 length N). Will be normalised to sum to 1.
#' @param freq     Integer. Periods per year. Default 252.
#' @param tol      Numeric. Convergence tolerance. Default 1e-8.
#' @param max_iter Integer. Maximum iterations. Default 1000.
#'
#' @return A list with elements: weights, risk_contrib, risk, return,
#'   budget, iterations, method.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(300 * 4, 0.0003, 0.01), 300, 4)
#' colnames(R) <- c("SPY", "GLD", "TLT", "VNQ")
#' rp <- equal_risk_contribution(R)
#' rp$weights
#'
#' @importFrom stats cov optim optimize complete.cases 
#' @export
equal_risk_contribution <- function(returns,
                                    budget   = NULL,
                                    freq     = 252,
                                    tol      = 1e-8,
                                    max_iter = 1000) {

  R   <- as.matrix(returns)
  R   <- R[complete.cases(R), ]
  n   <- ncol(R)
  nm  <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))
  if (is.null(budget)) budget <- rep(1 / n, n)
  budget <- budget / sum(budget)

  Sig <- cov(R) * freq
  mu  <- colMeans(R) * freq

  # Objective: sum_i (RC_i / sigma_p - b_i)^2
  obj <- function(x) {
    x      <- pmax(x, 1e-8)
    x      <- x / sum(x)
    port_v <- as.numeric(t(x) %*% Sig %*% x)
    port_s <- sqrt(port_v)
    marg   <- as.numeric(Sig %*% x) / port_s
    rc     <- x * marg / port_s
    sum((rc - budget)^2)
  }

  # Cyclical coordinate descent
  x <- rep(1 / n, n)
  for (iter in seq_len(max_iter)) {
    x_old <- x
    for (i in seq_len(n)) {
      f_i <- function(xi) {
        xi       <- max(xi, 1e-8)
        x_new    <- x
        x_new[i] <- xi
        x_new    <- x_new / sum(x_new)
        obj(x_new)
      }
      sol  <- stats::optimize(f_i, c(1e-8, 1))
      x[i] <- sol$minimum
      x    <- x / sum(x)
    }
    if (max(abs(x - x_old)) < tol) break
  }

  names(x) <- nm
  rc_df    <- risk_contribution(x, Sig)

  list(
    weights      = x,
    risk_contrib = rc_df,
    risk         = sqrt(t(x) %*% Sig %*% x)[1, 1],
    return       = sum(x * mu),
    budget       = budget,
    iterations   = iter,
    method       = "Equal Risk Contribution"
  )
}


# ─────────────────────────────────────────────────────────────────────────────

#' Risk Parity Portfolio (Convenience Wrapper)
#'
#' Alias for \code{equal_risk_contribution()} with named budget support.
#' Use this when you want to specify a custom (possibly named) risk budget.
#'
#' @param returns Numeric matrix (T x N) of asset returns.
#' @param budget  Named numeric vector. Risk budget per asset (sums to 1).
#'                Default is equal budget.
#' @param freq    Integer. Periods per year. Default 252.
#' @param ...     Additional arguments passed to \code{equal_risk_contribution()}.
#'
#' @return Same list as \code{equal_risk_contribution()}.
#'
#' @examples
#' set.seed(1)
#' R <- matrix(rnorm(300 * 3, 0.0003, 0.01), 300, 3)
#' colnames(R) <- c("Equity", "Bond", "Gold")
#' rp <- risk_parity_portfolio(R, budget = c(0.5, 0.3, 0.2))
#' rp$weights
#'
#' @export
risk_parity_portfolio <- function(returns, budget = NULL, freq = 252, ...) {
  equal_risk_contribution(returns, budget = budget, freq = freq, ...)
}


# ─────────────────────────────────────────────────────────────────────────────

#' Plot Risk Contributions
#'
#' Visualises portfolio weights alongside risk contributions using a bar chart
#' (side-by-side) or a pie chart.
#'
#' @param rp_obj Output from \code{equal_risk_contribution()} or
#'               \code{risk_parity_portfolio()}.
#' @param type   Character. \code{"bar"} (default) or \code{"pie"}.
#' @param title  Character. Plot title.
#'
#' @return A ggplot2 object.
#'
#' @importFrom ggplot2 ggplot aes geom_bar geom_col coord_flip coord_polar
#'   labs theme_minimal scale_fill_brewer scale_fill_manual theme element_text
#'   element_blank
#' @export
plot_risk_contribution <- function(rp_obj,
                                   type  = c("bar", "pie"),
                                   title = "Risk Contribution") {
  type <- match.arg(type)
  df   <- rp_obj$risk_contrib

  if (type == "bar") {
    df_long <- data.frame(
      Asset    = rep(df$Asset, 2),
      Value    = c(df$Weight, df$PercRC),
      Category = rep(c("Weight", "Risk Contribution %"), each = nrow(df))
    )
    p <- ggplot2::ggplot(df_long,
                         ggplot2::aes(x = Asset, y = Value, fill = Category)) +
      ggplot2::geom_col(position = "dodge", alpha = 0.85) +
      ggplot2::scale_fill_manual(
        values = c("Weight" = "#4cc9f0", "Risk Contribution %" = "#f72585")) +
      ggplot2::coord_flip() +
      ggplot2::labs(title = title, x = "", y = "Proportion", fill = "") +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  } else {
    p <- ggplot2::ggplot(df,
                         ggplot2::aes(x = "", y = PercRC, fill = Asset)) +
      ggplot2::geom_bar(stat = "identity", width = 1) +
      ggplot2::coord_polar("y") +
      ggplot2::scale_fill_brewer(palette = "Set2") +
      ggplot2::labs(title = title, x = "", y = "") +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(axis.text  = ggplot2::element_blank(),
                     plot.title = ggplot2::element_text(face = "bold"))
  }
  p
}
