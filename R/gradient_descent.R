# ============================================================
#  R/gradient_descent.R  –  Gradient Descent Portfolio Optimisation
# ============================================================

#' Gradient Descent Minimum Variance Portfolio
#'
#' Minimises portfolio variance using projected gradient descent with
#' simplex projection (long-only constraint).
#'
#' @param returns   Numeric matrix (T x N) of asset returns.
#' @param lr        Numeric. Learning rate. Default 0.01.
#' @param max_iter  Integer. Max iterations. Default 2000.
#' @param tol       Numeric. Convergence tolerance. Default 1e-8.
#' @param freq      Integer. Periods per year. Default 252.
#' @param momentum  Numeric. Momentum parameter (0 = vanilla GD). Default 0.9.
#' @param verbose   Logical. Print iteration info. Default FALSE.
#'
#' @return A list: weights, loss_history, convergence, risk, return.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(300 * 5, 0.0003, 0.012), 300, 5)
#' colnames(R) <- paste0("A", 1:5)
#' gd <- gd_min_variance(R, lr = 0.05, max_iter = 1000)
#' gd$risk
#'
#' @importFrom stats cov
#' @export
gd_min_variance <- function(returns,
                            lr       = 0.01,
                            max_iter = 2000,
                            tol      = 1e-8,
                            freq     = 252,
                            momentum = 0.9,
                            verbose  = FALSE) {
  R   <- as.matrix(returns)
  R   <- R[complete.cases(R), ]
  n   <- ncol(R)
  nm  <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))
  
  Sig <- stats::cov(R) * freq
  mu  <- colMeans(R)   * freq
  
  # Initialise
  w     <- rep(1 / n, n)
  v     <- rep(0, n)        # momentum buffer
  loss_hist <- numeric(max_iter)
  
  for (iter in seq_len(max_iter)) {
    # Gradient of 0.5 * w' Sigma w
    grad <- Sig %*% w
    # Momentum update
    v <- momentum * v + (1 - momentum) * grad
    w_new <- w - lr * v
    
    # Project onto simplex (long-only + sum=1)
    w_new <- .proj_simplex(w_new)
    
    loss      <- 0.5 * t(w_new) %*% Sig %*% w_new
    loss_hist[iter] <- as.numeric(loss)
    
    if (verbose && iter %% 100 == 0)
      cat(sprintf("Iter %4d | Loss: %.8f\n", iter, loss))
    
    if (max(abs(w_new - w)) < tol) {
      loss_hist <- loss_hist[seq_len(iter)]
      w <- w_new
      break
    }
    w <- w_new
  }
  
  names(w) <- nm
  list(
    weights     = w,
    loss_history = loss_hist,
    converged   = length(loss_hist) < max_iter,
    iterations  = length(loss_hist),
    risk        = sqrt(t(w) %*% Sig %*% w)[1, 1],
    return      = sum(w * mu),
    method      = "Gradient Descent Min-Variance"
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Gradient Descent Maximum Sharpe Portfolio
#'
#' Maximises the Sharpe ratio using Adam-style gradient descent on the
#' negative Sharpe objective.
#'
#' @param returns   Numeric matrix of returns.
#' @param risk_free Numeric. Risk-free rate. Default 0.02.
#' @param lr        Numeric. Adam learning rate. Default 0.001.
#' @param max_iter  Integer. Default 3000.
#' @param tol       Numeric. Default 1e-8.
#' @param freq      Integer. Default 252.
#' @param beta1     Numeric. Adam beta1. Default 0.9.
#' @param beta2     Numeric. Adam beta2. Default 0.999.
#' @param eps_adam  Numeric. Adam epsilon. Default 1e-8.
#'
#' @return A list: weights, loss_history, sharpe, risk, return.
#'
#' @export
gd_max_sharpe <- function(returns,
                          risk_free = 0.02,
                          lr        = 0.001,
                          max_iter  = 3000,
                          tol       = 1e-8,
                          freq      = 252,
                          beta1     = 0.9,
                          beta2     = 0.999,
                          eps_adam  = 1e-8) {
  
  R   <- as.matrix(returns)
  R   <- R[complete.cases(R), ]
  n   <- ncol(R)
  nm  <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))
  
  Sig <- stats::cov(R) * freq
  mu  <- colMeans(R)   * freq
  
  neg_sharpe <- function(w) {
    w  <- pmax(w, 1e-8); w <- w / sum(w)
    pr <- sum(w * mu)
    ps <- sqrt(t(w) %*% Sig %*% w)[1, 1]
    -(pr - risk_free) / ps
  }
  
  # Finite-difference gradient
  grad_ns <- function(w, eps = 1e-5) {
    g <- numeric(n)
    for (i in seq_len(n)) {
      wp <- wm <- w; wp[i] <- wp[i] + eps; wm[i] <- wm[i] - eps
      g[i] <- (neg_sharpe(wp) - neg_sharpe(wm)) / (2 * eps)
    }
    g
  }
  
  # Adam optimiser
  w     <- rep(1 / n, n)
  m_    <- rep(0, n); v_  <- rep(0, n)
  loss_hist <- numeric(max_iter)
  
  for (t in seq_len(max_iter)) {
    g  <- grad_ns(w)
    m_ <- beta1 * m_ + (1 - beta1) * g
    v_ <- beta2 * v_ + (1 - beta2) * g^2
    m_hat <- m_ / (1 - beta1^t)
    v_hat <- v_ / (1 - beta2^t)
    w_new <- w - lr * m_hat / (sqrt(v_hat) + eps_adam)
    w_new <- .proj_simplex(pmax(w_new, 1e-8))
    
    loss_hist[t] <- neg_sharpe(w_new)
    if (max(abs(w_new - w)) < tol) {
      loss_hist <- loss_hist[seq_len(t)]
      w <- w_new; break
    }
    w <- w_new
  }
  
  w <- pmax(w, 0); w <- w / sum(w)
  names(w) <- nm
  pr <- sum(w * mu)
  ps <- sqrt(t(w) %*% Sig %*% w)[1, 1]
  
  list(
    weights      = w,
    loss_history = loss_hist,
    sharpe       = (pr - risk_free) / ps,
    risk         = ps,
    return       = pr,
    method       = "Adam Gradient Descent Max-Sharpe"
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' General Gradient Descent Portfolio (wrapper)
#'
#' @param returns Numeric matrix of returns.
#' @param objective Character. "min_variance" or "max_sharpe". Default "min_variance".
#' @param ...   Additional arguments passed to the objective function.
#'
#' @return List from the chosen optimisation.
#' @export
gradient_descent_portfolio <- function(returns,
                                       objective = "min_variance",
                                       ...) {
  objective <- match.arg(objective, c("min_variance", "max_sharpe"))
  if (objective == "min_variance") gd_min_variance(returns, ...)
  else                             gd_max_sharpe(returns, ...)
}

# ─────────────────────────────────────────────────────────────────────────────

#' Plot Gradient Descent Convergence
#'
#' @param gd_obj Output from \code{gd_min_variance()} or \code{gd_max_sharpe()}.
#' @param title  Character.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_line labs theme_minimal scale_x_log10
#'   theme element_text
#' @export
plot_gd_convergence <- function(gd_obj, title = "Gradient Descent Convergence") {
  df <- data.frame(
    Iteration = seq_along(gd_obj$loss_history),
    Loss      = gd_obj$loss_history
  )
  ggplot2::ggplot(df, ggplot2::aes(x = Iteration, y = Loss)) +
    ggplot2::geom_line(colour = "#4cc9f0", size = 1.0) +
    ggplot2::labs(title = title,
                  subtitle = paste("Method:", gd_obj$method,
                                   "| Converged:", gd_obj$converged %||% "N/A"),
                  x = "Iteration", y = "Loss") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}

# ── Internal: Project weights onto probability simplex ────────────────────────
.proj_simplex <- function(v) {
  n   <- length(v)
  u   <- sort(v, decreasing = TRUE)
  css <- cumsum(u)
  rho <- max(which(u > (css - 1) / seq_len(n)))
  lam <- (css[rho] - 1) / rho
  pmax(v - lam, 0)
}