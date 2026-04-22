#' VaR and CVaR analysis
#'
#' @param returns Matrix/data.frame of returns.
#' @param alpha Confidence level.
#' @param method "historical" or "gaussian".
#' @param portfolio_weights Optional weights to compute portfolio risk.
#' @return Data frame with VaR and CVaR.
#' @export
var_cvar <- function(returns, alpha = 0.95,
                     method = c("historical", "gaussian"),
                     portfolio_weights = NULL) {
  method <- match.arg(method)
  rets <- .as_matrix(returns)
  if (!is.null(portfolio_weights)) {
    w <- as.numeric(portfolio_weights)
    if (length(w) != ncol(rets)) {
      stop("portfolio_weights length must match number of assets.")
    }
    rets <- matrix(as.numeric(rets %*% w), ncol = 1)
    colnames(rets) <- "Portfolio"
  }

  calc_one <- function(x) {
    x <- as.numeric(x)
    x <- x[is.finite(x)]
    if (length(x) == 0) {
      return(c(VaR = NA_real_, CVaR = NA_real_))
    }
    if (method == "historical") {
      losses <- -x
      var_alpha <- stats::quantile(losses, probs = alpha, type = 7, na.rm = TRUE)
      tail_losses <- losses[losses >= var_alpha]
      cvar_alpha <- if (length(tail_losses) == 0) var_alpha else mean(tail_losses, na.rm = TRUE)
    } else {
      mu <- mean(x, na.rm = TRUE)
      sigma <- stats::sd(x, na.rm = TRUE)
      var_alpha <- -(mu + sigma * stats::qnorm(1 - alpha))
      z <- stats::qnorm(alpha)
      cvar_alpha <- sigma * stats::dnorm(z) / (1 - alpha) - mu
    }
    c(VaR = as.numeric(var_alpha), CVaR = as.numeric(cvar_alpha))
  }

  if (is.null(colnames(rets))) {
    colnames(rets) <- paste0("Asset", seq_len(ncol(rets)))
  }
  out <- t(vapply(seq_len(ncol(rets)), function(j) calc_one(rets[, j]), numeric(2)))
  rownames(out) <- colnames(rets)
  data.frame(asset = rownames(out), out, row.names = NULL)
}
