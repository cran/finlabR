.as_matrix <- function(x) {
  if (is.null(x)) {
    stop("Input is NULL.")
  }
  if (inherits(x, "xts") || inherits(x, "zoo")) {
    x <- zoo::coredata(x)
  }
  if (is.vector(x)) {
    x <- matrix(x, ncol = 1)
  }
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  if (!is.matrix(x)) {
    stop("Input must be a matrix, data.frame, vector, xts, or zoo.")
  }
  mode(x) <- "numeric"
  x
}

.safe_colnames <- function(x, prefix = "Asset") {
  if (!is.null(colnames(x))) {
    return(colnames(x))
  }
  paste0(prefix, seq_len(ncol(x)))
}

.softmax <- function(x) {
  x <- x - max(x)
  ex <- exp(x)
  ex / sum(ex)
}

.cvar_loss <- function(port_returns, alpha) {
  losses <- -port_returns
  var_alpha <- stats::quantile(losses, probs = alpha, type = 7, na.rm = TRUE)
  tail_losses <- losses[losses >= var_alpha]
  if (length(tail_losses) == 0) {
    return(as.numeric(var_alpha))
  }
  mean(tail_losses, na.rm = TRUE)
}

.log_sum_exp <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}
