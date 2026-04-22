#' Simple gradient descent optimizer
#'
#' @param f Objective function.
#' @param grad Gradient function (optional).
#' @param x0 Initial parameter vector.
#' @param lr Learning rate.
#' @param max_iter Maximum iterations.
#' @param tol Convergence tolerance.
#' @return List with optimized parameters and history.
gradient_descent <- function(f, grad = NULL, x0, lr = 0.01,
                             max_iter = 1000, tol = 1e-6) {
  x <- as.numeric(x0)
  history <- numeric(max_iter)

  numeric_grad <- function(x, eps = 1e-6) {
    g <- numeric(length(x))
    for (i in seq_along(x)) {
      x1 <- x
      x2 <- x
      x1[i] <- x1[i] + eps
      x2[i] <- x2[i] - eps
      g[i] <- (f(x1) - f(x2)) / (2 * eps)
    }
    g
  }

  for (iter in seq_len(max_iter)) {
    g <- if (is.null(grad)) numeric_grad(x) else grad(x)
    x_new <- x - lr * g
    history[iter] <- f(x_new)
    if (max(abs(x_new - x)) < tol) {
      x <- x_new
      history <- history[seq_len(iter)]
      break
    }
    x <- x_new
  }
  list(par = x, history = history)
}

#' Rolling cross-validation for return forecasts
#'
#' @param returns Matrix/data.frame of returns.
#' @param window Training window length.
#' @param horizon Forecast horizon.
#' @param step Step size between folds.
#' @param estimator "mean" or "median".
#' @return Data frame with fold metrics.
rolling_cv_forecast <- function(returns, window = 252, horizon = 21, step = 21,
                                estimator = c("mean", "median")) {
  estimator <- match.arg(estimator)
  rets <- .as_matrix(returns)
  n <- nrow(rets)
  if (n < window + horizon) {
    stop("Not enough data for the specified window and horizon.")
  }

  fold <- 1
  results <- list()
  for (t in seq(window, n - horizon, by = step)) {
    train <- rets[(t - window + 1):t, , drop = FALSE]
    test <- rets[(t + 1):(t + horizon), , drop = FALSE]
    forecast <- if (estimator == "mean") colMeans(train, na.rm = TRUE) else
      apply(train, 2, stats::median, na.rm = TRUE)
    realized <- colMeans(test, na.rm = TRUE)
    mae <- mean(abs(realized - forecast))
    results[[fold]] <- data.frame(
      fold = fold,
      mae = mae
    )
    fold <- fold + 1
  }
  do.call(rbind, results)
}

#' k-Nearest Neighbors prediction
#'
#' @param train_X Training features matrix.
#' @param train_y Training labels (numeric or factor).
#' @param new_X New features matrix.
#' @param k Number of neighbors.
#' @return Predictions.
knn_predict <- function(train_X, train_y, new_X, k = 5) {
  train_X <- as.matrix(train_X)
  new_X <- as.matrix(new_X)
  if (nrow(train_X) != length(train_y)) {
    stop("train_X rows must match length of train_y.")
  }
  preds <- vector("list", nrow(new_X))
  for (i in seq_len(nrow(new_X))) {
    dists <- sqrt(rowSums((train_X - matrix(new_X[i, ], nrow(train_X), ncol(train_X), byrow = TRUE))^2))
    idx <- order(dists)[seq_len(k)]
    yk <- train_y[idx]
    if (is.numeric(yk)) {
      preds[[i]] <- mean(yk)
    } else {
      preds[[i]] <- names(which.max(table(yk)))
    }
  }
  unlist(preds)
}

#' Money Flow Index + kNN signal
#'
#' @param high High prices.
#' @param low Low prices.
#' @param close Close prices.
#' @param volume Volumes.
#' @param k Number of neighbors.
#' @param horizon Forecast horizon for label.
#' @return List with MFI series and kNN prediction.
money_flow_knn <- function(high, low, close, volume, k = 5, horizon = 1) {
  if (!requireNamespace("TTR", quietly = TRUE)) {
    stop("Package 'TTR' is required for money_flow_knn.")
  }
  mfi <- TTR::MFI(high, low, close, volume)
  rets <- diff(log(close))
  features <- cbind(mfi[-1], rets)
  features <- features[stats::complete.cases(features), , drop = FALSE]
  labels <- diff(close, horizon) / head(close, -horizon)
  labels <- labels[(length(labels) - nrow(features) + 1):length(labels)]
  train_X <- features[-nrow(features), , drop = FALSE]
  train_y <- labels[-length(labels)]
  new_X <- features[nrow(features), , drop = FALSE]
  pred <- knn_predict(train_X, train_y, new_X, k = k)
  list(mfi = mfi, prediction = pred)
}
