# ============================================================
#  R/ml_methods.R  –  Machine Learning: kNN, EM, Cross-Validation
# ============================================================

#' kNN Classifier for Financial Signals
#'
#' Trains a k-Nearest Neighbours classifier on financial features.
#' Supports time-series aware train/test splitting.
#'
#' @param X          Numeric matrix (T x P) of features.
#' @param y          Factor or integer vector of labels.
#' @param k          Integer. Number of neighbours. Default 5.
#' @param train_frac Numeric. Training set fraction. Default 0.7.
#' @param scale_     Logical. Standardise features. Default TRUE.
#' @param seed       Integer. Default 42.
#'
#' @return A list: predictions, actual, accuracy, confusion_matrix, k.
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(500 * 5), 500, 5)
#' y <- factor(ifelse(rowSums(X[, 1:2]) > 0, "Up", "Down"))
#' res <- knn_classify(X, y, k = 7)
#' res$accuracy
#'
#' @importFrom class knn
#' @export
knn_classify <- function(X, y, k = 5, train_frac = 0.7,
                         scale_ = TRUE, seed = 42) {
  set.seed(seed)
  X  <- as.matrix(X)
  y  <- as.factor(y)
  n  <- nrow(X)
  
  if (scale_) X <- scale(X)
  
  n_train <- floor(n * train_frac)
  X_train <- X[seq_len(n_train), ]
  X_test  <- X[(n_train + 1):n, ]
  y_train <- y[seq_len(n_train)]
  y_test  <- y[(n_train + 1):n]
  
  pred  <- class::knn(X_train, X_test, y_train, k = k, prob = TRUE)
  probs <- attr(pred, "prob")
  acc   <- mean(pred == y_test, na.rm = TRUE)
  conf  <- table(Predicted = pred, Actual = y_test)
  
  # Per-class accuracy
  classes   <- levels(y)
  class_acc <- sapply(classes, function(cl) {
    idx <- which(y_test == cl)
    if (length(idx) == 0) return(NA)
    mean(pred[idx] == cl)
  })
  
  list(
    predictions   = pred,
    actual        = y_test,
    accuracy      = round(acc, 4),
    class_accuracy = round(class_acc, 4),
    confusion_matrix = conf,
    k             = k,
    n_train       = n_train,
    n_test        = length(y_test)
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' EM (Gaussian Mixture) Clustering
#'
#' Fits a Gaussian Mixture Model via Expectation-Maximisation using
#' the \pkg{mclust} package. Automatically selects the number of
#' components using BIC if \code{k = NULL}.
#'
#' @param X     Numeric matrix (T x P) of features.
#' @param k     Integer or NULL. Number of components. If NULL, auto-selects. Default 3.
#' @param scale_ Logical. Standardise features. Default TRUE.
#' @param max_k  Integer. Max components to try when auto-selecting. Default 8.
#'
#' @return A list: labels, probabilities, bic, means, covariances, model.
#'
#' @examples
#' if (requireNamespace("mclust", quietly = TRUE)) {
#'   ok <- tryCatch({
#'     mclust::Mclust(matrix(rnorm(20), 10, 2), G = 2, verbose = FALSE)
#'     TRUE
#'   }, error = function(e) FALSE)
#'   if (ok) {
#'     set.seed(42)
#'     X <- rbind(matrix(rnorm(100*2, c(-2,0), 0.5), 100),
#'                matrix(rnorm(100*2, c( 2,0), 0.5), 100))
#'     res <- em_clustering(X, k = 2)
#'     table(res$labels)
#'   }
#' }
#'
#' @export
em_clustering <- function(X, k = 3, scale_ = TRUE, max_k = 8) {
  if (!requireNamespace("mclust", quietly = TRUE)) {
    stop("Package 'mclust' is needed. Install with: install.packages('mclust')")
  }
  # Workaround for environments where mclust::Mclust evals mclustBIC in parent frame
  mclustBIC <- mclust::mclustBIC
  X  <- as.matrix(X)
  X  <- X[complete.cases(X), ]
  if (scale_) X <- scale(X)
  
  G  <- if (is.null(k)) seq_len(max_k) else k
  mod <- mclust::Mclust(X, G = G, verbose = FALSE)
  
  list(
    labels       = mod$classification,
    probabilities = mod$z,
    bic          = mod$bic,
    best_k       = mod$G,
    means        = mod$parameters$mean,
    model        = mod
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Time-Series Cross-Validation for Portfolio Models
#'
#' Implements rolling-window and expanding-window cross-validation
#' for portfolio construction, measuring out-of-sample Sharpe and
#' consistency / unbiasedness of estimates.
#'
#' @param returns      Numeric matrix (T x N) of returns.
#' @param model_fn     Function taking a training returns matrix and returning
#'                     a weight vector. E.g. \code{function(R) min_variance_portfolio(R)$weights}.
#' @param n_folds      Integer. Number of CV folds. Default 5.
#' @param window_type  Character. "rolling" or "expanding". Default "expanding".
#' @param min_train    Integer. Minimum training observations. Default 60.
#' @param eval_period  Integer. Evaluation (test) window per fold. Default 21.
#' @param freq         Integer. Periods per year. Default 252.
#'
#' @return A list: fold_results, oos_sharpe, consistency, unbiasedness.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(500 * 4, 0.0003, 0.012), 500, 4)
#' colnames(R) <- paste0("A", 1:4)
#' cv <- cross_validate_portfolio(
#'   R,
#'   model_fn = function(r) min_variance_portfolio(r)$weights,
#'   n_folds  = 5
#' )
#' cat("OOS Sharpe:", cv$oos_sharpe, "\n")
#'
#' @export
cross_validate_portfolio <- function(returns,
                                     model_fn,
                                     n_folds     = 5,
                                     window_type = "expanding",
                                     min_train   = 60,
                                     eval_period = 21,
                                     freq        = 252) {
  R   <- as.matrix(returns)
  R   <- R[complete.cases(R), ]
  T_  <- nrow(R)
  nm  <- colnames(R)
  
  # Build fold indices
  total_eval <- n_folds * eval_period
  if (T_ < min_train + total_eval)
    stop("Not enough data for requested cross-validation configuration.")
  
  fold_results <- vector("list", n_folds)
  for (fold in seq_len(n_folds)) {
    test_end   <- T_ - (n_folds - fold) * eval_period
    test_start <- test_end - eval_period + 1
    train_end  <- test_start - 1
    
    if (window_type == "rolling") {
      train_start <- max(1, train_end - min_train * 2 + 1)
    } else {
      train_start <- 1
    }
    if (train_end - train_start + 1 < min_train) next
    
    R_train <- R[train_start:train_end, ]
    R_test  <- R[test_start:test_end, ]
    
    w <- tryCatch(model_fn(R_train), error = function(e) NULL)
    if (is.null(w) || length(w) != ncol(R)) next
    
    w  <- as.numeric(w) / sum(abs(as.numeric(w)))
    port_test <- R_test %*% w
    
    fold_results[[fold]] <- list(
      fold         = fold,
      train_start  = train_start,
      train_end    = train_end,
      test_start   = test_start,
      test_end     = test_end,
      weights      = w,
      oos_returns  = port_test,
      oos_mean     = mean(port_test) * freq,
      oos_sd       = sd(port_test) * sqrt(freq),
      oos_sharpe   = mean(port_test) / sd(port_test) * sqrt(freq),
      train_mu     = colMeans(R_train) * freq,
      oos_mu       = colMeans(R_test)  * freq
    )
  }
  
  fold_results <- fold_results[!sapply(fold_results, is.null)]
  n_valid <- length(fold_results)
  
  # Aggregate OOS metrics
  oos_sharpes <- sapply(fold_results, `[[`, "oos_sharpe")
  oos_returns <- sapply(fold_results, `[[`, "oos_mean")
  
  # Unbiasedness: is train mu a good estimator of oos mu?
  bias_by_asset <- sapply(seq_len(ncol(R)), function(j) {
    train_mus <- sapply(fold_results, function(f) f$train_mu[j])
    oos_mus   <- sapply(fold_results, function(f) f$oos_mu[j])
    mean(train_mus - oos_mus)  # should be ~0 if unbiased
  })
  
  # Consistency: does estimator converge? (SE decreasing with n)
  # Check across expanding folds
  se_by_fold <- sapply(fold_results, function(f) {
    sd(f$oos_returns) / sqrt(length(f$oos_returns))
  })
  
  list(
    fold_results  = fold_results,
    oos_sharpe    = round(mean(oos_sharpes, na.rm = TRUE), 4),
    oos_return    = round(mean(oos_returns, na.rm = TRUE), 4),
    oos_sharpe_sd = round(sd(oos_sharpes, na.rm = TRUE), 4),
    consistency   = list(
      se_by_fold = se_by_fold,
      is_consistent = all(diff(se_by_fold) <= 0.01)  # SE decreasing?
    ),
    unbiasedness  = list(
      bias_by_asset = round(bias_by_asset, 5),
      max_abs_bias  = round(max(abs(bias_by_asset)), 5)
    ),
    n_valid_folds = n_valid
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Bootstrap Returns
#'
#' Generates a bootstrap distribution of portfolio statistics.
#'
#' @param returns  Numeric vector or matrix of returns.
#' @param weights  Optional weight vector. Default equal weight.
#' @param stat_fn  Function applied to each bootstrap sample. Default: mean * freq.
#' @param n_boot   Integer. Number of bootstrap replicates. Default 1000.
#' @param block_size Integer. Block bootstrap size (1 = iid). Default 1.
#' @param freq     Integer. Default 252.
#' @param seed     Integer. Default 42.
#'
#' @return A list: boot_stat, mean, se, ci_95.
#'
#' @export
bootstrap_returns <- function(returns,
                              weights   = NULL,
                              stat_fn   = NULL,
                              n_boot    = 1000,
                              block_size = 1,
                              freq      = 252,
                              seed      = 42) {
  set.seed(seed)
  R <- as.matrix(returns)
  R <- R[complete.cases(R), ]
  
  if (!is.null(weights)) {
    r <- as.numeric(R %*% (weights / sum(weights)))
  } else {
    r <- rowMeans(R)
  }
  if (is.null(stat_fn)) stat_fn <- function(x) mean(x) * freq
  T_ <- length(r)
  
  boot_stat <- replicate(n_boot, {
    if (block_size == 1) {
      idx <- sample(T_, T_, replace = TRUE)
    } else {
      n_blocks <- ceiling(T_ / block_size)
      starts   <- sample(seq_len(T_ - block_size + 1), n_blocks, replace = TRUE)
      idx      <- unlist(lapply(starts, function(s) s:(s + block_size - 1)))
      idx      <- idx[seq_len(T_)]
    }
    stat_fn(r[idx])
  })
  
  list(
    boot_stat = boot_stat,
    mean      = mean(boot_stat),
    se        = sd(boot_stat),
    ci_95     = stats::quantile(boot_stat, c(0.025, 0.975))
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Sampling Distribution Demonstration
#'
#' Demonstrates properties of sampling distributions (mean, variance)
#' through simulation, verifying theoretical results.
#'
#' @param pop       Numeric vector. Population of returns.
#' @param stat      Character. "mean" or "variance". Default "mean".
#' @param n_samples Integer. Sample sizes to test.
#' @param n_reps    Integer. Repetitions. Default 2000.
#' @param seed      Integer. Default 42.
#'
#' @return A list: results, plots, theoretical_vs_empirical.
#' @export
sampling_distribution <- function(pop,
                                  stat      = "mean",
                                  n_samples = c(10, 30, 50, 100, 200),
                                  n_reps    = 2000,
                                  seed      = 42) {
  set.seed(seed)
  pop <- as.numeric(pop[!is.na(pop)])
  mu  <- mean(pop); sg2 <- var(pop)
  
  fn <- if (stat == "mean") mean else var
  
  results <- do.call(rbind, lapply(n_samples, function(n) {
    
    samps <- replicate(n_reps, fn(sample(pop, min(n, length(pop)), replace = TRUE)))
    data.frame(
      n           = n,
      stat_val    = samps,
      theoretical = if (stat == "mean") mu else sg2,
      theo_se     = if (stat == "mean") sqrt(sg2 / n) else sg2 * sqrt(2 / (n - 1))
    )
  }))
  
  agg <- aggregate(stat_val ~ n, data = results,
                   FUN = function(x) c(mean = mean(x), se = sd(x)))
  agg_df <- cbind(agg[1], do.call(data.frame, agg$stat_val))
  names(agg_df) <- c("n", "emp_mean", "emp_se")
  agg_df$theo_mean <- mu
  agg_df$theo_se   <- sqrt(sg2 / agg_df$n)
  
  # Unbiasedness check: |emp_mean - true| / true < 1%
  unbiased <- all(abs((agg_df$emp_mean - agg_df$theo_mean) / agg_df$theo_mean) < 0.01)
  
  list(
    results        = results,
    summary        = agg_df,
    is_unbiased    = unbiased,
    stat           = stat,
    pop_mean       = mu,
    pop_var        = sg2
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' CLT Sample Means
#'
#' Returns sample mean statistics for the CLT demonstration.
#'
#' @param data    Numeric vector.
#' @param n       Integer. Sample size.
#' @param n_reps  Integer. Replications. Default 1000.
#' @param seed    Integer. Default 42.
#'
#' @return Numeric vector of sample means.
#' @export
clt_sample_means <- function(data, n, n_reps = 1000, seed = 42) {
  set.seed(seed)
  data <- data[!is.na(data)]
  replicate(n_reps, mean(sample(data, n, replace = TRUE)))
}

#' Unbiasedness Check
#'
#' Tests whether a list of estimates is unbiased w.r.t. a true value.
#'
#' @param estimates Numeric vector of estimates.
#' @param true_val  Numeric. True parameter value.
#' @param tol       Relative tolerance. Default 0.05 (5\%).
#'
#' @return A list: bias, rel_bias, is_unbiased.
#' @export
unbiasedness_check <- function(estimates, true_val, tol = 0.05) {
  est_mean <- mean(estimates, na.rm = TRUE)
  bias     <- est_mean - true_val
  rel_bias <- if (abs(true_val) > 1e-10) bias / abs(true_val) else bias
  list(
    mean_estimate = est_mean,
    true_value    = true_val,
    bias          = bias,
    rel_bias      = rel_bias,
    is_unbiased   = abs(rel_bias) < tol
  )
}

#' Consistency Check
#'
#' Tests whether an estimator is consistent: SE decreases as n grows.
#'
#' @param estimates_by_n Named list where names are sample sizes and values
#'   are numeric vectors of estimates.
#'
#' @return A data.frame with SE by n and consistency result.
#' @export
consistency_check <- function(estimates_by_n) {
  ns  <- as.numeric(names(estimates_by_n))
  ses <- sapply(estimates_by_n, sd)
  df  <- data.frame(n = ns, SE = ses)
  df  <- df[order(df$n), ]
  df$is_decreasing <- c(NA, diff(df$SE) < 0)
  df$consistent    <- all(df$is_decreasing[-1])
  df
}
