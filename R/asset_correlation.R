# ============================================================
#  R/asset_correlation.R  –  Cross-Asset Correlation & kNN Money Flow
# ============================================================

#' Compute Cross-Asset Correlation Matrix
#'
#' Computes the Pearson, Spearman, or Kendall correlation matrix across
#' multiple asset classes (equities, commodities, crypto, bonds).
#'
#' @param returns  Numeric matrix (T x N) of asset returns.
#' @param method   Character. "pearson", "spearman", or "kendall". Default "pearson".
#' @param use_     Character. Passed to \code{cor()}. Default "pairwise.complete.obs".
#'
#' @return A list: cor_matrix, p_values, labels.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(300 * 6, 0.0003, 0.01), 300, 6)
#' colnames(R) <- c("SPY","GLD","BTC","OIL","TLT","ETH")
#' res <- asset_correlation_matrix(R)
#' round(res$cor_matrix, 3)
#'
#' @importFrom stats cor cor.test complete.cases
#' @export
asset_correlation_matrix <- function(returns,
                                     method = "pearson",
                                     use_   = "pairwise.complete.obs") {
  R  <- as.matrix(returns)
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(ncol(R)))
  
  cor_mat <- stats::cor(R, method = method, use = use_)
  dimnames(cor_mat) <- list(nm, nm)
  
  # Compute p-values for all pairs
  n   <- ncol(R)
  p_mat <- matrix(NA, n, n, dimnames = list(nm, nm))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i != j) {
        ok <- complete.cases(R[, c(i, j)])
        tryCatch({
          t_ <- stats::cor.test(R[ok, i], R[ok, j], method = method)
          p_mat[i, j] <- t_$p.value
        }, error = function(e) {})
      } else p_mat[i, j] <- 0
    }
  }
  
  list(
    cor_matrix = cor_mat,
    p_values   = p_mat,
    labels     = nm,
    method     = method
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Rolling Correlation
#'
#' Computes rolling pairwise correlations between two assets over time.
#'
#' @param r1     Numeric vector. Returns of asset 1.
#' @param r2     Numeric vector. Returns of asset 2.
#' @param window Integer. Rolling window. Default 60.
#' @param method Character. "pearson" etc. Default "pearson".
#'
#' @return A numeric vector of rolling correlations.
#'
#' @importFrom zoo rollapply
#' @export
rolling_correlation <- function(r1, r2, window = 60, method = "pearson") {
  if (length(r1) != length(r2))
    stop("r1 and r2 must have the same length.")
  zoo::rollapply(
    cbind(r1, r2),
    width = window,
    FUN   = function(m) stats::cor(m[, 1], m[, 2], method = method),
    by.column = FALSE,
    fill = NA,
    align = "right"
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Plot Correlation Heatmap
#'
#' @param cor_obj Output from \code{asset_correlation_matrix()}, or a
#'   correlation matrix directly.
#' @param title   Character. Plot title.
#' @param show_values Logical. Show numeric values in cells. Default TRUE.
#' @param low_col  Colour for low correlation.
#' @param high_col Colour for high correlation.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_tile geom_text scale_fill_gradient2
#'   labs theme_minimal theme element_text element_blank coord_fixed
#' @importFrom reshape2 melt
#' @export
plot_correlation_heatmap <- function(cor_obj,
                                     title      = "Cross-Asset Correlation",
                                     show_values = TRUE,
                                     low_col    = "#2166ac",
                                     high_col   = "#d6604d") {
  if (is.list(cor_obj)) {
    mat <- cor_obj$cor_matrix
  } else {
    mat <- as.matrix(cor_obj)
  }
  
  df <- reshape2::melt(mat, varnames = c("Var1", "Var2"), value.name = "Corr")
  
  p <- ggplot2::ggplot(df, ggplot2::aes(Var1, Var2, fill = Corr)) +
    ggplot2::geom_tile(colour = "white", size = 0.5) +
    ggplot2::scale_fill_gradient2(
      low      = low_col,
      mid      = "white",
      high     = high_col,
      midpoint = 0,
      limits   = c(-1, 1),
      name     = "Correlation"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "", y = "") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title   = ggplot2::element_text(face = "bold"),
      panel.grid   = ggplot2::element_blank()
    )
  
  if (show_values) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = round(Corr, 2)),
      size = 3.5, colour = "black"
    )
  }
  p
}

# ─────────────────────────────────────────────────────────────────────────────

#' kNN Money Flow Analysis
#'
#' Uses k-Nearest Neighbours to classify future market direction based on
#' historical money-flow features (volume, price momentum, volatility).
#' Provides a regime-based money flow signal.
#'
#' @param returns   Numeric vector or matrix column of returns.
#' @param volume    Optional numeric vector of trading volume.
#' @param k         Integer. Number of nearest neighbours. Default 5.
#' @param window    Integer. Feature rolling window. Default 10.
#' @param horizon   Integer. Prediction horizon (steps ahead). Default 5.
#' @param train_frac Numeric. Fraction for training. Default 0.7.
#' @param seed      Integer. Default 42.
#'
#' @return A list: predictions, accuracy, confusion_matrix, feature_importance.
#'
#' @examples
#' set.seed(1)
#' r <- rnorm(500, 0.0003, 0.012)
#' res <- knn_money_flow(r, k = 7, horizon = 5)
#' cat("Accuracy:", res$accuracy, "\n")
#'
#' @importFrom class knn
#' @importFrom stats runif complete.cases
#' @export
knn_money_flow <- function(returns,
                           volume    = NULL,
                           k         = 5,
                           window    = 10,
                           horizon   = 5,
                           train_frac = 0.7,
                           seed      = 42) {
  set.seed(seed)
  r  <- as.numeric(returns)
  T_ <- length(r)
  
  if (is.null(volume)) volume <- abs(r) + stats::runif(T_, 0, 0.01)
  
  # Feature engineering
  roll_ret  <- zoo::rollapply(r, window, mean, fill=NA, align="right")
  roll_vol  <- zoo::rollapply(r, window, sd,   fill=NA, align="right")
  roll_vlt  <- zoo::rollapply(volume, window, mean, fill=NA, align="right")
  mom5      <- c(rep(NA, 5), diff(cumsum(r), lag=5))
  mom10     <- c(rep(NA, 10), diff(cumsum(r), lag=10))
  rsi_14    <- .compute_rsi(r, 14)
  
  # Target: future return positive (1) or negative (0)
  fwd_ret  <- c(zoo::rollapply(r, horizon, sum, fill=NA, align="left")[-seq_len(horizon-1)],
                rep(NA, horizon - 1))
  target <- as.integer(fwd_ret > 0)
  
  features <- cbind(roll_ret, roll_vol, roll_vlt, mom5, mom10, rsi_14)
  ok <- complete.cases(features, target)
  
  X <- scale(features[ok, ])
  y <- factor(target[ok], levels = c(0, 1),
              labels = c("Down", "Up"))
  
  n_train <- floor(sum(ok) * train_frac)
  X_train <- X[seq_len(n_train), ]
  X_test  <- X[(n_train + 1):nrow(X), ]
  y_train <- y[seq_len(n_train)]
  y_test  <- y[(n_train + 1):length(y)]
  
  pred <- class::knn(X_train, X_test, y_train, k = k)
  acc  <- mean(pred == y_test, na.rm = TRUE)
  conf <- table(Predicted = pred, Actual = y_test)
  
  # Permutation importance (crude)
  baseline_acc <- acc
  imp <- sapply(seq_len(ncol(X)), function(j) {
    X_perm <- X_test
    X_perm[, j] <- sample(X_perm[, j])
    p_perm <- class::knn(X_train, X_perm, y_train, k = k)
    baseline_acc - mean(p_perm == y_test, na.rm = TRUE)
  })
  names(imp) <- c("RollRet","RollVol","RollVlt","Mom5","Mom10","RSI14")
  
  list(
    predictions     = pred,
    actual          = y_test,
    accuracy        = round(acc, 4),
    confusion_matrix = conf,
    feature_importance = sort(imp, decreasing = TRUE),
    k               = k,
    n_train         = n_train,
    n_test          = length(y_test)
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Cross-Asset Correlation Analysis
#'
#' Comprehensive cross-asset study across equities, commodities, and crypto.
#'
#' @param returns  Matrix (T x N) with named columns.
#' @param asset_classes Named list mapping asset names to class labels,
#'   e.g. list(SPY="Equity", GLD="Commodity", BTC="Crypto").
#' @param window   Integer. Rolling window for rolling correlations. Default 60.
#' @param freq     Integer. Periods per year. Default 252.
#'
#' @return A list: static_cor, rolling_cors, within_class, between_class, plots.
#' @export
cross_asset_analysis <- function(returns,
                                 asset_classes = NULL,
                                 window = 60,
                                 freq   = 252) {
  
  R  <- as.matrix(returns)
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(ncol(R)))
  n  <- ncol(R)
  
  # Static correlation
  static <- asset_correlation_matrix(R)
  heat   <- plot_correlation_heatmap(static)
  
  # Rolling pairwise for each pair
  pairs <- combn(n, 2)
  rolling_cors <- lapply(seq_len(ncol(pairs)), function(idx) {
    i <- pairs[1, idx]; j <- pairs[2, idx]
    rc <- rolling_correlation(R[, i], R[, j], window = window)
    data.frame(
      Pair  = paste(nm[i], "vs", nm[j]),
      Asset1 = nm[i], Asset2 = nm[j],
      t      = seq_along(rc),
      RollingCor = as.numeric(rc)
    )
  })
  rolling_df <- do.call(rbind, rolling_cors)
  
  # Per-pair rolling correlation plot
  roll_plot <- ggplot2::ggplot(rolling_df,
                               ggplot2::aes(x = t, y = RollingCor, colour = Pair)) +
    ggplot2::geom_line(alpha = 0.8, size = 0.6) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::labs(title = sprintf("Rolling %d-Day Correlations", window),
                  x = "Observation", y = "Correlation", colour = "Pair") +
    ggplot2::theme_minimal(base_size = 12)
  
  list(
    static_correlation = static,
    rolling_data       = rolling_df,
    heatmap            = heat,
    roll_plot          = roll_plot
  )
}

# ── Internal RSI helper ──────────────────────────────────────────────────────
.compute_rsi <- function(r, period = 14) {
  gains  <- pmax(r, 0)
  losses <- pmax(-r, 0)
  avg_gain <- zoo::rollapply(gains,  period, mean, fill = NA, align = "right")
  avg_loss <- zoo::rollapply(losses, period, mean, fill = NA, align = "right")
  rs  <- avg_gain / (avg_loss + 1e-8)
  100 - 100 / (1 + rs)
}