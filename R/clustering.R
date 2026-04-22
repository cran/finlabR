#' Market Regime Clustering with K-Means on Rolling Features
#'
#' Detects market regimes by computing rolling distributional features
#' (mean, volatility, skewness, kurtosis) from a return series and
#' applying k-means clustering to the resulting feature matrix.
#'
#' @param returns Matrix, data.frame, or xts of returns (T x N).
#' @param k       Integer. Number of clusters (regimes). Default 3.
#' @param window  Integer. Rolling window length. Default 60.
#' @param features Character vector of features to compute. Any subset of
#'   \code{c("mean", "vol", "skew", "kurt")}. Default \code{c("mean", "vol")}.
#' @param seed    Integer. Random seed for reproducibility. Default 123.
#'
#' @return A list with elements \code{features} (feature matrix),
#'   \code{kmeans} (the fitted \code{kmeans} object), and \code{labels}
#'   (integer cluster assignments).
#'
#' @examples
#' set.seed(1)
#' R <- matrix(rnorm(500 * 4, 0.0003, 0.01), 500, 4)
#' colnames(R) <- paste0("A", 1:4)
#' res <- market_regime_kmeans(R, k = 3, window = 60)
#' table(res$labels)
#'
#' @importFrom stats sd kmeans complete.cases
#' @importFrom zoo rollapply
#' @export
market_regime_kmeans <- function(returns, k = 3, window = 60,
                                 features = c("mean", "vol"),
                                 seed = 123) {
  rets <- .as_matrix(returns)
  if (nrow(rets) < window) {
    stop("Not enough data for the specified window.")
  }

  feat_fun <- function(x) {
    out <- numeric(0)
    if ("mean" %in% features) out <- c(out, mean(x, na.rm = TRUE))
    if ("vol" %in% features) out <- c(out, stats::sd(x, na.rm = TRUE))
    if ("skew" %in% features) {
      m <- mean(x, na.rm = TRUE)
      s <- stats::sd(x, na.rm = TRUE)
      out <- c(out, if (s == 0) 0 else mean(((x - m) / s)^3, na.rm = TRUE))
    }
    if ("kurt" %in% features) {
      m <- mean(x, na.rm = TRUE)
      s <- stats::sd(x, na.rm = TRUE)
      out <- c(out, if (s == 0) 0 else mean(((x - m) / s)^4, na.rm = TRUE) - 3)
    }
    out
  }

  series <- rowMeans(rets, na.rm = TRUE)
  roll <- zoo::rollapply(series, width = window, align = "right",
                         FUN = feat_fun, by.column = FALSE, fill = NA)
  feats <- as.matrix(roll)
  feats <- feats[stats::complete.cases(feats), , drop = FALSE]

  set.seed(seed)
  km <- stats::kmeans(scale(feats), centers = k)
  labels <- km$cluster

  list(features = feats, kmeans = km, labels = labels)
}

#' Asset Clustering with Optional PCA Reduction
#'
#' Groups assets by similarity of their return distributions using k-means
#' or Gaussian mixture EM, with an optional PCA dimensionality reduction
#' step applied before clustering.
#'
#' @param returns     Matrix or data.frame of returns (rows = time, cols = assets).
#' @param method      Character. \code{"kmeans"} (default) or \code{"em"}.
#' @param k           Integer. Number of clusters. Default 3.
#' @param reduce      Character. Dimensionality reduction: \code{"pca"} (default)
#'   or \code{"none"}.
#' @param n_components Integer. Number of PCA components to retain. Default 3.
#' @param seed        Integer. Random seed. Default 123.
#'
#' @return A list with elements \code{clusters} (named integer vector),
#'   \code{model} (fitted model object), and \code{pca} (the \code{prcomp}
#'   object, or \code{NULL} if \code{reduce = "none"}).
#'
#' @examples
#' set.seed(2)
#' R <- matrix(rnorm(300 * 6, 0.0003, 0.01), 300, 6)
#' colnames(R) <- paste0("A", 1:6)
#' res <- asset_clustering(R, method = "kmeans", k = 3)
#' res$clusters
#'
#' @importFrom stats prcomp kmeans
#' @export
asset_clustering <- function(returns, method = c("kmeans", "em"), k = 3,
                             reduce = c("pca", "none"), n_components = 3,
                             seed = 123) {
  method <- match.arg(method)
  reduce <- match.arg(reduce)
  rets <- .as_matrix(returns)
  X <- t(rets)

  if (reduce == "pca") {
    pca <- stats::prcomp(X, scale. = TRUE)
    Xr <- pca$x[, seq_len(min(n_components, ncol(pca$x))), drop = FALSE]
  } else {
    Xr <- X
    pca <- NULL
  }

  set.seed(seed)
  if (method == "kmeans") {
    km <- stats::kmeans(scale(Xr), centers = k)
    list(clusters = km$cluster, model = km, pca = pca)
  } else {
    em <- gaussian_mixture_em(Xr, k = k, seed = seed)
    list(clusters = em$cluster, model = em, pca = pca)
  }
}

#' Gaussian Mixture Model via EM (Diagonal Covariance)
#'
#' Fits a Gaussian mixture model with diagonal covariance using the
#' Expectation-Maximisation algorithm.  Suitable for soft clustering of
#' asset return features.
#'
#' @param X        Numeric matrix (N x D) of observations.
#' @param k        Integer. Number of mixture components. Default 3.
#' @param max_iter Integer. Maximum EM iterations. Default 100.
#' @param tol      Numeric. Log-likelihood convergence tolerance. Default 1e-6.
#' @param seed     Integer. Random seed. Default 123.
#'
#' @return A list with elements \code{weights}, \code{means}, \code{variances},
#'   \code{loglik}, and \code{cluster} (hard assignments via \code{which.max}).
#'
#' @examples
#' set.seed(5)
#' X <- matrix(rnorm(200 * 3), 200, 3)
#' res <- gaussian_mixture_em(X, k = 2)
#' table(res$cluster)
#'
#' @importFrom stats kmeans dnorm var
#' @export
gaussian_mixture_em <- function(X, k = 3, max_iter = 100, tol = 1e-6, seed = 123) {
  X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)
  set.seed(seed)
  init <- stats::kmeans(X, centers = k)
  mu <- init$centers
  weights <- rep(1 / k, k)
  sigma2 <- matrix(rep(apply(X, 2, stats::var), each = k), nrow = k, byrow = TRUE)

  loglik_prev <- -Inf
  for (iter in seq_len(max_iter)) {
    log_resp <- matrix(0, n, k)
    for (j in seq_len(k)) {
      sdj <- sqrt(pmax(sigma2[j, ], 1e-12))
      log_prob <- rowSums(stats::dnorm(X, mean = mu[j, ], sd = sdj, log = TRUE))
      log_resp[, j] <- log(weights[j] + 1e-12) + log_prob
    }
    log_sum <- apply(log_resp, 1, .log_sum_exp)
    resp <- exp(log_resp - log_sum)
    Nk <- colSums(resp)
    weights <- Nk / n
    mu <- (t(resp) %*% X) / Nk
    for (j in seq_len(k)) {
      diff <- sweep(X, 2, mu[j, ], "-")
      sigma2[j, ] <- colSums(resp[, j] * diff^2) / Nk[j]
    }
    loglik <- sum(log_sum)
    if (abs(loglik - loglik_prev) < tol) break
    loglik_prev <- loglik
  }

  list(
    weights   = weights,
    means     = mu,
    variances = sigma2,
    loglik    = loglik_prev,
    cluster   = apply(resp, 1, which.max)
  )
}

#' 2D Embedding for Visualisation
#'
#' Projects a numeric matrix down to two dimensions using PCA, UMAP, or t-SNE
#' for visual exploration of asset or regime clusters.
#'
#' @param X      Numeric matrix (N x D).
#' @param method Character. \code{"pca"} (default), \code{"umap"}, or
#'   \code{"tsne"}.
#' @param seed   Integer. Random seed. Default 123.
#'
#' @return A numeric matrix with two columns (\code{N x 2}).
#'
#' @examples
#' set.seed(3)
#' X <- matrix(rnorm(100 * 5), 100, 5)
#' emb <- embedding_2d(X, method = "pca")
#' plot(emb, pch = 19, col = "steelblue")
#'
#' @importFrom stats prcomp
#' @export
embedding_2d <- function(X, method = c("pca", "umap", "tsne"), seed = 123) {
  method <- match.arg(method)
  X <- as.matrix(X)
  set.seed(seed)
  if (method == "pca") {
    pca <- stats::prcomp(X, scale. = TRUE)
    return(pca$x[, 1:2, drop = FALSE])
  }
  if (method == "umap") {
    if (!requireNamespace("umap", quietly = TRUE))
      stop("Package 'umap' is required for UMAP embedding.")
    emb <- umap::umap(X)
    return(emb$layout)
  }
  if (!requireNamespace("Rtsne", quietly = TRUE))
    stop("Package 'Rtsne' is required for t-SNE embedding.")
  emb <- Rtsne::Rtsne(X, check_duplicates = FALSE)
  emb$Y
}
