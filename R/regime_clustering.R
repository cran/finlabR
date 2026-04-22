# ============================================================
#  R/regime_clustering.R  –  Market Regime Detection
# ============================================================
#
#  Implements:
#    • kmeans_regime()      – k-means regime detection on returns
#    • em_regime()          – EM / Gaussian Mixture Model regimes
#    • detect_regimes()     – feature engineering + classification
#    • regime_statistics()  – per-regime return/vol/Sharpe stats
#    • plot_regimes()       – time-series coloured by regime
#
# ============================================================

#' K-Means Market Regime Detection
#'
#' Clusters market observations into regimes using k-means on
#' engineered features: rolling return, rolling volatility,
#' and rolling Sharpe ratio.
#'
#' @param returns     Numeric vector or single-column matrix of returns.
#' @param k           Integer. Number of regimes. Default 3.
#' @param window      Integer. Rolling window for feature computation. Default 21.
#' @param n_starts    Integer. k-means restarts. Default 50.
#' @param seed        Integer. Random seed. Default 42.
#' @param freq        Integer. Periods per year. Default 252.
#'
#' @return A list: labels, centers, features, stats, dates (if xts).
#'
#' @examples
#' set.seed(42)
#' r <- c(rnorm(200, 0.001, 0.01),   # bull
#'        rnorm(100, -0.002, 0.025),  # bear
#'        rnorm(150, 0.0005, 0.008))  # low-vol
#' res <- kmeans_regime(r, k = 3)
#' table(res$labels)
#'
#' @importFrom stats kmeans sd
#' @export
kmeans_regime <- function(returns,
                          k        = 3,
                          window   = 21,
                          n_starts = 50,
                          seed     = 42,
                          freq     = 252) {
  set.seed(seed)
  r <- as.numeric(returns)
  n_obs <- length(r)
  
  # Feature engineering
  roll_mean <- zoo::rollapply(r, window, mean, fill = NA, align = "right")
  roll_sd   <- zoo::rollapply(r, window, sd,   fill = NA, align = "right")
  roll_sr   <- roll_mean / (roll_sd + 1e-8)
  
  features  <- cbind(roll_mean, roll_sd, roll_sr) * freq^c(1, 1, 1)
  features  <- scale(features)               # standardise
  ok        <- complete.cases(features)
  
  km <- stats::kmeans(features[ok, ], centers = k,
                      nstart = n_starts, iter.max = 300)
  
  labels_full <- rep(NA_integer_, n_obs)
  labels_full[ok] <- km$cluster
  
  # Label regimes by median return (1 = best, k = worst)
  med_ret <- tapply(r[ok], km$cluster, median)
  rank_map <- rank(-med_ret)            # descending
  labels_full[ok] <- rank_map[km$cluster]
  
  list(
    labels   = labels_full,
    centers  = km$centers,
    withinss = km$tot.withinss,
    features = features,
    ok       = ok,
    k        = k,
    returns  = r,
    window   = window,
    freq     = freq
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' EM Algorithm (Gaussian Mixture) Regime Detection
#'
#' Uses Expectation-Maximisation to fit a Gaussian Mixture Model on
#' rolling features. Requires the \pkg{mclust} package.
#'
#' @param returns Numeric vector of returns.
#' @param k       Integer. Number of components. Default 3.
#' @param window  Integer. Rolling window. Default 21.
#' @param freq    Integer. Periods per year. Default 252.
#'
#' @return A list: labels, probabilities, model, stats.
#'
#' @examples
#' if (requireNamespace("mclust", quietly = TRUE)) {
#'   ok <- tryCatch({
#'     mclust::Mclust(matrix(rnorm(20), 10, 2), G = 2, verbose = FALSE)
#'     TRUE
#'   }, error = function(e) FALSE)
#'   if (ok) {
#'     set.seed(1)
#'     r <- c(rnorm(200, 0.001, 0.01), rnorm(150, -0.002, 0.02))
#'     res <- em_regime(r, k = 2)
#'   }
#' }
#'
#' @export
em_regime <- function(returns, k = 3, window = 21, freq = 252) {
  if (!requireNamespace("mclust", quietly = TRUE)) {
    stop("Package 'mclust' needed. Install with: install.packages('mclust')")
  }
  # Workaround for environments where mclust::Mclust evals mclustBIC in parent frame
  mclustBIC <- mclust::mclustBIC
  
  r        <- as.numeric(returns)
  T_       <- length(r)
  roll_mean <- zoo::rollapply(r, window, mean, fill = NA, align = "right") * freq
  roll_sd   <- zoo::rollapply(r, window, sd,   fill = NA, align = "right") * sqrt(freq)
  
  features <- cbind(roll_mean, roll_sd)
  ok       <- complete.cases(features)
  feat_ok  <- features[ok, , drop = FALSE]
  
  mod <- mclust::Mclust(feat_ok, G = k, verbose = FALSE)
  labels_full <- rep(NA_integer_, T_)
  labels_full[ok] <- mod$classification
  
  # Rank by component mean return
  comp_means <- mod$parameters$mean[1, ]
  rank_map   <- rank(-comp_means)
  labels_full[ok] <- rank_map[labels_full[ok]]
  
  list(
    labels        = labels_full,
    probabilities = mod$z,
    bic           = mod$bic,
    model         = mod,
    returns       = r,
    k             = k
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Detect Regimes (General Interface)
#'
#' @param returns Numeric vector or matrix column of returns.
#' @param method  Character. "kmeans" or "em". Default "kmeans".
#' @param k       Integer. Number of regimes.
#' @param ...     Additional args passed to the method function.
#'
#' @return Result list from the chosen method.
#' @export
detect_regimes <- function(returns, method = "kmeans", k = 3, ...) {
  method <- match.arg(method, c("kmeans", "em"))
  if (method == "kmeans") kmeans_regime(returns, k = k, ...)
  else                     em_regime(returns, k = k, ...)
}

# ─────────────────────────────────────────────────────────────────────────────

#' Regime Statistics
#'
#' Computes per-regime return, volatility, Sharpe, and duration statistics.
#'
#' @param regime_obj Output from \code{kmeans_regime()} or \code{em_regime()}.
#'
#' @return A data.frame with per-regime statistics.
#'
#' @export
regime_statistics <- function(regime_obj) {
  r      <- regime_obj$returns
  labels <- regime_obj$labels
  freq   <- regime_obj$freq %||% 252
  k      <- regime_obj$k
  
  regime_names <- c("Bull", "Sideways", "Bear", "Crisis",
                    paste0("Regime_", 5:20))[seq_len(k)]
  
  stats_list <- lapply(seq_len(k), function(lbl) {
    idx <- which(labels == lbl)
    if (length(idx) < 5) return(NULL)
    r_sub <- r[idx]
    data.frame(
      Regime      = regime_names[lbl],
      N_Obs       = length(idx),
      Pct_Time    = round(length(idx) / sum(!is.na(labels)) * 100, 1),
      Ann_Return  = round(mean(r_sub) * freq, 4),
      Ann_Vol     = round(sd(r_sub) * sqrt(freq), 4),
      Sharpe      = round(mean(r_sub) / sd(r_sub) * sqrt(freq), 3),
      Max_Daily   = round(max(r_sub), 4),
      Min_Daily   = round(min(r_sub), 4),
      Skewness    = round(mean((r_sub - mean(r_sub))^3) / sd(r_sub)^3, 3),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, stats_list[!sapply(stats_list, is.null)])
}

# Helper null-coalesce
`%||%` <- function(a, b) if (!is.null(a)) a else b

# ─────────────────────────────────────────────────────────────────────────────

#' Plot Market Regimes
#'
#' Plots a time series of returns coloured by detected regime.
#'
#' @param regime_obj Output from \code{kmeans_regime()} or \code{em_regime()}.
#' @param dates      Optional Date/POSIXct vector. Uses index if xts.
#' @param title      Character. Plot title.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_line geom_point scale_color_manual
#'   labs theme_minimal theme element_text facet_wrap
#' @export
plot_regimes <- function(regime_obj, dates = NULL, title = "Market Regime Detection") {
  r      <- regime_obj$returns
  labels <- regime_obj$labels
  k      <- regime_obj$k
  T_     <- length(r)
  
  if (is.null(dates)) dates <- seq_len(T_)
  
  regime_names <- c("Bull", "Sideways", "Bear", "Crisis",
                    paste0("Regime_", 5:20))[seq_len(k)]
  colours <- c("#2dc653","#f4d35e","#e63946","#6a0572",
               "#4cc9f0","#fb8500","#8338ec","#3a86ff")[seq_len(k)]
  
  df <- data.frame(
    Date   = dates,
    Return = r,
    Regime = ifelse(is.na(labels), "Unknown",
                    regime_names[pmin(labels, k)])
  )
  
  regime_colours <- setNames(colours, regime_names)
  
  ggplot2::ggplot(df, ggplot2::aes(x = Date, y = Return, colour = Regime)) +
    ggplot2::geom_point(size = 0.9, alpha = 0.8) +
    ggplot2::geom_line(alpha = 0.4, size = 0.4) +
    ggplot2::scale_color_manual(values = regime_colours) +
    ggplot2::labs(title = title,
                  x = "Date / Observation", y = "Return",
                  colour = "Regime") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "top")
}
