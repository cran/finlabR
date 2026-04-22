# ============================================================
#  monte_carlo_combined.R  -  Monte Carlo Simulation Toolkit
# ============================================================
#
#  -- APP 1 : Option Pricing -------------------------------
#    * simulate_gbm_paths()      - GBM price paths (steps x sims matrix)
#    * price_option_mc()         - European option price via MC
#    * price_option_binomial()   - European / American option via binomial tree
#    * option_price_summary()    - repeated MC pricing with mean & SD
#
#  -- APP 2 : Return Distribution & CLT -------------------
#    * gbm_simulation()          - GBM paths with exact / Euler method + stats
#    * mc_price_simulation()     - return distribution with CLT & CV estimates
#    * clt_demonstration()       - CLT visualisation across sample sizes
#    * mc_return_distribution()  - percentile table from mc_price_simulation()
#    * mc_statistics()           - formatted console summary
#    * plot_mc_paths()           - ggplot2 path visualisation (both apps)
#
# ============================================================


# +==========================================================+
# |              APP 1 - OPTION PRICING                      |
# +==========================================================+

#' Simulate GBM Price Paths
#'
#' Simulates stock price paths under Geometric Brownian Motion using the
#' exact log-normal increments. Returns a matrix with rows as time steps
#' and columns as simulations (compatible with App 1 option pricing workflow).
#'
#' @param S0      Initial price.
#' @param mu      Annual drift.
#' @param sigma   Annual volatility.
#' @param time_horizon Time horizon in years. Default 1.
#' @param n_steps Number of time steps. Default 252.
#' @param n_sims  Number of simulation paths. Default 1000.
#' @param seed    Integer random seed. Default NULL.
#'
#' @return Numeric matrix of simulated prices (n_steps+1 rows x n_sims cols).
#'
#' @examples
#' paths <- simulate_gbm_paths(S0 = 100, mu = 0.08, sigma = 0.2, seed = 42)
#' dim(paths)   # 253 x 1000
#'
#' @importFrom stats rnorm
#' @export
simulate_gbm_paths <- function(S0, mu, sigma, time_horizon = 1,
                               n_steps = 252, n_sims = 1000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  dt         <- time_horizon / n_steps
  increments <- (mu - 0.5 * sigma^2) * dt +
    sigma * sqrt(dt) * stats::rnorm(n_steps * n_sims)
  increments <- matrix(increments, nrow = n_steps, ncol = n_sims)
  log_paths  <- apply(increments, 2, cumsum)
  log_paths  <- rbind(rep(0, n_sims), log_paths)
  S0 * exp(log_paths)
}


# -----------------------------------------------------------------------------

#' Monte Carlo European Option Pricing
#'
#' Prices a European call or put option using Monte Carlo simulation under
#' risk-neutral GBM dynamics.
#'
#' @param S0     Spot price.
#' @param K      Strike price.
#' @param r      Risk-free rate (annualised).
#' @param sigma  Volatility (annualised).
#' @param time_to_maturity Time to maturity in years. Default 1.
#' @param n_sims Number of simulations. Default 10000.
#' @param type   Character. \code{"call"} or \code{"put"}.
#' @param seed   Integer random seed. Default NULL.
#'
#' @return A list with elements:
#'   \item{price}{Discounted Monte Carlo option price.}
#'   \item{std_error}{Standard error of the price estimate.}
#'
#' @examples
#' price_option_mc(S0 = 100, K = 100, r = 0.05, sigma = 0.2, seed = 1)
#'
#' @importFrom stats rnorm sd
#' @export
price_option_mc <- function(S0, K, r, sigma, time_to_maturity = 1,
                            n_sims = 10000,
                            type = c("call", "put"), seed = NULL) {
  type <- match.arg(type)
  if (!is.null(seed)) set.seed(seed)
  Z      <- stats::rnorm(n_sims)
  ST     <- S0 * exp((r - 0.5 * sigma^2) * time_to_maturity +
                       sigma * sqrt(time_to_maturity) * Z)
  payoff <- if (type == "call") pmax(ST - K, 0) else pmax(K - ST, 0)
  disc   <- exp(-r * time_to_maturity)
  list(
    price     = disc * mean(payoff),
    std_error = disc * stats::sd(payoff) / sqrt(n_sims)
  )
}


# -----------------------------------------------------------------------------

#' Binomial Tree Option Pricing (European / American)
#'
#' Prices European or American options using the Cox-Ross-Rubinstein (CRR)
#' binomial tree model.
#'
#' @param S0       Spot price.
#' @param K        Strike price.
#' @param r        Risk-free rate (annualised).
#' @param sigma    Volatility (annualised).
#' @param time_to_maturity Time to maturity in years. Default 1.
#' @param n_steps  Number of binomial tree steps. Default 100.
#' @param type     Character. \code{"call"} or \code{"put"}.
#' @param american Logical. \code{TRUE} for American option. Default FALSE.
#'
#' @return Scalar option price.
#'
#' @examples
#' price_option_binomial(S0 = 100, K = 100, r = 0.05, sigma = 0.2)
#' price_option_binomial(S0 = 100, K = 100, r = 0.05, sigma = 0.2,
#'                       american = TRUE, type = "put")
#'
#' @export
price_option_binomial <- function(S0, K, r, sigma, time_to_maturity = 1,
                                  n_steps = 100,
                                  type = c("call", "put"), american = FALSE) {
  type   <- match.arg(type)
  dt     <- time_to_maturity / n_steps
  u      <- exp(sigma * sqrt(dt))
  d      <- 1 / u
  disc   <- exp(-r * dt)
  p      <- (exp(r * dt) - d) / (u - d)
  prices <- S0 * u^(0:n_steps) * d^(n_steps:0)
  values <- if (type == "call") pmax(prices - K, 0) else pmax(K - prices, 0)

  for (i in seq_len(n_steps)) {
    values <- disc * (p * values[-1] + (1 - p) * values[-length(values)])
    if (american) {
      prices    <- S0 * u^(0:(n_steps - i)) * d^((n_steps - i):0)
      intrinsic <- if (type == "call") pmax(prices - K, 0) else pmax(K - prices, 0)
      values    <- pmax(values, intrinsic)
    }
  }
  values[1]
}


# -----------------------------------------------------------------------------

#' Option Pricing Summary via Repeated Monte Carlo
#'
#' Runs \code{price_option_mc()} multiple times and summarises the
#' distribution of price estimates across repetitions.
#'
#' @param n_reps Integer. Number of independent MC repetitions. Default 30.
#' @param ...    Additional parameters passed to \code{price_option_mc()}.
#'
#' @return A list with:
#'   \item{mean}{Mean price across repetitions.}
#'   \item{sd}{Standard deviation of prices across repetitions.}
#'   \item{prices}{Numeric vector of all repetition prices.}
#'
#' @examples
#' option_price_summary(n_reps = 20, S0 = 100, K = 100,
#'                      r = 0.05, sigma = 0.2, n_sims = 5000)
#'
#' @importFrom stats sd
#' @export
option_price_summary <- function(n_reps = 30, ...) {
  prices <- numeric(n_reps)
  for (i in seq_len(n_reps)) {
    prices[i] <- price_option_mc(...)$price
  }
  list(mean = mean(prices), sd = stats::sd(prices), prices = prices)
}


# +==========================================================+
# |         APP 2 - RETURN DISTRIBUTION & CLT               |
# +==========================================================+

#' Geometric Brownian Motion Simulation (Rich Output)
#'
#' Simulates stock price paths under GBM with a choice of exact log-normal
#' or Euler-Maruyama discretisation. Returns paths as a paths x time matrix
#' together with terminal-price summary statistics.
#'
#' @param S0      Initial stock price. Default 100.
#' @param mu      Annual drift. Default 0.08.
#' @param sigma   Annual volatility. Default 0.20.
#' @param time_horizon Time horizon in years. Default 1.
#' @param n_steps Number of time steps. Default 252.
#' @param n_paths Number of simulated paths. Default 1000.
#' @param seed    Integer seed. Default NULL.
#' @param method  Character. \code{"exact"} (default) or \code{"euler"}.
#'
#' @return A list with:
#'   \item{paths}{Numeric matrix (n_paths x n_steps+1) of simulated prices.}
#'   \item{time_grid}{Numeric vector of time points.}
#'   \item{stats}{Named list of terminal-price statistics.}
#'
#' @examples
#' sim <- gbm_simulation(S0 = 100, mu = 0.08, sigma = 0.20, n_paths = 500)
#' sim$stats$prob_profit
#'
#' @importFrom stats rnorm median sd quantile
#' @export
gbm_simulation <- function(S0      = 100,
                           mu      = 0.08,
                           sigma   = 0.20,
                           time_horizon = 1,
                           n_steps = 252,
                           n_paths = 1000,
                           seed    = NULL,
                           method  = "exact") {
  if (!is.null(seed)) set.seed(seed)
  dt        <- time_horizon / n_steps
  time_grid <- seq(0, time_horizon, by = dt)
  paths     <- matrix(S0, nrow = n_paths, ncol = n_steps + 1)

  if (method == "exact") {
    Z              <- matrix(stats::rnorm(n_paths * n_steps), n_paths, n_steps)
    log_increments <- (mu - 0.5 * sigma^2) * dt + sigma * sqrt(dt) * Z
    paths[, -1]    <- S0 * exp(t(apply(log_increments, 1, cumsum)))
  } else {
    # Euler-Maruyama discretisation
    Z <- matrix(stats::rnorm(n_paths * n_steps), n_paths, n_steps)
    for (j in seq_len(n_steps)) {
      paths[, j + 1] <- pmax(
        paths[, j] * (1 + mu * dt + sigma * sqrt(dt) * Z[, j]), 0
      )
    }
  }

  S_T      <- paths[, n_steps + 1]
  stats_out <- list(
    mean_terminal    = mean(S_T),
    median_terminal  = stats::median(S_T),
    sd_terminal      = stats::sd(S_T),
    perc_5           = stats::quantile(S_T, 0.05),
    perc_95          = stats::quantile(S_T, 0.95),
    prob_profit      = mean(S_T > S0),
    theoretical_mean = S0 * exp(mu * time_horizon),
    theoretical_sd   = S0 * exp(mu * time_horizon) *
      sqrt(exp(sigma^2 * time_horizon) - 1)
  )

  list(
    paths     = paths,
    time_grid = time_grid,
    S0 = S0, mu = mu, sigma = sigma, time_horizon = time_horizon,
    n_paths = n_paths, n_steps = n_steps,
    stats = stats_out
  )
}


# -----------------------------------------------------------------------------

#' Monte Carlo Price / Return Simulation
#'
#' Simulates portfolio or single-asset cumulative return paths from a
#' historical return series. Computes the terminal return distribution,
#' CLT convergence statistics, and k-fold forward-chain cross-validation
#' estimates of annualised return.
#'
#' @param returns    Numeric vector of historical returns.
#' @param n_paths    Integer. Number of simulation paths. Default 5000.
#' @param horizon    Integer. Steps forward. Default 252.
#' @param freq       Integer. Periods per year. Default 252.
#' @param seed       Integer. Default 42.
#' @param use_hist   Logical. Bootstrap from historical returns (block
#'                   resampling) instead of Normal draws. Default FALSE.
#' @param n_cv_folds Integer. Number of forward-chain CV folds. Default 5.
#'
#' @return A list with elements: paths_matrix, terminal_returns,
#'   mu_historical, sg_historical, perc5, perc95, prob_profit,
#'   clt_stats (data.frame), cv_estimates (data.frame).
#'
#' @examples
#' set.seed(1)
#' r <- rnorm(500, 0.0004, 0.012)
#' mc <- mc_price_simulation(r, n_paths = 1000, horizon = 252)
#' mc$prob_profit
#'
#' @importFrom stats rnorm quantile sd 
#' @export
mc_price_simulation <- function(returns,
                                n_paths    = 5000,
                                horizon    = 252,
                                freq       = 252,
                                seed       = 42,
                                use_hist   = FALSE,
                                n_cv_folds = 5) {
  set.seed(seed)
  r  <- as.numeric(returns)
  r  <- r[!is.na(r)]
  mu <- mean(r)
  sg <- stats::sd(r)

  # Simulate paths
  if (use_hist) {
    block_size <- 5
    paths_mat  <- replicate(n_paths, {
      n_blocks <- ceiling(horizon / block_size)
      starts   <- sample(seq_len(length(r) - block_size), n_blocks,
                         replace = TRUE)
      blocks   <- unlist(lapply(starts, function(s) r[s:(s + block_size - 1)]))
      cumsum(c(0, blocks[seq_len(horizon)]))
    })
  } else {
    Z         <- matrix(stats::rnorm(n_paths * horizon, mu, sg),
                        n_paths, horizon)
    paths_mat <- t(apply(Z, 1, function(z) cumsum(c(0, z))))
  }

  terminal_log_ret <- paths_mat[, horizon + 1]
  ann_return       <- terminal_log_ret / (horizon / freq)

  # CLT convergence: sample means for increasing N
  ns_grid   <- c(10, 50, 100, 500, 1000, 5000, min(n_paths, 50000))
  ns_grid   <- ns_grid[ns_grid <= n_paths]
  clt_means <- sapply(ns_grid, function(nn) {
    sub <- sample(ann_return, nn)
    c(mean = mean(sub), se = stats::sd(sub) / sqrt(nn))
  })
  clt_df <- data.frame(N    = ns_grid,
                       Mean = clt_means["mean", ],
                       SE   = clt_means["se", ])

  # Forward-chain k-fold cross-validation
  T_        <- length(r)
  fold_size <- floor(T_ / n_cv_folds)
  cv_est    <- sapply(seq_len(n_cv_folds - 1), function(fold) {
    train_end  <- fold * fold_size
    test_start <- train_end + 1
    test_end   <- min(test_start + fold_size - 1, T_)
    c(train_mu = mean(r[seq_len(train_end)]) * freq,
      test_mu  = mean(r[test_start:test_end])  * freq)
  })
  cv_df <- data.frame(Fold     = seq_len(n_cv_folds - 1),
                      Train_Mu = cv_est["train_mu", ],
                      Test_Mu  = cv_est["test_mu",  ])

  list(
    paths_matrix     = paths_mat,
    terminal_returns = ann_return,
    mu_historical    = mu * freq,
    sg_historical    = sg * sqrt(freq),
    perc5            = stats::quantile(ann_return, 0.05),
    perc95           = stats::quantile(ann_return, 0.95),
    prob_profit      = mean(ann_return > 0),
    clt_stats        = clt_df,
    cv_estimates     = cv_df
  )
}


# -----------------------------------------------------------------------------

#' CLT Demonstration
#'
#' Illustrates the Central Limit Theorem by drawing repeated samples of
#' increasing size from a population and plotting the distribution of sample
#' means against the theoretical Normal curve.
#'
#' @param data      Numeric vector. Population data (e.g. historical returns).
#' @param n_samples Integer vector. Sample sizes to test.
#'                  Default \code{c(5, 10, 30, 100)}.
#' @param n_reps    Integer. Repetitions per sample size. Default 2000.
#' @param seed      Integer. Default 123.
#'
#' @return A list with:
#'   \item{results}{data.frame of sample means and Shapiro-Wilk statistics.}
#'   \item{clt_plot}{A ggplot2 faceted histogram with Normal overlay.}
#'   \item{pop_mean}{Population mean.}
#'   \item{pop_sd}{Population standard deviation.}
#'
#' @examples
#' set.seed(1)
#' r <- rnorm(500, 0.0004, 0.012)
#' clt <- clt_demonstration(r)
#' clt$clt_plot
#'
#' @importFrom stats shapiro.test dnorm
#' @importFrom ggplot2 ggplot aes geom_histogram geom_line facet_wrap
#'   after_stat labs theme_minimal label_bquote
#' @export
clt_demonstration <- function(data,
                              n_samples = c(5, 10, 30, 100),
                              n_reps    = 2000,
                              seed      = 123) {
  set.seed(seed)
  pop      <- as.numeric(data)
  pop      <- pop[!is.na(pop)]
  pop_mean <- mean(pop)
  pop_sd   <- stats::sd(pop)

  results <- do.call(rbind, lapply(n_samples, function(n) {
    means <- replicate(n_reps, mean(sample(pop, n, replace = TRUE)))
    sw    <- if (length(means) > 5000) {
      stats::shapiro.test(sample(means, 5000))
    } else {
      stats::shapiro.test(means)
    }
    data.frame(n       = n,
               mean    = means,
               SW_stat = as.numeric(sw$statistic),
               SW_pval = as.numeric(sw$p.value))
  }))

  norm_df <- do.call(rbind, lapply(n_samples, function(n) {
    se    <- pop_sd / sqrt(n)
    x_seq <- seq(pop_mean - 4 * se, pop_mean + 4 * se, length.out = 200)
    data.frame(n = n, x = x_seq, y = stats::dnorm(x_seq, pop_mean, se))
  }))

  clt_plot <- ggplot2::ggplot(results, ggplot2::aes(x = mean)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                            bins = 50, fill = "#4cc9f0", alpha = 0.7) +
    ggplot2::geom_line(data = norm_df, ggplot2::aes(x = x, y = y),
                       colour = "#f72585", linewidth = 1,
                       inherit.aes = FALSE) +
    ggplot2::facet_wrap(~n, scales = "free",
                        labeller = ggplot2::label_bquote(n == .(n))) +
    ggplot2::labs(
      title    = "Central Limit Theorem: Distribution of Sample Means",
      subtitle = "Red curve = theoretical Normal distribution",
      x = "Sample Mean", y = "Density"
    ) +
    ggplot2::theme_minimal(base_size = 12)

  list(results  = results,
       clt_plot = clt_plot,
       pop_mean = pop_mean,
       pop_sd   = pop_sd)
}


# -----------------------------------------------------------------------------

#' Monte Carlo Return Distribution Table
#'
#' Extracts a percentile table of annualised terminal returns from the output
#' of \code{mc_price_simulation()}.
#'
#' @param mc_obj Output from \code{mc_price_simulation()}.
#'
#' @return A data.frame with columns Percentile and AnnReturn.
#'
#' @importFrom stats quantile
#' @export
mc_return_distribution <- function(mc_obj) {
  ann_r <- mc_obj$terminal_returns
  percs <- c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
  vals  <- stats::quantile(ann_r, percs)
  data.frame(
    Percentile = paste0(percs * 100, "%"),
    AnnReturn  = round(as.numeric(vals), 4),
    stringsAsFactors = FALSE
  )
}


# -----------------------------------------------------------------------------

#' Monte Carlo Statistics Summary
#'
#' Prints a formatted console report of key statistics from
#' \code{mc_price_simulation()} output, including CLT convergence and
#' cross-validation estimates.
#'
#' @param mc_obj Output from \code{mc_price_simulation()}.
#'
#' @return Invisibly returns \code{mc_obj}.
#' @export
mc_statistics <- function(mc_obj) {
  cat("=======================================\n")
  cat("   MONTE CARLO SIMULATION STATISTICS   \n")
  cat("=======================================\n\n")
  cat(sprintf("  Expected Ann. Return : %.2f%%\n", mc_obj$mu_historical * 100))
  cat(sprintf("  Ann. Volatility      : %.2f%%\n", mc_obj$sg_historical * 100))
  cat(sprintf("  5th Percentile       : %.2f%%\n", mc_obj$perc5  * 100))
  cat(sprintf("  95th Percentile      : %.2f%%\n", mc_obj$perc95 * 100))
  cat(sprintf("  Probability of Profit: %.1f%%\n", mc_obj$prob_profit * 100))
  cat("\n-- CLT Convergence ---------------------\n")
  print(mc_obj$clt_stats)
  cat("\n-- Cross-Validation Estimates ----------\n")
  print(mc_obj$cv_estimates)
  invisible(mc_obj)
}


# -----------------------------------------------------------------------------

#' Plot Monte Carlo Paths
#'
#' Plots a random sample of simulated price or cumulative-return paths.
#' Accepts output from either \code{gbm_simulation()} (App 2) or
#' \code{mc_price_simulation()} (App 2), making it usable across both apps.
#'
#' @param mc_obj Output from \code{gbm_simulation()} or
#'               \code{mc_price_simulation()}.
#' @param n_show Integer. Maximum number of paths to display. Default 200.
#' @param title  Character. Plot title.
#'
#' @return A ggplot2 object.
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_hline labs theme_minimal
#' @export
plot_mc_paths <- function(mc_obj, n_show = 200,
                          title = "Monte Carlo Price Paths") {
  paths <- if (!is.null(mc_obj$paths)) mc_obj$paths else mc_obj$paths_matrix
  tg    <- if (!is.null(mc_obj$time_grid)) mc_obj$time_grid else
    seq_len(ncol(paths)) - 1
  n     <- min(n_show, nrow(paths))
  idx   <- sample(nrow(paths), n)

  df <- do.call(rbind, lapply(seq_along(idx), function(i) {
    data.frame(t = tg, price = paths[idx[i], ], sim = i)
  }))

  ggplot2::ggplot(df, ggplot2::aes(x = t, y = price, group = sim)) +
    ggplot2::geom_line(alpha = 0.12, colour = "#4361ee", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = paths[1, 1], colour = "#f72585",
                        linetype = "dashed", linewidth = 1) +
    ggplot2::labs(title = title,
                  x = "Time", y = "Price / Cumulative Return") +
    ggplot2::theme_minimal(base_size = 13)
}
