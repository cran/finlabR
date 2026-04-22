# ============================================================
#  R/option_pricing.R  –  Option Pricing Engine
# ============================================================
#
#  Implements:
#    • bs_option_price()         – Black-Scholes analytical
#    • binomial_tree_option()    – European via CRR binomial tree
#    • american_option_binomial()– American option (early exercise)
#    • option_greeks()           – All Greeks (analytical BS)
#    • monte_carlo_option()      – Monte Carlo pricing
#    • option_price_simulation() – Large-N simulation of means & SDs
#    • plot_binomial_tree()      – Tree visualisation
#    • plot_option_simulation()  – CLT simulation output plot
#
# ============================================================

#' Black-Scholes Option Price
#'
#' @param S     Current stock price.
#' @param K     Strike price.
#' @param time_to_expiry Time to expiry in years.
#' @param r     Risk-free rate (continuous, annualised).
#' @param sigma Volatility (annualised).
#' @param type  "call" or "put". Default "call".
#' @param q     Dividend yield. Default 0.
#'
#' @return Numeric. Option price.
#'
#' @examples
#' bs_option_price(100, 100, 1, 0.05, 0.20, "call")
#' bs_option_price(100, 105, 0.5, 0.04, 0.25, "put")
#'
#' @importFrom stats pnorm dnorm
#' @export
bs_option_price <- function(S, K, time_to_expiry, r, sigma, type = "call", q = 0) {
  d1 <- (log(S / K) + (r - q + 0.5 * sigma^2) * time_to_expiry) /
    (sigma * sqrt(time_to_expiry))
  d2 <- d1 - sigma * sqrt(time_to_expiry)
  if (type == "call") {
    price <- S * exp(-q * time_to_expiry) * stats::pnorm(d1) -
             K * exp(-r * time_to_expiry) * stats::pnorm(d2)
  } else {
    price <- K * exp(-r * time_to_expiry) * stats::pnorm(-d2) -
             S * exp(-q * time_to_expiry) * stats::pnorm(-d1)
  }
  price
}

# ─────────────────────────────────────────────────────────────────────────────

#' Binomial Tree Option Pricing (European)
#'
#' Uses the Cox-Ross-Rubinstein (CRR) binomial model.
#'
#' @param S     Current stock price.
#' @param K     Strike price.
#' @param time_to_expiry Time to expiry (years).
#' @param r     Risk-free rate (annual, continuous).
#' @param sigma Volatility (annual).
#' @param n     Number of time steps. Default 100.
#' @param type  "call" or "put".
#'
#' @return A list: price, u, d, p, tree (stock price tree), option_tree.
#'
#' @examples
#' binomial_tree_option(S = 100, K = 100, time_to_expiry = 1,
#'                      r = 0.05, sigma = 0.20, n = 50)
#'
#' @export
binomial_tree_option <- function(S, K, time_to_expiry, r, sigma, n = 100,
                                 type = "call") {
  dt  <- time_to_expiry / n
  u   <- exp(sigma * sqrt(dt))
  d   <- 1 / u
  p   <- (exp(r * dt) - d) / (u - d)   # risk-neutral probability
  disc <- exp(-r * dt)

  # Build stock price tree
  stock_tree <- matrix(0, n + 1, n + 1)
  for (j in 0:n) {
    for (i in 0:j) {
      stock_tree[i + 1, j + 1] <- S * u^(j - i) * d^i
    }
  }

  # Terminal payoffs
  option_tree <- matrix(0, n + 1, n + 1)
  for (i in 0:n) {
    payoff <- stock_tree[i + 1, n + 1] - K
    option_tree[i + 1, n + 1] <- if (type == "call") max(payoff, 0) else max(-payoff, 0)
  }

  # Backward induction
  for (j in (n - 1):0) {
    for (i in 0:j) {
      option_tree[i + 1, j + 1] <-
        disc * (p * option_tree[i + 1, j + 2] +
                (1 - p) * option_tree[i + 2, j + 2])
    }
  }

  list(
    price       = option_tree[1, 1],
    u           = u,
    d           = d,
    p           = p,
    disc        = disc,
    stock_tree  = stock_tree,
    option_tree = option_tree,
    n           = n,
    type        = type,
    params      = list(S = S, K = K, time_to_expiry = time_to_expiry,
                       r = r, sigma = sigma)
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' American Option Pricing via Binomial Tree
#'
#' Extends the CRR binomial tree with early exercise at each node.
#' Correctly prices American puts and calls.
#'
#' @param S     Current stock price.
#' @param K     Strike price.
#' @param time_to_expiry Time to expiry (years).
#' @param r     Risk-free rate (annual, continuous).
#' @param sigma Volatility (annual).
#' @param n     Number of time steps. Default 200.
#' @param type  "call" or "put". American puts are commonly priced here.
#' @param q     Continuous dividend yield. Default 0.
#'
#' @return A list: price, early_exercise_boundary, european_price, early_premium.
#'
#' @examples
#' # American put (early exercise premium should be positive for ITM put)
#' am <- american_option_binomial(S = 100, K = 105, time_to_expiry = 1,
#'                                r = 0.05, sigma = 0.25, n = 200,
#'                                type = "put")
#' cat("American put:", am$price, "  European put:", am$european_price,
#'     "  Early premium:", am$early_premium, "\n")
#'
#' @export
american_option_binomial <- function(S, K, time_to_expiry, r, sigma, n = 200,
                                     type = "put", q = 0) {
  dt  <- time_to_expiry / n
  u   <- exp(sigma * sqrt(dt))
  d   <- 1 / u
  p   <- (exp((r - q) * dt) - d) / (u - d)
  disc <- exp(-r * dt)

  # Stock price tree
  stock_tree  <- matrix(0, n + 1, n + 1)
  option_tree <- matrix(0, n + 1, n + 1)
  ex_boundary <- numeric(n + 1)     # early exercise boundary

  for (j in 0:n) {
    for (i in 0:j) {
      stock_tree[i + 1, j + 1] <- S * (u^(j - i)) * (d^i)
    }
  }

  # Terminal payoffs
  for (i in 0:n) {
    St <- stock_tree[i + 1, n + 1]
    intrinsic <- if (type == "call") max(St - K, 0) else max(K - St, 0)
    option_tree[i + 1, n + 1] <- intrinsic
  }

  # Backward induction with early exercise check
  for (j in (n - 1):0) {
    ex_nodes <- 0
    for (i in 0:j) {
      St        <- stock_tree[i + 1, j + 1]
      intrinsic <- if (type == "call") max(St - K, 0) else max(K - St, 0)
      cont_val  <- disc * (p * option_tree[i + 1, j + 2] +
                           (1 - p) * option_tree[i + 2, j + 2])
      option_tree[i + 1, j + 1] <- max(intrinsic, cont_val)
      if (intrinsic >= cont_val && intrinsic > 0) ex_nodes <- ex_nodes + 1
    }
    # Record lowest stock price where early exercise is optimal
    ex_boundary[j + 1] <- if (ex_nodes > 0) {
      min(stock_tree[1:(j + 1), j + 1][
        option_tree[1:(j + 1), j + 1] ==
          (if (type == "call") pmax(stock_tree[1:(j+1), j+1] - K, 0)
           else pmax(K - stock_tree[1:(j+1), j+1], 0))])
    } else NA

  }

  # European price for comparison
  euro <- binomial_tree_option(S, K, time_to_expiry, r, sigma, n, type)$price

  list(
    price            = option_tree[1, 1],
    european_price   = euro,
    early_premium    = option_tree[1, 1] - euro,
    early_exercise_boundary = ex_boundary,
    stock_tree       = stock_tree,
    option_tree      = option_tree,
    u = u, d = d, p = p,
    params = list(S = S, K = K, time_to_expiry = time_to_expiry,
                  r = r, sigma = sigma, type = type)
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Option Greeks (Black-Scholes Analytical)
#'
#' @param S     Stock price.
#' @param K     Strike.
#' @param time_to_expiry Time to expiry.
#' @param r     Risk-free rate.
#' @param sigma Volatility.
#' @param type  "call" or "put".
#' @param q     Dividend yield. Default 0.
#'
#' @return Named numeric vector: Delta, Gamma, Theta, Vega, Rho.
#'
#' @examples
#' option_greeks(100, 100, 1, 0.05, 0.20, "call")
#'
#' @importFrom stats dnorm pnorm
#' @export
option_greeks <- function(S, K, time_to_expiry, r, sigma, type = "call", q = 0) {
  d1  <- (log(S / K) + (r - q + 0.5 * sigma^2) * time_to_expiry) /
    (sigma * sqrt(time_to_expiry))
  d2  <- d1 - sigma * sqrt(time_to_expiry)
  nd1 <- stats::dnorm(d1)

  if (type == "call") {
    delta <- exp(-q * time_to_expiry) * stats::pnorm(d1)
    rho   <- K * time_to_expiry * exp(-r * time_to_expiry) * stats::pnorm(d2) / 100
    theta <- (-(S * exp(-q * time_to_expiry) * nd1 * sigma) /
                (2 * sqrt(time_to_expiry))
              - r * K * exp(-r * time_to_expiry) * stats::pnorm(d2)
              + q * S * exp(-q * time_to_expiry) * stats::pnorm(d1)) / 365
  } else {
    delta <- -exp(-q * time_to_expiry) * stats::pnorm(-d1)
    rho   <- -K * time_to_expiry * exp(-r * time_to_expiry) * stats::pnorm(-d2) / 100
    theta <- (-(S * exp(-q * time_to_expiry) * nd1 * sigma) /
                (2 * sqrt(time_to_expiry))
              + r * K * exp(-r * time_to_expiry) * stats::pnorm(-d2)
              - q * S * exp(-q * time_to_expiry) * stats::pnorm(-d1)) / 365
  }

  gamma <- exp(-q * time_to_expiry) * nd1 / (S * sigma * sqrt(time_to_expiry))
  vega  <- S * exp(-q * time_to_expiry) * nd1 * sqrt(time_to_expiry) / 100

  c(Delta = delta, Gamma = gamma, Theta = theta, Vega = vega, Rho = rho)
}

# ─────────────────────────────────────────────────────────────────────────────

#' Monte Carlo Option Pricing
#'
#' Prices European options via GBM simulation.
#'
#' @param S     Stock price.
#' @param K     Strike.
#' @param time_to_expiry Time to expiry.
#' @param r     Risk-free rate.
#' @param sigma Volatility.
#' @param n_sim Integer. Number of simulations. Default 100000.
#' @param n_steps Integer. Number of time steps. Default 252.
#' @param type  "call" or "put".
#' @param seed  Random seed for reproducibility. Default NULL.
#'
#' @return A list: price, std_error, conf_interval, paths (sample).
#'
#' @importFrom stats rnorm
#' @export
monte_carlo_option <- function(S, K, time_to_expiry, r, sigma,
                               n_sim   = 100000,
                               n_steps = 252,
                               type    = "call",
                               seed    = NULL) {
  if (!is.null(seed)) set.seed(seed)
  dt    <- time_to_expiry / n_steps
  drift <- (r - 0.5 * sigma^2) * dt
  vol   <- sigma * sqrt(dt)

  # Simulate terminal prices using antithetic variates for variance reduction
  Z     <- matrix(stats::rnorm(n_sim * n_steps / 2), n_sim / 2, n_steps)
  Z     <- rbind(Z, -Z)          # antithetic
  logS  <- apply(Z, 1, function(z) cumsum(drift + vol * z))
  logS  <- t(logS)               # n_sim x n_steps
  S_T   <- S * exp(rowSums(drift + vol * Z))

  payoffs <- if (type == "call") pmax(S_T - K, 0) else pmax(K - S_T, 0)
  disc_payoffs <- exp(-r * time_to_expiry) * payoffs

  price    <- mean(disc_payoffs)
  se       <- sd(disc_payoffs) / sqrt(n_sim)
  ci       <- c(price - 1.96 * se, price + 1.96 * se)

  # Keep a sample of full paths for plotting
  n_paths_keep <- min(200, n_sim)
  time_grid    <- seq(0, time_to_expiry, length.out = n_steps + 1)
  sample_paths <- matrix(NA, n_paths_keep, n_steps + 1)
  sample_paths[, 1] <- S
  for (j in seq_len(n_steps)) {
    sample_paths[, j + 1] <- sample_paths[, j] *
      exp(drift + vol * Z[seq_len(n_paths_keep), j])
  }

  list(
    price         = price,
    std_error     = se,
    conf_interval = ci,
    bs_price      = bs_option_price(S, K, time_to_expiry, r, sigma, type),
    n_sim         = n_sim,
    paths         = list(time = time_grid, matrix = sample_paths),
    payoffs       = disc_payoffs,
    params        = list(S = S, K = K, time_to_expiry = time_to_expiry,
                         r = r, sigma = sigma, type = type)
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Option Price Simulation: CLT Demonstration (Large N)
#'
#' Simulates option prices over a large grid of (mean, sd) parameters
#' and demonstrates the Central Limit Theorem convergence.
#'
#' @param S       Stock price.
#' @param K       Strike.
#' @param time_to_expiry Time to expiry.
#' @param r       Risk-free rate.
#' @param sigma_grid Numeric vector of sigmas to test.
#' @param n_sim_vec Integer vector of simulation counts (e.g. CLT progression).
#' @param type    "call" or "put".
#' @param n_rep   Number of repetitions per configuration. Default 200.
#' @param seed    Integer seed. Default 123.
#'
#' @return A list: results data.frame, clt_plot, convergence_plot.
#'
#' @importFrom stats rnorm sd 
#' @importFrom ggplot2 ggplot aes geom_line geom_ribbon facet_wrap
#'   labs theme_minimal geom_hline geom_density
#' @export
option_price_simulation <- function(S         = 100,
                                    K         = 100,
                                    time_to_expiry = 1,
                                    r         = 0.05,
                                    sigma_grid = c(0.10, 0.20, 0.30, 0.40),
                                    n_sim_vec  = c(100, 500, 1000, 5000, 10000),
                                    type       = "call",
                                    n_rep      = 200,
                                    seed       = 123) {

  set.seed(seed)
  true_prices <- setNames(
    sapply(sigma_grid, function(s) bs_option_price(S, K, time_to_expiry, r, s, type)),
    paste0("sigma=", sigma_grid)
  )

  all_results <- vector("list",
                        length(sigma_grid) * length(n_sim_vec) * n_rep)
  idx <- 1L
  for (sig in sigma_grid) {
    true_p <- bs_option_price(S, K, time_to_expiry, r, sig, type)
    for (ns in n_sim_vec) {
      sim_prices <- replicate(n_rep, {
        dt    <- time_to_expiry / 252
        Z     <- matrix(stats::rnorm(ns * 252), ns, 252)
        S_T   <- S * exp(colSums(((r - 0.5*sig^2)*dt + sig*sqrt(dt)*t(Z))))
        pay   <- if (type=="call") pmax(S_T - K, 0) else pmax(K - S_T, 0)
        exp(-r * time_to_expiry) * mean(pay)
      })
      for (p in sim_prices) {
        all_results[[idx]] <- data.frame(
          sigma    = sig,
          n_sim    = ns,
          price    = p,
          true     = true_p,
          error    = p - true_p,
          rel_err  = (p - true_p) / true_p * 100
        )
        idx <- idx + 1L
      }
    }
  }
  results <- do.call(rbind, all_results)

  # Aggregated statistics
  agg <- aggregate(
    cbind(mean_price = price, sd_price = price, mean_err = error, sd_err = error) ~
      sigma + n_sim,
    data   = results,
    FUN    = function(x) c(mean = mean(x), sd = sd(x))
  )

  agg2 <- do.call(data.frame, lapply(names(agg), function(col) {
    if (is.matrix(agg[[col]])) {
      setNames(as.data.frame(agg[[col]]),
               paste0(col, c(".mean", ".sd")))
    } else agg[col]
  }))

  # CLT convergence plot: SD of price estimates vs n_sim
  conv_df <- aggregate(price ~ sigma + n_sim, data = results,
                       FUN = function(x) c(mn = mean(x), se = sd(x)))
  # conv_df$price is a matrix after aggregate with c(); flatten it safely
  price_mat <- as.data.frame(conv_df$price)
  names(price_mat) <- c("mean_price", "se_price")
  conv_df <- cbind(conv_df[, c("sigma", "n_sim")], price_mat)
  true_df <- data.frame(sigma = sigma_grid,
                         true_price = true_prices)
  conv_df <- merge(conv_df, true_df, by = "sigma")

  conv_plot <- ggplot2::ggplot(conv_df,
    ggplot2::aes(x = n_sim, colour = factor(sigma))) +
    ggplot2::geom_line(ggplot2::aes(y = se_price), size = 1) +
    ggplot2::facet_wrap(~ sigma, scales = "free_y",
                        labeller = ggplot2::label_bquote(sigma == .(sigma))) +
    ggplot2::scale_x_log10() +
    ggplot2::labs(title = "CLT Convergence: SE of MC Price Estimates vs N",
                  x     = "Number of Simulations (log scale)",
                  y     = "Std Error of Price Estimate",
                  colour = expression(sigma)) +
    ggplot2::theme_minimal(base_size = 12)

  # Distribution plot (CLT demo for largest n_sim)
  n_max   <- max(n_sim_vec)
  dist_df <- results[results$n_sim == n_max, ]

  clt_plot <- ggplot2::ggplot(dist_df,
    ggplot2::aes(x = price, fill = factor(sigma))) +
    ggplot2::geom_density(alpha = 0.6) +
    ggplot2::facet_wrap(~ sigma, scales = "free", ncol = 2) +
    ggplot2::labs(
      title = sprintf("CLT Demo: Distribution of MC Prices (N=%s, %s reps)",
                       format(n_max, big.mark=","), n_rep),
      x = "Simulated Option Price", y = "Density",
      fill = expression(sigma)) +
    ggplot2::theme_minimal(base_size = 12)

  list(
    results       = results,
    true_prices   = true_prices,
    convergence   = conv_df,
    conv_plot     = conv_plot,
    clt_plot      = clt_plot
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Plot Monte Carlo Option Paths
#'
#' @param mc_obj Output from \code{monte_carlo_option()}.
#' @param n_paths Integer. Number of paths to show. Default 100.
#' @param title   Character.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_line geom_hline labs theme_minimal
#'   scale_color_gradient
#' @importFrom reshape2 melt
#' @export
plot_option_simulation <- function(mc_obj, n_paths = 100,
                                   title = "Monte Carlo GBM Paths") {
  paths  <- mc_obj$paths
  time   <- paths$time
  mat    <- paths$matrix[seq_len(min(n_paths, nrow(paths$matrix))), ]
  df_list <- lapply(seq_len(nrow(mat)), function(i) {
    data.frame(time = time, price = mat[i, ], sim = i)
  })
  df <- do.call(rbind, df_list)
  K  <- mc_obj$params$K

  ggplot2::ggplot(df, ggplot2::aes(x = time, y = price, group = sim)) +
    ggplot2::geom_line(alpha = 0.15, colour = "#4cc9f0", size = 0.4) +
    ggplot2::geom_hline(yintercept = K, linetype = "dashed",
                        colour = "#f72585", size = 1) +
    ggplot2::labs(title = title,
                  subtitle = sprintf("MC Price: %.4f | BS Price: %.4f | CI: [%.4f, %.4f]",
                                     mc_obj$price, mc_obj$bs_price,
                                     mc_obj$conf_interval[1], mc_obj$conf_interval[2]),
                  x = "Time (years)", y = "Stock Price") +
    ggplot2::theme_minimal(base_size = 13)
}

# ─────────────────────────────────────────────────────────────────────────────

#' Plot Binomial Tree (Small Trees)
#'
#' Visualises the stock price nodes for a binomial tree.
#' Only recommended for n <= 15.
#'
#' @param bt_obj Output from \code{binomial_tree_option()} or
#'   \code{american_option_binomial()}.
#' @param show   Character. "stock" or "option". Default "stock".
#' @param title  Character.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_point geom_text labs theme_void
#'   scale_colour_gradient2 geom_segment
#' @export
plot_binomial_tree <- function(bt_obj, show = "stock",
                               title = "Binomial Tree") {
  n     <- bt_obj$n
  if (n > 20) {
    message("Tree is large (n>20). Showing only first 10 steps.")
    n <- 10
  }

  tree  <- if (show == "stock") bt_obj$stock_tree else bt_obj$option_tree
  nodes <- data.frame(x = numeric(0), y = numeric(0), val = numeric(0))
  edges <- data.frame(x1=numeric(0), y1=numeric(0), x2=numeric(0), y2=numeric(0))

  for (j in 0:n) {
    for (i in 0:j) {
      nodes <- rbind(nodes, data.frame(x = j, y = j/2 - i, val = tree[i+1, j+1]))
      if (j < n) {
        # up edge
        nodes_up   <- data.frame(x=j,   y=j/2-i,     x2=j+1, y2=(j+1)/2-i)
        edges <- rbind(edges, nodes_up)
        # down edge
        nodes_dn   <- data.frame(x=j,   y=j/2-i,     x2=j+1, y2=(j+1)/2-(i+1))
        edges <- rbind(edges, nodes_dn)
      }
    }
  }
  names(edges) <- c("x1","y1","x2","y2")

  ggplot2::ggplot() +
    ggplot2::geom_segment(data = edges,
      ggplot2::aes(x=x1,y=y1,xend=x2,yend=y2),
      colour = "grey70", size = 0.5) +
    ggplot2::geom_point(data = nodes,
      ggplot2::aes(x=x, y=y, colour=val), size=5) +
    ggplot2::scale_colour_gradient2(
      low="steelblue", mid="white", high="firebrick", midpoint=mean(nodes$val),
      name = if (show=="stock") "Stock\nPrice" else "Option\nValue") +
    ggplot2::geom_text(data=nodes,
      ggplot2::aes(x=x, y=y, label=round(val,2)),
      size=2.8, vjust=2.2, colour="black") +
    ggplot2::labs(title=title,
                  subtitle=sprintf("%s steps | u=%.4f d=%.4f p=%.4f",
                                   bt_obj$n, bt_obj$u, bt_obj$d, bt_obj$p),
                  x="Step", y="") +
    ggplot2::theme_void(base_size=12) +
    ggplot2::theme(plot.title=ggplot2::element_text(face="bold"),
                   legend.position="right",
                   axis.title.x=ggplot2::element_text())
}
