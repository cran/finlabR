# ==========================================
# MODULE 1: Order Book Simulation
# ==========================================

#' Simulate a Basic Order Book
#'
#' Generates synthetic limit order book (LOB) snapshots over time by
#' combining a random-walk mid-price with Poisson-distributed depth and
#' a stochastic bid-ask spread.
#'
#' @param n_steps Integer. Number of time steps to simulate. Default 1000.
#' @param p0 Numeric. Initial mid-price. Default 100.
#'
#' @return A data.frame with columns \code{time}, \code{mid_price},
#'   \code{bid}, \code{ask}, \code{bid_depth}, and \code{ask_depth}.
#'
#' @examples
#' set.seed(42)
#' book <- simulate_orderbook(n_steps = 500, p0 = 100)
#' head(book)
#'
#' @importFrom stats rnorm rpois
#' @export
simulate_orderbook <- function(n_steps = 1000, p0 = 100) {
  # Simulate a random walk for the mid-price
  innovations <- rnorm(n_steps, mean = 0, sd = 0.05)
  mid_price <- p0 + cumsum(innovations)

  # Simulate order arrivals (Poisson-like via uniform distributions for simplicity here)
  bid_depth <- rpois(n_steps, lambda = 50) + 10
  ask_depth <- rpois(n_steps, lambda = 50) + 10

  # Simulate spread (mostly 1 tick, occasionally wider)
  spread <- sample(c(0.01, 0.02, 0.03), size = n_steps, replace = TRUE, prob = c(0.7, 0.2, 0.1))

  book <- data.frame(
    time = 1:n_steps,
    mid_price = mid_price,
    bid = mid_price - (spread / 2),
    ask = mid_price + (spread / 2),
    bid_depth = bid_depth,
    ask_depth = ask_depth
  )
  return(book)
}

# ==========================================
# MODULE 2: Feature Extraction
# ==========================================

#' Extract Market Microstructure Features
#'
#' Appends derived microstructure columns — spread, order-flow imbalance,
#' total depth, and a volatility proxy — to an order book snapshot data frame.
#'
#' @param book A data.frame produced by \code{simulate_orderbook()}.
#'
#' @return The input data.frame with four additional columns: \code{spread},
#'   \code{imbalance}, \code{depth_total}, and \code{volatility}.
#'
#' @examples
#' set.seed(1)
#' book <- simulate_orderbook(200)
#' book <- extract_features(book)
#' head(book[, c("spread", "imbalance", "volatility")])
#'
#' @export
extract_features <- function(book) {
  book$spread <- book$ask - book$bid
  # Imbalance: values near 1 mean heavy buy pressure, near 0 mean heavy sell pressure
  book$imbalance <- book$bid_depth / (book$bid_depth + book$ask_depth)
  book$depth_total <- book$bid_depth + book$ask_depth

  # Volatility proxy: rolling standard deviation of mid-price (simplified to diff here)
  book$volatility <- c(0, abs(diff(book$mid_price)))

  return(book)
}

# ==========================================
# MODULE 3: Statistical Learning
# ==========================================

#' Cluster Order Book States using K-Means
#'
#' Identifies market regimes by running k-means clustering on the four
#' microstructure features produced by \code{extract_features()}.  Features
#' are z-score scaled before clustering.
#'
#' @param features A data.frame of extracted features (output of
#'   \code{extract_features()}).
#' @param centers Integer. Number of clusters (regimes). Default 4.
#'
#' @return A list with two elements: \code{model} (the \code{kmeans} object)
#'   and \code{data} (the input data frame with a new \code{regime} column).
#'
#' @examples
#' set.seed(7)
#' book <- extract_features(simulate_orderbook(500))
#' result <- cluster_book_kmeans(book, centers = 3)
#' table(result$data$regime)
#'
#' @importFrom stats kmeans
#' @export
cluster_book_kmeans <- function(features, centers = 4) {
  # Select columns for clustering
  cluster_data <- features[, c("spread", "imbalance", "depth_total", "volatility")]
  # Scale data (crucial for k-means)
  cluster_data_scaled <- scale(cluster_data)

  km_model <- kmeans(cluster_data_scaled, centers = centers, nstart = 25)

  # Append regimes to the original data
  features$regime <- km_model$cluster
  return(list(model = km_model, data = features))
}

#' Predict Regime using kNN
#'
#' Classifies a new order book snapshot into one of the regimes learned by
#' \code{cluster_book_kmeans()} using k-nearest-neighbour classification.
#'
#' @param train_data A data.frame of historical snapshots that includes a
#'   \code{regime} column (i.e. output of \code{cluster_book_kmeans()$data}).
#' @param new_snapshot A single-row data.frame containing the same feature
#'   columns as \code{train_data}.
#' @param k Integer. Number of nearest neighbours. Default 5.
#'
#' @return A factor of length 1 with the predicted regime label.
#'
#' @examples
#' set.seed(3)
#' book  <- extract_features(simulate_orderbook(500))
#' res   <- cluster_book_kmeans(book, centers = 3)
#' pred  <- predict_regime_knn(res$data, res$data[1, ], k = 5)
#'
#' @importFrom class knn
#' @export
predict_regime_knn <- function(train_data, new_snapshot, k = 5) {
  train_features <- train_data[, c("spread", "imbalance", "depth_total", "volatility")]
  new_features <- new_snapshot[, c("spread", "imbalance", "depth_total", "volatility")]

  # Ensure target is a factor
  train_labels <- as.factor(train_data$regime)

  prediction <- class::knn(train = train_features,
                           test = new_features,
                           cl = train_labels,
                           k = k)
  return(prediction)
}

# ==========================================
# MODULE 4 & 5: Strategy Engine & Optimization
# ==========================================

#' Optimize Quoting Parameters via Gradient Descent
#'
#' Learns optimal market-making quoting parameters by minimising the mean
#' squared error between a linear spread model and a target spread vector.
#' The model is: \eqn{spread = a + b \cdot vol + c \cdot |inventory| + d \cdot imbalance}.
#'
#' @param data A data.frame of historical book data containing columns
#'   \code{volatility} and \code{imbalance} (output of \code{extract_features()}).
#' @param target_spread Numeric vector of ideal/observed spreads (length
#'   equal to \code{nrow(data)}).
#' @param learning_rate Numeric. Gradient descent step size (alpha). Default 0.01.
#' @param epochs Integer. Number of gradient descent iterations. Default 1000.
#'
#' @return A named numeric vector of four optimised parameters:
#'   \code{a} (intercept), \code{b} (volatility), \code{c} (inventory),
#'   \code{d} (imbalance).
#'
#' @examples
#' set.seed(2)
#' book   <- extract_features(simulate_orderbook(300))
#' target <- book$spread + rnorm(300, 0, 0.001)
#' optimize_quotes_gd(book, target, learning_rate = 0.005, epochs = 500)
#'
#' @export
optimize_quotes_gd <- function(data, target_spread, learning_rate = 0.01, epochs = 1000) {
  # Initialize parameters (a, b, c, d)
  theta <- c(0, 0, 0, 0)
  m <- nrow(data)

  # Features matrix (adding a column of 1s for the intercept 'a')
  # Assuming inventory is simulated or static for this skeleton
  X <- cbind(1, data$volatility, 0, data$imbalance) # 0 is a placeholder for |inventory|

  for (i in 1:epochs) {
    # Calculate predictions
    predictions <- X %*% theta

    # Calculate errors
    errors <- predictions - target_spread

    # Compute gradients
    gradients <- (1/m) * t(X) %*% errors

    # Update parameters
    theta <- theta - learning_rate * gradients
  }

  names(theta) <- c("a", "b", "c", "d")
  return(theta)
}

#' Evaluate Strategy PnL using CLT Confidence Intervals
#'
#' Applies the Central Limit Theorem to a vector of simulated daily
#' profit-and-loss values and returns the sample mean together with a
#' symmetric confidence interval.
#'
#' @param pnl_vector Numeric vector of simulated daily PnL values.
#' @param confidence_level Numeric. Desired confidence level. Default 0.95.
#'
#' @return A list with three elements: \code{mean_pnl}, \code{lower_ci},
#'   and \code{upper_ci}.
#'
#' @examples
#' set.seed(10)
#' pnl <- rnorm(252, mean = 50, sd = 300)
#' clt_pnl_ci(pnl, confidence_level = 0.95)
#'
#' @importFrom stats qnorm sd
#' @export
clt_pnl_ci <- function(pnl_vector, confidence_level = 0.95) {
  n <- length(pnl_vector)
  sample_mean <- mean(pnl_vector)
  sample_sd <- sd(pnl_vector)

  # Z-score for the confidence level
  alpha <- 1 - confidence_level
  z <- qnorm(1 - alpha/2)

  margin_of_error <- z * (sample_sd / sqrt(n))

  return(list(
    mean_pnl = sample_mean,
    lower_ci = sample_mean - margin_of_error,
    upper_ci = sample_mean + margin_of_error
  ))
}
