#' Example Price Data
#'
#' Returns a data frame of simulated daily closing prices for six synthetic
#' assets (three equities, one commodity, one crypto, one bond) covering
#' approximately 1 000 trading days starting 2018-01-01.
#'
#' @return A data frame with columns \code{date}, \code{EQ1}, \code{EQ2},
#'   \code{EQ3}, \code{CMD1}, \code{CRYPTO1}, and \code{BOND1}.
#'
#' @examples
#' prices <- get_example_prices()
#' head(prices)
#'
#' @export
get_example_prices <- function() {
  finlabR::example_prices
}

# ── Data-generation script (run once, not at package load) ────────────────────
# The block below is an optional helper to regenerate the example dataset in a
# temporary location. It is NOT executed when the package is loaded.
if (FALSE) {
n <- 1000
dates <- seq.Date(as.Date("2018-01-01"), by = "days", length.out = n)

sim_one <- function(mu, sigma, s0 = 100) {
  rets <- rnorm(n, mean = mu / 252, sd = sigma / sqrt(252))
  s0 * cumprod(exp(rets))
}

example_prices <- data.frame(
  date = dates,
  EQ1 = sim_one(0.08, 0.18, 100),
  EQ2 = sim_one(0.06, 0.15, 90),
  EQ3 = sim_one(0.10, 0.22, 120),
  CMD1 = sim_one(0.04, 0.25, 70),
  CRYPTO1 = sim_one(0.20, 0.80, 50),
  BOND1 = sim_one(0.03, 0.05, 100)
)

out_file <- file.path(tempdir(), "example_prices.rda")
save(example_prices, file = out_file)
message("Example data written to: ", out_file)

} # end if (FALSE)
