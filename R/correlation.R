#' Correlation Analysis Across Asset Groups
#'
#' Computes a Pearson, Spearman, or Kendall correlation matrix from either a
#' single return matrix or a named list of return matrices (one per asset
#' group). When a list is supplied, matrices are column-bound and column names
#' are prefixed with the group index.
#'
#' @param returns_list A numeric matrix/data.frame of returns (T x N), OR a
#'   named list of such matrices — one element per asset group.
#' @param method Character. Correlation method: \code{"pearson"} (default),
#'   \code{"spearman"}, or \code{"kendall"}.
#'
#' @return A symmetric numeric correlation matrix (N x N).
#'
#' @examples
#' set.seed(1)
#' R <- matrix(rnorm(300 * 4, 0.0003, 0.01), 300, 4)
#' colnames(R) <- c("EQ1", "EQ2", "CMD1", "BOND1")
#' asset_correlation(R)
#'
#' @importFrom stats cor
#' @export
asset_correlation <- function(returns_list,
                              method = c("pearson", "spearman", "kendall")) {
  method <- match.arg(method)
  if (is.list(returns_list)) {
    mats <- lapply(returns_list, .as_matrix)
    mat  <- do.call(cbind, mats)
    if (is.null(colnames(mat))) {
      # BUG FIX: .safe_colnames() takes only one argument; apply prefix manually
      nm <- unlist(lapply(seq_along(mats), function(i) {
        paste0("Group", i, "_", .safe_colnames(mats[[i]]))
      }))
      colnames(mat) <- nm
    }
  } else {
    mat <- .as_matrix(returns_list)
  }
  stats::cor(mat, use = "pairwise.complete.obs", method = method)
}
