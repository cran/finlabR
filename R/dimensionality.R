# ============================================================
#  R/dimensionality.R  –  PCA, t-SNE, UMAP Dimensionality Reduction
# ============================================================

#' Portfolio PCA Analysis
#'
#' Performs Principal Component Analysis on asset returns.
#' Identifies dominant factors, factor loadings, and variance explained.
#'
#' @param returns   Numeric matrix (T x N) of asset returns.
#' @param scale_    Logical. Standardise returns before PCA. Default TRUE.
#' @param n_comp    Integer. Number of components to retain. Default NULL (all).
#' @param freq      Integer. Periods per year. Default 252.
#'
#' @return A list: pca_obj, loadings, scores, var_explained, cumulative_var.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(300 * 8, 0.0002, 0.01), 300, 8)
#' colnames(R) <- paste0("Asset", 1:8)
#' pca <- portfolio_pca(R)
#' pca$var_explained
#'
#' @importFrom stats prcomp
#' @export
portfolio_pca <- function(returns, scale_ = TRUE, n_comp = NULL, freq = 252) {
  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(ncol(R)))
  
  pca <- stats::prcomp(R, center = TRUE, scale. = scale_)
  
  var_expl <- pca$sdev^2 / sum(pca$sdev^2)
  cum_var  <- cumsum(var_expl)
  
  if (!is.null(n_comp)) {
    n_comp <- min(n_comp, ncol(R))
  } else {
    n_comp <- ncol(R)
  }
  
  loadings_mat <- pca$rotation[, seq_len(n_comp), drop = FALSE]
  scores_mat   <- pca$x[, seq_len(n_comp), drop = FALSE]
  
  # Factor interpretation: dominant asset in each PC
  factor_names <- apply(abs(loadings_mat), 2, function(col) {
    nm[which.max(col)]
  })
  
  list(
    pca_obj       = pca,
    loadings      = loadings_mat,
    scores        = scores_mat,
    var_explained = var_expl[seq_len(n_comp)],
    cumulative_var = cum_var[seq_len(n_comp)],
    factor_names  = factor_names,
    n_comp        = n_comp,
    assets        = nm
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Portfolio t-SNE Embedding
#'
#' Reduces high-dimensional return data to 2D using t-SNE.
#' Useful for visualising clusters in asset return space.
#'
#' @param returns    Numeric matrix (T x N) of returns.
#' @param perplexity Numeric. t-SNE perplexity. Default 30.
#' @param n_iter     Integer. t-SNE iterations. Default 1000.
#' @param dims       Integer. Output dimensions (2 or 3). Default 2.
#' @param scale_     Logical. Standardise inputs. Default TRUE.
#' @param seed       Integer. Default 42.
#' @param use_pca_first Logical. Pre-reduce with PCA. Default TRUE.
#' @param pca_dims   Integer. PCA dims before t-SNE. Default 20.
#'
#' @return A list: embedding (T x dims), perplexity, note.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(300 * 10, 0.0002, 0.01), 300, 10)
#' ts <- portfolio_tsne(R, perplexity = 30)
#' head(ts$embedding)
#'
#' @export
portfolio_tsne <- function(returns,
                           perplexity   = 30,
                           n_iter       = 1000,
                           dims         = 2,
                           scale_       = TRUE,
                           seed         = 42,
                           use_pca_first = TRUE,
                           pca_dims     = 20) {
  if (!requireNamespace("Rtsne", quietly = TRUE)) {
    stop("Package 'Rtsne' needed. Install with: install.packages('Rtsne')")
  }
  
  set.seed(seed)
  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  
  if (scale_) R <- scale(R)
  
  # Optional PCA pre-reduction
  if (use_pca_first && ncol(R) > pca_dims) {
    pca <- stats::prcomp(R, center = FALSE)
    R   <- pca$x[, seq_len(min(pca_dims, ncol(pca$x)))]
  }
  
  # Clamp perplexity
  perp_max   <- floor((nrow(R) - 1) / 3)
  perplexity <- min(perplexity, perp_max)
  
  tsne_out <- Rtsne::Rtsne(R,
                           dims       = dims,
                           perplexity = perplexity,
                           max_iter   = n_iter,
                           check_duplicates = FALSE,
                           verbose    = FALSE)
  
  list(
    embedding  = tsne_out$Y,
    costs      = tsne_out$costs,
    perplexity = perplexity,
    n_iter     = n_iter,
    dims       = dims
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Portfolio UMAP Embedding
#'
#' Reduces returns matrix to 2D using UMAP.
#'
#' @param returns     Numeric matrix of returns.
#' @param n_neighbors Integer. UMAP neighbours. Default 15.
#' @param min_dist    Numeric. UMAP min_dist. Default 0.1.
#' @param dims        Integer. Output dimensions. Default 2.
#' @param scale_      Logical. Default TRUE.
#' @param seed        Integer. Default 42.
#'
#' @return A list: embedding, config.
#'
#' @export
portfolio_umap <- function(returns,
                           n_neighbors = 15,
                           min_dist    = 0.1,
                           dims        = 2,
                           scale_      = TRUE,
                           seed        = 42) {
  if (!requireNamespace("umap", quietly = TRUE)) {
    stop("Package 'umap' needed. Install with: install.packages('umap')")
  }
  
  set.seed(seed)
  R <- as.matrix(returns)
  R <- R[complete.cases(R), ]
  if (scale_) R <- scale(R)
  
  config        <- umap::umap.defaults
  config$n_components  <- dims
  config$n_neighbors   <- min(n_neighbors, nrow(R) - 2)
  config$min_dist      <- min_dist
  config$random_state  <- seed
  
  umap_out <- umap::umap(R, config = config)
  
  list(
    embedding  = umap_out$layout,
    config     = config,
    knn        = umap_out$knn
  )
}

# ─────────────────────────────────────────────────────────────────────────────

#' Plot PCA Biplot
#'
#' @param pca_obj  Output from \code{portfolio_pca()}.
#' @param pc_x     Integer. PC on x-axis. Default 1.
#' @param pc_y     Integer. PC on y-axis. Default 2.
#' @param colour_by Optional numeric vector to colour observations by. Default NULL.
#' @param title    Character.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_point geom_segment geom_text labs
#'   theme_minimal scale_color_gradient
#' @export
plot_pca_biplot <- function(pca_obj, pc_x = 1, pc_y = 2,
                            colour_by = NULL,
                            title = "PCA Biplot") {
  scores   <- as.data.frame(pca_obj$scores)
  loadings <- as.data.frame(pca_obj$loadings)
  nm       <- pca_obj$assets
  ve       <- round(pca_obj$var_explained * 100, 1)
  
  x_nm <- paste0("PC", pc_x)
  y_nm <- paste0("PC", pc_y)
  names(scores)[c(pc_x, pc_y)] <- c("PC_X", "PC_Y")
  names(loadings)[c(pc_x, pc_y)] <- c("PC_X", "PC_Y")
  
  if (!is.null(colour_by)) scores$colour <- colour_by[seq_len(nrow(scores))]
  
  # Scale loadings to fit on scores
  scale_factor <- max(abs(scores[, c("PC_X","PC_Y")])) /
    max(abs(loadings[, c("PC_X","PC_Y")])) * 0.4
  
  load_scaled <- loadings[, c("PC_X","PC_Y")] * scale_factor
  load_scaled$Label <- nm
  
  p <- ggplot2::ggplot()
  
  if (!is.null(colour_by)) {
    p <- p + ggplot2::geom_point(data = scores,
                                 ggplot2::aes(x = PC_X, y = PC_Y, colour = colour),
                                 alpha = 0.6, size = 1.8) +
      ggplot2::scale_color_gradient(low = "#4cc9f0", high = "#f72585",
                                    name = "Colour")
  } else {
    p <- p + ggplot2::geom_point(data = scores,
                                 ggplot2::aes(x = PC_X, y = PC_Y),
                                 colour = "#4361ee", alpha = 0.5, size = 1.5)
  }
  
  p + ggplot2::geom_segment(data = load_scaled,
                            ggplot2::aes(x = 0, y = 0, xend = PC_X, yend = PC_Y),
                            arrow = grid::arrow(length = grid::unit(0.15, "cm")),
                            colour = "#e63946", size = 0.9) +
    ggplot2::geom_text(data = load_scaled,
                       ggplot2::aes(x = PC_X * 1.15, y = PC_Y * 1.15, label = Label),
                       colour = "#e63946", size = 3.5) +
    ggplot2::labs(
      title    = title,
      x        = sprintf("%s (%.1f%% var.)", x_nm, ve[pc_x]),
      y        = sprintf("%s (%.1f%% var.)", y_nm, ve[pc_y])
    ) +
    ggplot2::theme_minimal(base_size = 13)
}

# ─────────────────────────────────────────────────────────────────────────────

#' Scree Plot
#'
#' @param pca_obj Output from \code{portfolio_pca()}.
#' @param title   Character.
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_bar geom_line geom_point labs theme_minimal
#' @export
scree_plot <- function(pca_obj, title = "Scree Plot (PCA Variance Explained)") {
  df <- data.frame(
    PC       = seq_along(pca_obj$var_explained),
    VarExpl  = pca_obj$var_explained * 100,
    CumVar   = pca_obj$cumulative_var * 100
  )
  
  ggplot2::ggplot(df) +
    ggplot2::geom_bar(ggplot2::aes(x = PC, y = VarExpl),
                      stat = "identity", fill = "#4cc9f0", alpha = 0.8) +
    ggplot2::geom_line(ggplot2::aes(x = PC, y = CumVar),
                       colour = "#f72585", size = 1) +
    ggplot2::geom_point(ggplot2::aes(x = PC, y = CumVar),
                        colour = "#f72585", size = 2.5) +
    ggplot2::labs(title = title,
                  x = "Principal Component",
                  y = "Variance Explained (%)") +
    ggplot2::theme_minimal(base_size = 13)
}

# ─────────────────────────────────────────────────────────────────────────────

#' Plot 2D Embedding (t-SNE or UMAP)
#'
#' @param embed_obj Output from \code{portfolio_tsne()} or \code{portfolio_umap()}.
#' @param labels    Optional factor / character vector for colouring. Default NULL.
#' @param title     Character.
#' @param method    Character. Label for subtitle. Default "t-SNE".
#'
#' @return A ggplot2 object.
#' @importFrom ggplot2 ggplot aes geom_point labs theme_minimal scale_color_brewer
#' @export
plot_embedding <- function(embed_obj, labels = NULL,
                           title = "2D Embedding",
                           method = "t-SNE") {
  emb <- as.data.frame(embed_obj$embedding)
  names(emb)[1:2] <- c("Dim1", "Dim2")
  
  if (!is.null(labels)) {
    emb$Label <- as.character(labels[seq_len(nrow(emb))])
    p <- ggplot2::ggplot(emb, ggplot2::aes(Dim1, Dim2, colour = Label)) +
      ggplot2::geom_point(alpha = 0.7, size = 1.8) +
      ggplot2::scale_color_brewer(palette = "Set1", name = "Cluster")
  } else {
    p <- ggplot2::ggplot(emb, ggplot2::aes(Dim1, Dim2)) +
      ggplot2::geom_point(colour = "#4361ee", alpha = 0.6, size = 1.5)
  }
  
  p + ggplot2::labs(title = title,
                    subtitle = sprintf("%s embedding", method),
                    x = "Dimension 1", y = "Dimension 2") +
    ggplot2::theme_minimal(base_size = 13)
}