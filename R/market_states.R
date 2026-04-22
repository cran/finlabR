# ============================================================
#  R/market_states.R  -  Asset Clustering & Market States
# ============================================================

#' Portfolio Asset Clustering (Extended)
#'
#' Clusters portfolio assets using k-means, hierarchical, or EM methods on
#' correlation-transformed distance in PCA-reduced space. Returns rich
#' statistics including per-cluster summary, correlation matrix, and dendrogram.
#' For the general-purpose version see \code{\link{asset_clustering}}.
#'
#' @param returns  Numeric matrix (T x N) of asset returns.
#' @param k        Integer. Number of clusters. Default 3.
#' @param method   Character. "kmeans", "hierarchical", or "em". Default "kmeans".
#' @param n_pca    Integer. PCA dims before clustering. Default 5.
#' @param seed     Integer. Default 42.
#' @param freq     Integer. Default 252.
#'
#' @return A list: labels, cluster_stats, dendrogram, centers, cor_matrix.
#'
#' @examples
#' set.seed(42)
#' R <- matrix(rnorm(300 * 8, 0.0002, 0.01), 300, 8)
#' colnames(R) <- paste0("Asset", 1:8)
#' cl <- portfolio_asset_clustering(R, k = 3)
#' cl$cluster_stats
#'
#' @importFrom stats kmeans hclust cutree dist cor
#' @export
portfolio_asset_clustering <- function(returns,
                             k      = 3,
                             method = "kmeans",
                             n_pca  = 5,
                             seed   = 42,
                             freq   = 252) {
  set.seed(seed)
  R  <- as.matrix(returns)
  R  <- R[complete.cases(R), ]
  n  <- ncol(R)
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(n))
  
  mu  <- colMeans(R) * freq
  Sig <- stats::cov(R) * freq
  cor_mat <- stats::cor(R)
  
  # Distance matrix based on correlation
  dist_mat <- stats::as.dist(1 - cor_mat)
  
  if (method == "kmeans") {
    # Project onto correlation eigenvectors, then cluster
    pca      <- stats::prcomp(t(R), scale. = TRUE)
    feat_mat <- pca$x[, seq_len(min(n_pca, ncol(pca$x))), drop = FALSE]
    km       <- stats::kmeans(feat_mat, centers = k, nstart = 50,
                              iter.max = 300)
    labels   <- km$cluster
    centers  <- km$centers
    
  } else if (method == "hierarchical") {
    hc     <- stats::hclust(dist_mat, method = "ward.D2")
    labels <- stats::cutree(hc, k = k)
    centers <- NULL
    # Per-cluster centroid in return space
    centers <- do.call(rbind, lapply(seq_len(k), function(cl) {
      idx <- which(labels == cl)
      colMeans(R[, idx, drop = FALSE])
    }))
    
  } else if (method == "em") {
    if (!requireNamespace("mclust", quietly = TRUE))
      stop("Package 'mclust' needed.")
    pca     <- stats::prcomp(t(R), scale. = TRUE)
    feat_m  <- pca$x[, seq_len(min(n_pca, ncol(pca$x))), drop = FALSE]
    mod     <- mclust::Mclust(feat_m, G = k, verbose = FALSE)
    labels  <- mod$classification
    centers <- NULL
  }
  
  # Per-cluster statistics
  cluster_stats <- do.call(rbind, lapply(seq_len(k), function(cl) {
    idx <- which(labels == cl)
    nm_cl <- nm[idx]
    mu_cl <- mu[idx]; sg_cl <- sqrt(diag(Sig)[idx])
    data.frame(
      Cluster    = cl,
      Assets     = paste(nm_cl, collapse = ", "),
      N_Assets   = length(idx),
      Mean_Return = round(mean(mu_cl), 4),
      Mean_Vol   = round(mean(sg_cl), 4),
      Mean_Corr  = if (length(idx) > 1)
        round(mean(cor_mat[idx, idx][lower.tri(cor_mat[idx,idx])]), 3)
      else NA,
      stringsAsFactors = FALSE
    )
  }))
  
  # Hierarchical dendrogram (always compute for reference)
  hc_ref <- stats::hclust(dist_mat, method = "ward.D2")
  
  list(
    labels       = labels,
    asset_names  = nm,
    cluster_stats = cluster_stats,
    cor_matrix   = cor_mat,
    dist_matrix  = dist_mat,
    dendrogram   = hc_ref,
    centers      = centers,
    k            = k,
    method       = method
  )
}

# -----------------------------------------------------------------------------

#' Portfolio Clustering (full pipeline)
#'
#' Runs the complete asset clustering pipeline including PCA reduction,
#' k-means clustering, and regime assignment.
#'
#' @param returns    Numeric matrix of returns.
#' @param k          Integer. Clusters. Default 3.
#' @param freq       Integer. Default 252.
#' @param plot_all   Logical. Return all plots. Default TRUE.
#' @param seed       Integer. Default 42.
#'
#' @return A comprehensive list with clustering, plots, and statistics.
#' @export
portfolio_clustering <- function(returns, k = 3, freq = 252,
                                 plot_all = TRUE, seed = 42) {
  R <- as.matrix(returns); R <- R[complete.cases(R), ]
  nm <- colnames(R)
  if (is.null(nm)) nm <- paste0("Asset", seq_len(ncol(R)))
  
  # Step 1: Asset clustering
  cl  <- portfolio_asset_clustering(R, k = k, method = "kmeans", seed = seed, freq = freq)
  
  # Step 2: PCA
  pca <- portfolio_pca(R, scale_ = TRUE, freq = freq)
  
  # Step 3: t-SNE (on corr matrix)
  tsne_feat <- t(R)                 # assets as observations
  tsne_feat_sc <- scale(tsne_feat)
  if (ncol(tsne_feat_sc) > 50) {
    pc_pre <- stats::prcomp(tsne_feat_sc)
    tsne_feat_sc <- pc_pre$x[, seq_len(min(20, ncol(pc_pre$x)))]
  }
  perp <- min(5, floor((nrow(tsne_feat_sc) - 1) / 3))
  tsne_emb <- if (requireNamespace("Rtsne", quietly = TRUE) && perp >= 2) {
    set.seed(seed)
    Rtsne::Rtsne(tsne_feat_sc, dims = 2, perplexity = perp,
                 max_iter = 500, verbose = FALSE, check_duplicates = FALSE)$Y
  } else NULL
  
  plots <- list()
  
  # Heatmap
  plots$heatmap <- plot_correlation_heatmap(cl$cor_matrix,
                                            title = "Asset Correlation Matrix")
  
  # Cluster plot in PCA space
  scores_2d <- pca$scores[, 1:2, drop = FALSE]
  asset_scores <- do.call(rbind, lapply(nm, function(a) {
    apply(R[, a, drop = FALSE] %*% pca$pca_obj$rotation[a, 1:2, drop = FALSE],
          2, mean)
  }))
  cluster_df <- data.frame(
    Dim1    = as.numeric(pca$pca_obj$rotation[, 1]),
    Dim2    = as.numeric(pca$pca_obj$rotation[, 2]),
    Asset   = nm,
    Cluster = factor(cl$labels)
  )
  
  plots$cluster_pca <- ggplot2::ggplot(cluster_df,
                                       ggplot2::aes(Dim1, Dim2, colour = Cluster, label = Asset)) +
    ggplot2::geom_point(size = 5, alpha = 0.8) +
    ggplot2::geom_text(vjust = -0.8, size = 3.5) +
    ggplot2::scale_color_brewer(palette = "Set1") +
    ggplot2::labs(title = "Asset Clusters in PCA Space",
                  x = "PC1 Loadings", y = "PC2 Loadings") +
    ggplot2::theme_minimal(base_size = 13)
  
  # t-SNE cluster plot
  if (!is.null(tsne_emb)) {
    tsne_df <- data.frame(
      Dim1    = tsne_emb[, 1],
      Dim2    = tsne_emb[, 2],
      Asset   = nm,
      Cluster = factor(cl$labels)
    )
    plots$cluster_tsne <- ggplot2::ggplot(tsne_df,
                                          ggplot2::aes(Dim1, Dim2, colour = Cluster, label = Asset)) +
      ggplot2::geom_point(size = 4, alpha = 0.9) +
      ggplot2::geom_text(vjust = -0.9, size = 3.5) +
      ggplot2::scale_color_brewer(palette = "Set2") +
      ggplot2::labs(title = "Asset Clusters (t-SNE Embedding)",
                    x = "t-SNE 1", y = "t-SNE 2") +
      ggplot2::theme_minimal(base_size = 13)
  }
  
  list(
    clustering    = cl,
    pca           = pca,
    tsne_embedding = tsne_emb,
    plots         = plots
  )
}

# -----------------------------------------------------------------------------

#' Plot Asset Clusters
#'
#' @param cl_obj Output from \code{asset_clustering()}.
#' @param type   Character. "heatmap", "dendrogram", or "network". Default "heatmap".
#' @param title  Character.
#'
#' @return A ggplot2 object or base R plot.
#' @importFrom ggplot2 ggplot aes geom_tile geom_text labs theme_minimal
#' @export
plot_asset_clusters <- function(cl_obj, type = "heatmap",
                                title = "Asset Clustering") {
  if (type == "heatmap") {
    mat <- cl_obj$cor_matrix
    df  <- reshape2::melt(mat, varnames = c("V1","V2"), value.name = "corr")
    nm  <- cl_obj$asset_names
    cl_order <- order(cl_obj$labels)
    nm_ordered <- nm[cl_order]
    df$V1 <- factor(df$V1, levels = nm_ordered)
    df$V2 <- factor(df$V2, levels = nm_ordered)
    
    ggplot2::ggplot(df, ggplot2::aes(V1, V2, fill = corr)) +
      ggplot2::geom_tile(colour = "white") +
      ggplot2::scale_fill_gradient2(low="#2166ac",mid="white",high="#d6604d",
                                    midpoint=0, name="Corr") +
      ggplot2::geom_text(ggplot2::aes(label=round(corr,2)), size=2.8) +
      ggplot2::labs(title=title, x="", y="") +
      ggplot2::theme_minimal(base_size=12) +
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45, hjust=1))
    
  } else if (type == "dendrogram") {
    plot(cl_obj$dendrogram,
         main  = title,
         xlab  = "Assets",
         sub   = paste("k =", cl_obj$k, "clusters"),
         hang  = -1)
    stats::rect.hclust(cl_obj$dendrogram, k = cl_obj$k,
                       border = c("#e63946","#2dc653","#4cc9f0","#f4d35e"))
    invisible(NULL)
  }
}

# -----------------------------------------------------------------------------

#' Cluster Summary
#'
#' @param cl_obj Output from \code{asset_clustering()}.
#' @return Data.frame of cluster statistics.
#' @export
cluster_summary <- function(cl_obj) {
  cat("=================================\n")
  cat("  ASSET CLUSTERING SUMMARY\n")
  cat("=================================\n\n")
  print(cl_obj$cluster_stats)
  invisible(cl_obj$cluster_stats)
}