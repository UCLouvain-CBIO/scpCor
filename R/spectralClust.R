#' @title Spectral Clustering for Protein Module Detection
#'
#' @description
#' Performs spectral clustering on features (e.g., genes or proteins) using an
#' affinity matrix.
#'
#' @details
#' The function first constructs a pairwise distance matrix using
#' \code{\link[SNFtool]{dist2}} and converts it into an affinity (similarity)
#' matrix via \code{\link[SNFtool]{affinityMatrix}}. Spectral clustering is then
#' performed using \code{\link[SNFtool]{spectralClustering}}. Clusters
#' containing fewer features than \code{minCSize} are removed, and remaining
#' modules are sequentially re-indexed.
#'
#' @param dataQuant A numeric matrix or data frame of quantitative data with
#' features in rows and samples in columns.
#' @param n_clust An integer specifying the target number of clusters. Default
#' is 5.
#' @param type An integer indicating the spectral clustering formulation variant
#' (passed to \code{\link[SNFtool]{spectralClustering}})
#' @param minCSize An integer specifying the minimum module size (number of
#' features per cluster). Modules with fewer features than `minCSize` are
#' filtered out. Default is 5.
#'
#' @return A named list where each element represents a cluster module
#' containing a vector of feature names assigned to it.
#'
#' @examples
#' # Create a sample quantitative matrix (50 features x 20 samples)
#' set.seed(123)
#' dataQuant <- matrix(runif(50 * 20), nrow = 50, ncol = 20)
#' rownames(dataQuant) <- paste0("Gene_", 1:50)
#'
#' # Perform spectral clustering into 4 modules with minimum size of 5
#' spectral_modules <- spectralClust(dataQuant, n_clust = 4, type = 3, minCSize = 5)
#'
#' @importFrom SNFtool dist2 affinityMatrix spectralClustering
#' @export

spectralClust <- function(dataQuant, n_clust = 5, type = 3, minCSize = 5) {
  Distaa <-  (dist2(as.matrix(dataQuant), as.matrix(dataQuant)))^(1/2)
  W1 <- affinityMatrix(Distaa, 20, 0.5)

  # spectralClustering
  cluster_result <- spectralClustering(affinity = W1, K = n_clust, type = type)

  # Create the named list where keys are cluster names and values are protein IDs
  res <- split(rownames(W1), cluster_result)

  res <- res[lapply(res, length) >= minCSize]
  if (length(res) == 0) return (list())
  names(res) <- 1:length(res)

  return (res)
}

