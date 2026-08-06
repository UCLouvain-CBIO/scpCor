#' @title Agglomerative Hierarchical Clustering
#'
#' @description
#' Performs feature clustering (e.g., genes or proteins) on a pairwise
#' correlation matrix using AGNES (Agglomerative Nesting) followed by dynamic
#' tree cutting.
#'
#' @details
#' Pairwise correlation coefficients are converted into dissimilarity distances
#' ($1 - \text{corData}$). Agglomerative hierarchical clustering is computed via
#' \code{\link[cluster]{agnes}}, and adaptive module boundaries are identified
#' using \code{\link[dynamicTreeCut]{cutreeDynamic}}.
#'
#' @param corData A symmetric numeric matrix ($N \times N$) containing pairwise
#' correlation coefficients.
#' @param minCSize An integer specifying the minimum module size (number of
#' features per cluster). Default is 5.
#' @param method A character string specifying the agglomeration method passed to
#'   \code{\link[cluster]{agnes}} (e.g., \code{"average"}, \code{"complete"},
#'   \code{"single"}, \code{"ward"}). Default is \code{"average"}.
#'
#' @return A named list where each element represents a module ID and contains a
#' vector of feature identifiers assigned to that cluster. Unassigned features
#' (module 0) are excluded.
#'
#' @examples
#' # Create sample quantitative matrix (20 features x 30 samples)
#' set.seed(123)
#' features <- paste0("Gene_", 1:20)
#' dataQuant <- matrix(runif(20 * 30), nrow = 20, ncol = 30, dimnames = list(features, NULL))
#'
#' # Insert NAs randomly
#' dataQuant[sample(length(dataQuant), round(length(dataQuant) * 0.1))] <- NA
#'
#' # Calculate correlation matrix
#' r_cor <- cor(t(dataQuant), use = "pairwise.complete.obs")
#'
#' # Perform agglomerative clustering with dynamic tree cut
#' modules <- agglomerative(r_cor, minCSize = 3, method = "average")
#'
#' @importFrom cluster agnes
#' @importFrom dynamicTreeCut cutreeDynamic
#' @importFrom stats as.dist as.hclust
#' @export

agglomerative <- function(corData, minCSize = 5, method = "average"){

  hc <- agnes(as.dist(1 - corData), method = method)

  cluster_result <- cutreeDynamic(as.hclust(hc), minClusterSize = minCSize)

  clusters <- split(rownames(corData), cluster_result)

  clusters[["0"]] <- NULL # Remove garbage cluster

  return(clusters)
}

