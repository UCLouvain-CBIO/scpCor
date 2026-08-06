#' @title Hierarchical Clustering with Dynamic Tree Cut
#'
#' @description
#' Performs feature clustering (e.g., genes or proteins) on a pairwise
#' correlation matrix using hierarchical clustering followed by dynamic tree
#' cutting.
#'
#' @details
#' The dissimilarity matrix is calculated as \eqn{1 - \text{corData}}.
#' Hierarchical clustering is performed using \code{\link[stats]{hclust}}, and
#' adaptive module boundaries are identified using
#' \code{\link[dynamicTreeCut]{cutreeDynamic}}.
#'
#' @param corData A symmetric numeric matrix ($N \times N$) containing pairwise
#' correlation coefficients.
#' @param minCSize An integer specifying the minimum module size (number of
#' features per cluster). Default is 5.
#' @param method A character string specifying the agglomeration method passed
#' to \code{\link[stats]{hclust}} (e.g., \code{"average"}, \code{"complete"},
#' \code{"ward.D2"}). Default is \code{"average"}.
#'
#' @return A named list where each element represents a module ID and contains
#' a vector of feature identifiers assigned to that cluster. Unassigned features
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
#' # Perform hierarchical clustering with dynamic tree cut
#' modules <- hierarchical(r_cor, minCSize = 3, method = "average")
#'
#' @importFrom dynamicTreeCut cutreeDynamic
#' @importFrom stats hclust as.dist
#' @export

hierarchical <- function(corData, minCSize = 5, method = "average") {
  # Perform hierarchical clustering on the distance matrix (1 - correlation)
  geneTree <- hclust(as.dist(1 - corData), method = method)

  # Apply dynamic tree cutting to identify modules
  dynamicMods <- cutreeDynamic(dendro = geneTree, minClusterSize = minCSize)

  # Convert clustering results to a data frame
  modules <- as.data.frame(dynamicMods)
  rownames(modules) <- rownames(corData)

  # Split features into modules
  modules <- split(rownames(modules), as.factor(modules[, 1]), drop = TRUE)
  modules[["0"]] <- NULL # Remove garbage cluster
  return(modules)
}

