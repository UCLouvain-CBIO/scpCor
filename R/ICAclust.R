#' @title ICAclust: Independent Component Analysis-based Clustering
#'
#' @description
#' Performs feature clustering (e.g., genes or proteins) using Independent
#' Component Analysis (ICA) feature extraction combined with hierarchical
#' clustering and dynamic tree cutting.
#'
#' @details
#' This function uses Singular Value Decomposition (SVD) to determine the
#' number of components for ICA, and performs ICA to extract independent
#' components. Then, clusters the data using hierarchical clustering and detect
#' modules of features using cutreeDynamic function by setting minimum cluster
#' size.
#'
#' @param dataQuant A numeric matrix (features x samples).
#' @param var_thr A numeric threshold (default = 0.5) representing the
#' cumulative variance explained to select the number of components for ICA.
#' @param minCSize An integer specifying the minimum number of features.
#'
#' @return A list of modules, where each module is represented as a vector of
#' feature names.
#'
#' @references
#' Nascimento M, Silva FFE, Sáfadi T, Nascimento ACC, Ferreira TEM, Barroso LMA,
#' Ferreira Azevedo C, Guimarães SEF, Serão NVL. Independent Component Analysis
#' (ICA) based-clustering of temporal RNA-seq data. *PLoS One*. 2017 Jul
#' 17;12(7):e0181195. doi: 10.1371/journal.pone.0181195.
#'
#' @examples
#' # Create a 10x20 (features x samples) random matrix
#' set.seed(123)
#' dataQuant <- matrix(runif(10 * 20), nrow = 10, ncol = 20)
#' rownames(dataQuant) <- seq_len(nrow(dataQuant))
#'
#' # Perform clustering using ICAclust
#'
#' @importFrom fastICA fastICA
#' @importFrom stats dist
#' @export

ICAclust <- function(dataQuant, var_thr = 0.5, minCSize = 5) {

  # Singular Value Decomposition (SVD) to calculate variance explained
  svd_result <- svd(scale(dataQuant))
  sing_vals <- svd_result$d
  var_exp <- sing_vals^2 / sum(sing_vals^2)  # Variance explained by each singular value
  cum_var <- cumsum(var_exp)  # Cumulative variance explained

  # Determine the number of components based on the variance threshold
  n_components <- which(cum_var >= var_thr)[1]

  # Perform Independent Component Analysis (ICA)
  dataQuant.ICA <- fastICA(dataQuant, n.comp = n_components, method = "C", verbose = TRUE)

  # Hierarchical clustering on ICA components
  hc.ICA <- stats::hclust(dist(dataQuant.ICA$S), method = "ward.D")

  # Apply dynamic tree cutting to identify modules
  dynamicMods <- cutreeDynamic(dendro = hc.ICA, minClusterSize = minCSize,
                               method = "tree")

  # Convert clustering results to a data frame
  modules <- as.data.frame(dynamicMods)
  rownames(modules) <- rownames(dataQuant)

  # Split features into modules
  modules <- split(rownames(dataQuant), as.factor(modules[, 1]), drop = TRUE)

  modules[["0"]] <- NULL
  return(modules)
}
