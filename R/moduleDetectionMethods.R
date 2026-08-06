#' @title Retrieve Available Module Detection Methods
#'
#' @description
#' Returns a structured list of available module detection methods and their
#' associated parameters. Each entry defines an approach used for detecting
#' protein modules.
#'
#' @details
#' This function provides supported module detection algorithms within the
#' package.
#'
#' @return
#' A named list where each element corresponds to a module detection method.
#' Each element is itself a list with components:
#' \describe{
#'   \item{`func`}{A function object implementing the method.}
#'   \item{`params`}{List of default parameters for tuning.}
#'   \item{`input_type`}{Character string describing the expected input data
#'   type.}
#'   \item{\code{tolerate_NA}}{A logical value indicating whether the method
#'   handles missing values (\code{NA}).}
#' }
#'
#' @export
#'

moduleDetectionMethods <- function() {
  min_cluster_sizes <- seq(5, 50, 5)
  clustering_methods <- list(
    hierarchical = list(
      func = hierarchical,
      params = list(minCSize = min_cluster_sizes),
      input_type = "correlation",
      tolerate_NA = FALSE
    ),
    slavov = list(
      func = slavov,
      params = list(method = c("pearson", "spearman"),
                    minCSize = min_cluster_sizes),
      input_type = "difexpression",
      tolerate_NA = TRUE
    ),
    wgcna = list(
      func = wgcna,
      params = list(minCSize = min_cluster_sizes,
                    type = c("unsigned", "signed")),
      input_type = "correlation",
      tolerate_NA = TRUE
    ),
    diffcoex = list(
      func = diffcoex,
      params = list(minCSize = min_cluster_sizes),
      input_type = "diffcoex",
      tolerate_NA = TRUE
    ),
    som = list(
      func = som,
      params = list(minCSize = min_cluster_sizes,
                    grid_size = seq(6, 8)),
      input_type = "expression",
      tolerate_NA = FALSE
    ),
    ICAclust = list(
      func = ICAclust,
      params = list(minCSize = min_cluster_sizes,
                    var_thr = seq(0.5, 0.8, 0.1)),
      input_type = "expression",
      tolerate_NA = FALSE
    ),
    agglomerative = list(
      func = agglomerative,
      params = list(minCSize = min_cluster_sizes),
      input_type = "correlation",
      tolerate_NA = FALSE
    ),
    spectralClust = list(
      func = spectralClust,
      params = list(minCSize = min_cluster_sizes,
                    n_clust = min_cluster_sizes),
      input_type = "expression",
      tolerate_NA = FALSE
    ),
    PWNCut = list(
      func = PWNCut,
      params = list(n_clust = min_cluster_sizes,
                    thr = seq(0.35, 0.5, 0.05)),
      input_type = "expression",
      tolerate_NA = FALSE
    )
  )
  return(clustering_methods)
}

