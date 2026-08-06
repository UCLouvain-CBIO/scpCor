#' @title Penalized Weighted Normalized Cut Clustering
#'
#' @description
#' Performs overlapping feature clustering (e.g., genes or proteins) using
#' Penalized Weighted Normalized Cut (PWNCut). This method allows features to
#' belong to multiple clusters simultaneously based on a membership threshold.
#'
#' @details
#' Features are assigned to a cluster (module) if their estimated membership
#' weight in matrix `W` exceeds the specified threshold `thr`.
#'
#' @param quantData A numeric matrix of data (features x samples).
#' @param n_clust An integer specifying the number of clusters.
#' @param thr A numeric between 0 and 1 to determine memberships.
#'
#' @return A named list where each element corresponds to a module of features.
#'
#' @references
#' Teran Hidalgo SJ, Zhu T, Wu M, Ma S. Overlapping clustering of gene
#' expression data using penalized weighted normalized cut. *Genet Epidemiol*.
#' 2018 Dec;42(8):796-811. doi: 10.1002/gepi.22164.#'
#'
#' @importFrom NCutYX pwncut
#' @export

PWNCut <- function(quantData, n_clust = 5, thr = 0.3){
  modules <- NCutYX::pwncut(t(quantData), n_clust, dist = "correlation")
  W <- modules[[2]]
  prots <- rownames(quantData)
  modules <- apply(W, 2, function(x) {prots[which(x>thr)]})

  return(modules)
}
