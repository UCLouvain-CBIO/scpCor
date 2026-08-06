#' @title Weighted Gene Co-Expression Network Analysis (WGCNA)
#'
#' @description
#' Performs module detection using Weighted Gene Co-expression Network Analysis
#' (WGCNA) for a given correlation matrix.
#'
#' @details
#' The pipeline follows standard WGCNA module detection steps.
#'
#' @param cor_mat A symmetric numeric matrix ($N \times N$) containing pairwise
#' correlation coefficients.
#' @param sft_thr An integer specifying the soft-thresholding power. If
#' `NA_integer_` (default), the power is automatically estimated using
#' \code{\link[WGCNA]{pickSoftThreshold}}.
#' @param type A character string specifying the network type: \code{"unsigned"}
#' (default), \code{"signed"}, or \code{"signed hybrid"}.
#' @param minCSize An integer indicating the minimum module size (number of
#' features per cluster). Default is 5.
#'
#' @return A named list where each element represents a module ID and contains
#' a vector of feature identifiers assigned to that cluster. Unassigned features
#' (module 0) are excluded.
#'
#' @references
#' Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network
#' analysis. *BMC Bioinformatics*. 2008;9:559. doi: 10.1186/1471-2105-9-559.
#'
#' @examples
#' # Create sample correlation matrix for 20 features
#' set.seed(123)
#' features <- paste0("Gene_", 1:20)
#' expr_data <- matrix(rnorm(20 * 30), nrow = 20, ncol = 30, dimnames = list(features, NULL))
#' r_cor <- cor(t(expr_data))
#'
#' # Run WGCNA module detection
#' modules <- wgcna(r_cor, sft_thr = 6, minCSize = 3)
#'
#' @importFrom WGCNA pickSoftThreshold adjacency TOMsimilarity
#' @importFrom dynamicTreeCut cutreeDynamic
#' @importFrom stats hclust as.dist
#' @export

wgcna <- function(cor_mat, sft_thr = NA_integer_, type = "unsigned",
                  minCSize = 5) {

  if (is.na(sft_thr)) {
    # Evaluate possible soft-threshold powers
    powers <- c(1:20)
    sft <- pickSoftThreshold(cor_mat, powerVector = powers)
    sft_thr <- sft$powerEstimate
  }

  adjacency <- adjacency(cor_mat, power = sft_thr, type = type)
  TOM <- TOMsimilarity(adjacency, TOMType = type) # TOM calculation
  dissTOM <- 1 - TOM

  geneTree <- hclust(as.dist(dissTOM), method = "average")
  dynamicMods <- cutreeDynamic(geneTree,
                               distM = dissTOM,
                               minClusterSize = minCSize)

  modules <- as.data.frame(dynamicMods)
  rownames(modules) <- rownames(cor_mat)
  modules <- split(rownames(modules), as.factor(modules[, 1]), drop = TRUE)
  modules[["0"]] <- NULL # Remove garbage cluster
  return (modules)
}
