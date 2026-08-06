#' @title Differential Correlation Analysis (Slavov Method)
#'
#' @description
#' Performs differential correlation analysis to identify modules of features
#' (e.g., genes or proteins) that exhibit substantial rewiring of their
#' correlation structure between two conditions.
#'
#' @details
#' The function splits `dataQuant` into two groups based on `conds` and computes
#' condition-specific pairwise correlation matrices ($R_1$ and $R_2$).
#' A differential correlation matrix is derived as $\Delta R = |R_1 - R_2|$,
#' which is converted to a dissimilarity metric ($1 - \Delta R$). Features are
#' clustered using average linkage hierarchical clustering
#' (\code{\link[stats]{hclust}}) and dynamic module detection via
#' \code{\link[dynamicTreeCut]{cutreeDynamic}}.
#'
#' @param dataQuant A numeric matrix or data frame of quantitative expression
#' data with features in rows and samples in columns.
#' @param conds A vector or factor of condition labels corresponding to the
#' columns of `dataQuant`. Must contain exactly two unique non-missing levels.
#' @param method A character string specifying the correlation coefficient
#' method:
#' \code{"pearson"} (default), \code{"kendall"}, or \code{"spearman"}.
#' @param minCSize An integer indicating the minimum module size (number of
#' features per cluster). Default is 5.
#'
#' @return A named list where each element represents a module ID and contains a
#' vector of feature identifiers assigned to that cluster. Unassigned features
#' (module 0) are excluded.
#'
#' @references
#' Khan S, Conover R, Asthagiri AR, Slavov N. Dynamics of Single-Cell Protein
#' Covariation during Epithelial-Mesenchymal Transition. *J Proteome Res*. 2025
#' Apr 4;24(4):1519-1527. doi: 10.1021/acs.jproteome.4c00277.
#'
#' @examples
#' # Create sample data matrix (20 features x 20 samples)
#' set.seed(123)
#' features <- paste0("Gene_", 1:20)
#' dataQuant <- matrix(rnorm(20 * 20), nrow = 20, ncol = 20, dimnames = list(features, NULL))
#'
#' # Define two conditions (10 samples each)
#' conds <- c(rep("Control", 10), rep("Treated", 10))
#'
#' # Run differential correlation module analysis
#' modules <- slavov(dataQuant, conds, method = "pearson", minCSize = 3)
#'
#' @importFrom dynamicTreeCut cutreeDynamic
#' @importFrom stats cor hclust as.dist
#' @export

slavov <- function(dataQuant, conds, method = "pearson", minCSize = 5) {
  u_conds <- unique(conds) ## Must be two
  if (length(u_conds) != 2) {
    stop("conds must contain exactly two unique conditions.")
  }

  # Filter features observed in less than 30 cells.
  ind1 <- rowSums(!is.na(dataQuant)) >= 30

  # Filter features observed in less than 4 cells per condition.
  ind2 <- rep(TRUE, nrow(dataQuant))
  for (c in unique(conds)) {
    ind2 <- (rowSums(!is.na(dataQuant[, conds == c])) >= 4) & ind2
  }

  ind3 <- ind1 & ind2
  dataQuant <- dataQuant[ind3, ]

  ## Calculate correlations
  r1 <- cor(t(dataQuant[, conds == u_conds[1]]),
            method = method,
            use = "pairwise.complete.obs")
  r2 <- cor(t(dataQuant[, conds == u_conds[2]]),
            method = method,
            use = "pairwise.complete.obs")
  Rd <- r2 - r1
  keep <- colnames(Rd)[(rowSums(Rd, na.rm = TRUE) != 0)]
  Rd <- Rd[keep, keep]

  # Subset non-missing and take differences
  no_mis <- rowSums(is.na(Rd)) == 0
  Rd <- Rd[no_mis, no_mis]

  # Which features correlations change most
  mean_change <- rowMeans((Rd)^2)
  q <- quantile(mean_change, c(0.5))[[1]]
  most_change <- rownames(Rd)[mean_change > q]

  Rd <- Rd[most_change, most_change]

  # Hierarchical clustering
  tree <- hclust(dist(Rd), method = "average")
  cluster_result <- cutreeDynamic(tree, minClusterSize = minCSize)

  modules <- split(rownames(Rd), cluster_result)
  modules[["0"]] <- NULL # Remove garbage cluster
  return(modules)
}

