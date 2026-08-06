#' @title Differential Co-Expression Analysis (DiffCoEx)
#'
#' @description
#' Identifies modules of differentially co-expressed features (e.g., genes or
#' proteins) between two experimental conditions by comparing their correlation
#' structure.
#'
#' @details
#' The function first identifies shared features between correlation matrices.
#' If `sft_thr` is not provided, it estimates an appropriate soft-thresholding
#' power using \code{\link[WGCNA]{pickSoftThreshold}}.
#'
#' Adjacency matrices are constructed using signed squared correlations.
#' Differential network dissimilarity is evaluated using Topologically
#' Overlapping Matrix (TOM) distances, followed by average linkage hierarchical
#' clustering via \code{\link[flashClust]{flashClust}} and dynamic module
#' detection via \code{\link[dynamicTreeCut]{cutreeDynamic}}.
#'
#' @param corData1 Numeric matrix (N-by-N) containing correlation
#' coefficients for condition 1.
#' @param corData2 Numeric matrix (N-by-N) containing correlation
#' coefficients for condition 2.
#' @param sft_thr Soft threshold power used in adjacency calculations.
#' Automatically determined if not provided.
#' @param minCSize Minimum number of features in each cluster. Default is 5.
#' @param method Clustering method to be used in hierarchical clustering.
#'
#' @return A list of clusters, where each cluster contains feature names.
#'
#' @references
#' Tesson BM, Breitling R, Jansen RC. DiffCoEx: a simple and sensitive method to
#' find differentially coexpressed gene modules. *BMC Bioinformatics*. 2010 Oct
#' 6;11:497. doi: 10.1186/1471-2105-11-497.
#'
#' @examples
#' # Create a 10x20 (features by samples) random matrix with NAs
#' set.seed(123)
#' dataQuant <- matrix(runif(10 * 20), nrow = 10, ncol = 20)
#'
#' # Insert NA into random positions
#' dataQuant[sample(length(dataQuant), round(length(dataQuant) * 0.2))] <- NA
#'
#' # Calculate correlation matrix
#' r_cor <- cor(t(dataQuant), use = "pairwise.complete.obs")
#'
#' diffcoex(r_cor)
#' @importFrom WGCNA pickSoftThreshold TOMdist
#' @importFrom flashClust flashClust
#' @export

diffcoex <- function(corData1, corData2, sft_thr = NA_integer_, minCSize = 5) {

  shared <- intersect(rownames(corData1), rownames(corData2))

  if (length(shared) == 0) {
    return (NULL)
  }
  corData1 <- corData1[shared, shared]
  corData2 <- corData2[shared, shared]

  if (is.na(sft_thr)) {
    # Evaluate possible soft-threshold powers
    powers <- c(1:20)
    sft1 <- pickSoftThreshold(corData1, powerVector = powers)
    sft2 <- pickSoftThreshold(corData2, powerVector = powers)
    if (is.na(sft1$powerEstimate) | is.na(sft2$powerEstimate)) {
      sft_thr <- min(sft1$powerEstimate, sft2$powerEstimate, na.rm = TRUE)
      if (!is.finite(sft_thr)) return (NULL)
    } else {
      if (sft1$powerEstimate == sft2$powerEstimate) {
        sft_thr <- sft1$powerEstimate
      } else {
        sft_thr <- min(sft1$powerEstimate, sft2$powerEstimate)
      }
    }
  }

  AdjMatC1 <- sign(corData1)*(corData1)^2
  AdjMatC2 <- sign(corData2)*(corData2)^2
  diag(AdjMatC1) <- 0
  diag(AdjMatC2) <- 0

  dissTOMC1C2 <- TOMdist((abs(AdjMatC1-AdjMatC2)/2)^(sft_thr/2))
  geneTreeC1C2 <- flashClust::flashClust(as.dist(dissTOMC1C2), method = "average")
  dynamicModsHybridC1C2 <- cutreeDynamic(dendro = geneTreeC1C2,
                                         distM = dissTOMC1C2,
                                         minClusterSize = minCSize)
  clusters <- as.data.frame(dynamicModsHybridC1C2)
  rownames(clusters) <- rownames(corData1)
  clusters <- split(rownames(clusters),
                    as.factor(clusters[, 1]), drop = TRUE)
  clusters[["0"]] <- NULL # Remove garbage cluster
  return (clusters)
}
