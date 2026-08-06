#' @title Compute a Complete Correlation Matrix with Iterative Missing Data Removal
#'
#' @description
#' Calculates a pairwise correlation matrix for a quantitative dataset,
#' optionally removing rows (e.g. genes or proteins) that contain the most
#' missing values until a complete matrix (without `NA`s) can be obtained.
#'
#' @param dataQuant A numeric matrix or data frame of quantitative data, where
#' rows typically represent features (e.g. genes, proteins) and columns
#' represent samples or conditions.
#' @param method Character string specifying the correlation method to use. One
#' of `"pearson"` (default), `"spearman"`, or `"kendall"`.
#' @param pNA Numeric value between 0 and 1 defining the maximum allowed
#' proportion of missing values per row. Rows with a higher fraction of `NA`s
#' are removed before computing correlations.
#'
#' @details
#' The function computes the correlation matrix using
#' \code{cor(t(dataQuant), method = method, use = "pairwise.complete.obs")}.
#' If missing values result in an incomplete correlation matrix (i.e. containing
#' `NA`s), rows with the highest proportion of missing data are iteratively
#' removed until a complete matrix is obtained or no further improvement is
#' possible.
#'
#' If the data contain zeros instead of `NA`s to represent missing values,
#' these are internally converted to `NA` before filtering.
#'
#' Progress messages are printed when iterative removal is performed.
#'
#' @return
#' A numeric correlation matrix without missing values if successful;
#' otherwise, `NULL` if a complete matrix cannot be obtained.
#'
#' @examples
#' \dontrun{
#' # Example data
#' set.seed(123)
#' mat <- matrix(rnorm(100), nrow = 10)
#' mat[sample(length(mat), 5)] <- NA  # introduce some missing values
#'
#' cor_matrix <- compCor(mat, method = "pearson", pNA = 0.8)
#' }
#'
#' @export
#'

compCor <- function(dataQuant, method = "pearson", pNA = 0.8) {
  cor_mat <- cor(t(dataQuant), method = method, use = "pairwise.complete.obs")
  if (any(is.na(cor_mat))){
    if (!any(is.na(dataQuant))) {
      dataQuant[dataQuant == 0] <- NA
    }
    to_keep <- rowSums(is.na(dataQuant))/ncol(dataQuant) < pNA
    dataQuant <- dataQuant[to_keep, ]
    for (i in seq(1, nrow(dataQuant) - 2)) {
      cor_mat <- cor(t(dataQuant), method = method, use = "pairwise.complete.obs")
      if (!any(is.na(cor_mat))){
        message(paste("pNA =", max(rowSums(is.na(dataQuant))/ncol(dataQuant)), "\n"))
        return (cor_mat)
      }
      to_remove <- which.max(rowSums(is.na(dataQuant))/ncol(dataQuant))
      dataQuant <- dataQuant[-to_remove, ]
    }
  } else {
    message("No iterative removal")
    return (cor_mat)
  }
  return (NULL)
}
