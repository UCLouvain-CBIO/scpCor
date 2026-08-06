#' @title Self-Organizing Maps-Based Clustering
#'
#' @description
#' Performs feature clustering (e.g., genes or proteins) using Self-Organizing
#' Maps (SOM). Features are mapped onto a two-dimensional hexagonal grid using
#' unsupervised learning, grouping features into modules.
#'
#' @details
#' The function maps input features to nodes on a hexagonal SOM grid initialized
#' via \code{\link[kohonen]{somgrid}} and fitted via \code{\link[kohonen]{supersom}}.
#' Features assigned to each grid node are grouped into modules. Grid units
#' containing fewer features than \code{minCSize} are filtered out.
#'
#' @param dataQuant A numeric matrix or data frame of quantitative data with
#' features in rows and samples in columns.
#' @param minCSize An integer indicating the minimum module size (number of
#' features per cluster). Grid units with fewer features than `minCSize` are
#' discarded. Default is 5.
#' @param grid_size An integer or a 2-element numeric vector specifying the
#' dimensions ($x \times y$) of the SOM grid. If a single integer is provided, a
#' square grid (`grid_size` $\times$ `grid_size`) is constructed. Default is 5.
#'
#' @return A named list where each element represents a SOM node/module ID and
#' contains a vector of feature names assigned to it.
#'
#' @examples
#' # Create a sample quantitative matrix (100 features x 20 samples)
#' set.seed(123)
#' dataQuant <- matrix(runif(100 * 20), nrow = 100, ncol = 20)
#' rownames(dataQuant) <- paste0("Gene_", 1:100)
#'
#' # Apply SOM clustering with a 4x4 grid
#' som_modules <- som(dataQuant, minCSize = 3, grid_size = 4)
#'
#' @importFrom kohonen supersom somgrid
#' @export

som <- function(dataQuant, minCSize = 5, grid_size = 5) {
  dataQuant <- as.matrix(dataQuant)

  # Perform SOM using the supersom function
  resultsom <- supersom(dataQuant, somgrid(grid_size, grid_size, "hexagonal"))

  # Create a dataframe for the SOM results
  som_module <- data.frame(feature = rownames(resultsom$data[[1]]),
                           module = resultsom$unit.classif)

  ## Drop small modules below minCSize
  keep <- names(table(som_module$module)[table(som_module$module) >= minCSize])
  som_module <- som_module[som_module$module %in% as.numeric(keep), ]

  # Split features into modules
  modules <- split(som_module$feature, as.factor(som_module$module), drop = TRUE)

  return(modules)
}
