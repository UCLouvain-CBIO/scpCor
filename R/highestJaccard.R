#' @title Compute the Highest Jaccard Similarity Between Two Module Sets
#'
#' @description
#' Calculates the pairwise Jaccard Index (JI) between all modules in two lists
#' and returns the highest similarities for each module in the smaller list.
#' The Jaccard Index measures the overlap between two sets.
#'
#' @param modules1 A list of vectors, where each vector contains elements
#' (e.g. protein IDs) belonging to a module or cluster from the first set.
#' @param modules2 A list of vectors representing modules from the second set.
#'
#' @details
#' For every combination of modules between `modules1` and `modules2`,
#' the function computes the Jaccard Index. It then ranks all pairs by
#' decreasing similarity and selects the highest JI values for each module in
#' the smaller of the two sets.
#'
#' If either input list is empty, the function returns `NA`.
#'
#' @return
#' A numeric vector of Jaccard Index values representing the highest
#' pairwise similarities between modules in `modules1` and `modules2`.
#' The length of the output equals the number of modules in the smaller list.
#'
#' @examples
#' \dontrun{
#' # Example module lists
#' modules1 <- list(c("A", "B", "C"), c("D", "E"))
#' modules2 <- list(c("A", "C", "F"), c("D", "G", "H"))
#'
#' highestJaccard(modules1, modules2)
#' }
#'
#' @export
#'

highestJaccard <- function(modules1, modules2) {
  if (length(modules1) == 0 | length(modules2) == 0) return (NA)

  num_rows <- length(modules1)*length(modules2)
  df_match <- data.frame(
    modules1 = numeric(num_rows),
    modules2 = numeric(num_rows),
    JI = numeric(num_rows))

  k <- 1
  for (i in 1:length(modules1)) {
    c1 <- modules1[[i]]
    for (j in 1:length(modules2)){
      c2 <- modules2[[j]]
      df_match[k, "modules1"] <- i
      df_match[k, "modules2"] <- j
      df_match[k, "JI"] <- jaccard(c1, c2)
      k <- k + 1
    }
  }

  df_match <- df_match[rev(order(df_match$JI)), ]
  rownames(df_match) <- NULL
  df_match <- df_match[!duplicated(df_match$modules1) |
                         !duplicated(df_match$modules2), ]
  return (df_match$JI)
}
