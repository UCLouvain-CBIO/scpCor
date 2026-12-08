#' @title Compute the Jaccard Index
#'
#' @description
#' Calculates the Jaccard Index (similarity coefficient) between two vectors,
#' defined as the size of the intersection divided by the size of the union:
#' \deqn{JI(A, B) = |A \cap B| / |A \cup B|}
#'
#' @param a A vector representing the first set of elements.
#' @param b A vector representing the second set of elements.
#'
#' @return
#' A numeric value between 0 and 1 representing the Jaccard similarity
#' between `a` and `b`. Returns 0 if the sets are disjoint.
#'
#' @examples
#' \dontrun{
#' jaccard(c("A", "B", "C"), c("B", "C", "D"))  # returns 0.5
#' jaccard(1:5, 4:8)                            # returns 0.2857143
#' }
#'
#' @export
#'

jaccard <- function(a, b) {
  union <- length(a) + length(b) - length(intersect(a, b))
  return ((length(intersect(a, b)))/union)
}
