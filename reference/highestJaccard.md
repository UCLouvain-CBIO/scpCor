# Compute the Highest Jaccard Similarity Between Two Module Sets

Calculates the pairwise Jaccard Index (JI) between all modules in two
lists and returns the highest similarities for each module in the
smaller list. The Jaccard Index measures the overlap between two sets.

## Usage

``` r
highestJaccard(modules1, modules2)
```

## Arguments

- modules1:

  A list of vectors, where each vector contains elements (e.g. protein
  IDs) belonging to a module or cluster from the first set.

- modules2:

  A list of vectors representing modules from the second set.

## Value

A numeric vector of Jaccard Index values representing the highest
pairwise similarities between modules in `modules1` and `modules2`. The
length of the output equals the number of modules in the smaller list.

## Details

For every combination of modules between `modules1` and `modules2`, the
function computes the Jaccard Index. It then ranks all pairs by
decreasing similarity and selects the highest JI values for each module
in the smaller of the two sets.

If either input list is empty, the function returns `NA`.

## Examples

``` r
# Example module lists
modules1 <- list(c("A", "B", "C"), c("D", "E"))
modules2 <- list(c("A", "C", "F"), c("D", "G", "H"))

highestJaccard(modules1, modules2)
#> [1] 0.50 0.25
```
