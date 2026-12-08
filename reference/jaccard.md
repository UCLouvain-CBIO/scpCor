# Compute the Jaccard Index

Calculates the Jaccard Index (similarity coefficient) between two
vectors, defined as the size of the intersection divided by the size of
the union: \$\$JI(A, B) = \|A \cap B\| / \|A \cup B\|\$\$

## Usage

``` r
jaccard(a, b)
```

## Arguments

- a:

  A vector representing the first set of elements.

- b:

  A vector representing the second set of elements.

## Value

A numeric value between 0 and 1 representing the Jaccard similarity
between `a` and `b`. Returns 0 if the sets are disjoint.

## Examples

``` r
#' jaccard(c("A", "B", "C"), c("B", "C", "D"))  # returns 0.5
jaccard(1:5, 4:8)                            # returns 0.2857143
#> [1] 0.25
```
