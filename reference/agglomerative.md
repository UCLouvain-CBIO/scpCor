# Agglomerative Hierarchical Clustering

Performs feature clustering (e.g., genes or proteins) on a pairwise
correlation matrix using AGNES (Agglomerative Nesting) followed by
dynamic tree cutting.

## Usage

``` r
agglomerative(corData, minCSize = 5, method = "average")
```

## Arguments

- corData:

  A symmetric numeric matrix (N x N) containing pairwise correlation
  coefficients.

- minCSize:

  An integer specifying the minimum module size (number of features per
  cluster). Default is 5.

- method:

  A character string specifying the agglomeration method passed to
  [`agnes`](https://rdrr.io/pkg/cluster/man/agnes.html) (e.g.,
  `"average"`, `"complete"`, `"single"`, `"ward"`). Default is
  `"average"`.

## Value

A named list where each element represents a module ID and contains a
vector of feature identifiers assigned to that cluster. Unassigned
features (module 0) are excluded.

## Details

Pairwise correlation coefficients are converted into dissimilarity
distances (1 - corData). Agglomerative hierarchical clustering is
computed via [`agnes`](https://rdrr.io/pkg/cluster/man/agnes.html), and
adaptive module boundaries are identified using
[`cutreeDynamic`](https://rdrr.io/pkg/dynamicTreeCut/man/cutreeDynamic.html).

## Examples

``` r
# Create sample quantitative matrix (20 features x 30 samples)
set.seed(123)
features <- paste0("Gene_", 1:20)
dataQuant <- matrix(runif(20 * 30), nrow = 20, ncol = 30, dimnames = list(features, NULL))

# Insert NAs randomly
dataQuant[sample(length(dataQuant), round(length(dataQuant) * 0.1))] <- NA

# Calculate correlation matrix
r_cor <- cor(t(dataQuant), use = "pairwise.complete.obs")

# Perform agglomerative clustering with dynamic tree cut
modules <- agglomerative(r_cor, minCSize = 3, method = "average")
#> Warning: cutreeDynamic: method "hybrid" requires a valid dissimilarity matrix "distM". 
#> Defaulting to method "tree".
```
