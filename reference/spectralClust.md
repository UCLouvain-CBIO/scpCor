# Spectral Clustering for Protein Module Detection

Performs spectral clustering on features (e.g., genes or proteins) using
an affinity matrix.

## Usage

``` r
spectralClust(dataQuant, n_clust = 5, type = 3, minCSize = 5)
```

## Arguments

- dataQuant:

  A numeric matrix or data frame of quantitative data with features in
  rows and samples in columns.

- n_clust:

  An integer specifying the target number of clusters. Default is 5.

- type:

  An integer indicating the spectral clustering formulation variant
  (passed to
  [`spectralClustering`](https://rdrr.io/pkg/SNFtool/man/spectralClustering.html))

- minCSize:

  An integer specifying the minimum module size (number of features per
  cluster). Modules with fewer features than `minCSize` are filtered
  out. Default is 5.

## Value

A named list where each element represents a cluster module containing a
vector of feature names assigned to it.

## Details

The function first constructs a pairwise distance matrix using
[`dist2`](https://rdrr.io/pkg/SNFtool/man/dist2.html) and converts it
into an affinity (similarity) matrix via
[`affinityMatrix`](https://rdrr.io/pkg/SNFtool/man/affinityMatrix.html).
Spectral clustering is then performed using
[`spectralClustering`](https://rdrr.io/pkg/SNFtool/man/spectralClustering.html).
Clusters containing fewer features than `minCSize` are removed, and
remaining modules are sequentially re-indexed.

## Examples

``` r
# Create a sample quantitative matrix (50 features x 20 samples)
set.seed(123)
dataQuant <- matrix(runif(50 * 20), nrow = 50, ncol = 20)
rownames(dataQuant) <- paste0("Gene_", 1:50)

# Perform spectral clustering into 4 modules with minimum size of 5
spectral_modules <- spectralClust(dataQuant, n_clust = 4, type = 3, minCSize = 5)
```
