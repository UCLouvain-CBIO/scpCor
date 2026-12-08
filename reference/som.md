# Self-Organizing Maps-Based Clustering

Performs feature clustering (e.g., genes or proteins) using
Self-Organizing Maps (SOM). Features are mapped onto a two-dimensional
hexagonal grid using unsupervised learning, grouping features into
modules.

## Usage

``` r
som(dataQuant, minCSize = 5, grid_size = 5)
```

## Arguments

- dataQuant:

  A numeric matrix or data frame of quantitative data with features in
  rows and samples in columns.

- minCSize:

  An integer indicating the minimum module size (number of features per
  cluster). Grid units with fewer features than `minCSize` are
  discarded. Default is 5.

- grid_size:

  An integer or a 2-element numeric vector specifying the dimensions of
  the SOM grid. If a single integer is provided, a square grid
  (`grid_size` x `grid_size`) is constructed. Default is 5.

## Value

A named list where each element represents a SOM node/module ID and
contains a vector of feature names assigned to it.

## Details

The function maps input features to nodes on a hexagonal SOM grid
initialized via
[`somgrid`](https://rdrr.io/pkg/kohonen/man/unit.distances.html) and
fitted via [`supersom`](https://rdrr.io/pkg/kohonen/man/supersom.html).
Features assigned to each grid node are grouped into modules. Grid units
containing fewer features than `minCSize` are filtered out.

## Examples

``` r
# Create a sample quantitative matrix (100 features x 20 samples)
set.seed(123)
dataQuant <- matrix(runif(100 * 20), nrow = 100, ncol = 20)
rownames(dataQuant) <- paste0("Gene_", 1:100)

# Apply SOM clustering with a 4x4 grid
som_modules <- som(dataQuant, minCSize = 3, grid_size = 4)
```
