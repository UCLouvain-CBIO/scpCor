# ICAclust: Independent Component Analysis-based Clustering

Performs feature clustering (e.g., genes or proteins) using Independent
Component Analysis (ICA) feature extraction combined with hierarchical
clustering and dynamic tree cutting.

## Usage

``` r
ICAclust(dataQuant, var_thr = 0.5, minCSize = 5)
```

## Arguments

- dataQuant:

  A numeric matrix (features x samples).

- var_thr:

  A numeric threshold (default = 0.5) representing the cumulative
  variance explained to select the number of components for ICA.

- minCSize:

  An integer specifying the minimum number of features.

## Value

A list of modules, where each module is represented as a vector of
feature names.

## Details

This function uses Singular Value Decomposition (SVD) to determine the
number of components for ICA, and performs ICA to extract independent
components. Then, clusters the data using hierarchical clustering and
detect modules of features using cutreeDynamic function by setting
minimum cluster size.

## References

Nascimento M, Silva FFE, Sáfadi T, Nascimento ACC, Ferreira TEM, Barroso
LMA, Ferreira Azevedo C, Guimarães SEF, Serão NVL. Independent Component
Analysis (ICA) based-clustering of temporal RNA-seq data. *PLoS One*.
2017 Jul 17;12(7):e0181195. doi: 10.1371/journal.pone.0181195.

## Examples

``` r
# Create a 10x20 (features x samples) random matrix
set.seed(123)
dataQuant <- matrix(runif(10 * 20), nrow = 10, ncol = 20)
rownames(dataQuant) <- seq_len(nrow(dataQuant))

# Perform clustering using ICAclust
```
