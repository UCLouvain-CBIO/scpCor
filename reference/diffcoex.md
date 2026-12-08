# Differential Co-Expression Analysis (DiffCoEx)

Identifies modules of differentially co-expressed features (e.g., genes
or proteins) between two experimental conditions by comparing their
correlation structure.

## Usage

``` r
diffcoex(corData1, corData2, sft_thr = NA_integer_, minCSize = 5)
```

## Arguments

- corData1:

  Numeric matrix (N-by-N) containing correlation coefficients for
  condition 1.

- corData2:

  Numeric matrix (N-by-N) containing correlation coefficients for
  condition 2.

- sft_thr:

  Soft threshold power used in adjacency calculations. Automatically
  determined if not provided.

- minCSize:

  Minimum number of features in each cluster. Default is 5.

## Value

A list of clusters, where each cluster contains feature names.

## Details

The function first identifies shared features between correlation
matrices. If `sft_thr` is not provided, it estimates an appropriate
soft-thresholding power using
[`pickSoftThreshold`](https://rdrr.io/pkg/WGCNA/man/pickSoftThreshold.html).

Adjacency matrices are constructed using signed squared correlations.
Differential network dissimilarity is evaluated using Topologically
Overlapping Matrix (TOM) distances, followed by average linkage
hierarchical clustering via
[`flashClust`](https://rdrr.io/pkg/flashClust/man/flashClust.html) and
dynamic module detection via
[`cutreeDynamic`](https://rdrr.io/pkg/dynamicTreeCut/man/cutreeDynamic.html).

## References

Tesson BM, Breitling R, Jansen RC. DiffCoEx: a simple and sensitive
method to find differentially coexpressed gene modules. *BMC
Bioinformatics*. 2010 Oct 6;11:497. doi: 10.1186/1471-2105-11-497.

## Examples

``` r
# Create a 10x20 (features by samples) random matrix with NAs
set.seed(123)
dataQuant <- matrix(runif(10 * 20), nrow = 10, ncol = 20)

# Insert NA into random positions
dataQuant[sample(length(dataQuant), round(length(dataQuant) * 0.2))] <- NA

# Calculate correlation matrix
r_cor <- cor(t(dataQuant), use = "pairwise.complete.obs")

diffcoex(r_cor)
#> NULL
```
