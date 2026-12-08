# Weighted Gene Co-Expression Network Analysis (WGCNA)

Performs module detection using Weighted Gene Co-expression Network
Analysis (WGCNA) for a given correlation matrix.

## Usage

``` r
wgcna(cor_mat, sft_thr = NA_integer_, type = "unsigned", minCSize = 5)
```

## Arguments

- cor_mat:

  A symmetric numeric matrix (N x N) containing pairwise correlation
  coefficients.

- sft_thr:

  An integer specifying the soft-thresholding power. If `NA_integer_`
  (default), the power is automatically estimated using
  [`pickSoftThreshold`](https://rdrr.io/pkg/WGCNA/man/pickSoftThreshold.html).

- type:

  A character string specifying the network type: `"unsigned"`
  (default), `"signed"`, or `"signed hybrid"`.

- minCSize:

  An integer indicating the minimum module size (number of features per
  cluster). Default is 5.

## Value

A named list where each element represents a module ID and contains a
vector of feature identifiers assigned to that cluster. Unassigned
features (module 0) are excluded.

## Details

The pipeline follows standard WGCNA module detection steps.

## References

Langfelder P, Horvath S. WGCNA: an R package for weighted correlation
network analysis. *BMC Bioinformatics*. 2008;9:559. doi:
10.1186/1471-2105-9-559.

## Examples

``` r
# Create sample correlation matrix for 20 features
set.seed(123)
features <- paste0("Gene_", 1:20)
expr_data <- matrix(rnorm(20 * 30), nrow = 20, ncol = 30, dimnames = list(features, NULL))
r_cor <- cor(t(expr_data))

# Run WGCNA module detection
modules <- wgcna(r_cor, sft_thr = 6, minCSize = 3)
#> ..connectivity..
#> ..matrix multiplication (system BLAS)..
#> ..normalization..
#> ..done.
#>  ..cutHeight not given, setting it to 0.999  ===>  99% of the (truncated) height range in dendro.
#>  ..done.
```
