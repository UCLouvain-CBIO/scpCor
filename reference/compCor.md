# Compute a Complete Correlation Matrix with Iterative Missing Data Removal

Calculates a pairwise correlation matrix for a quantitative dataset,
optionally removing rows (e.g. genes or proteins) that contain the most
missing values until a complete matrix (without `NA`s) can be obtained.

## Usage

``` r
compCor(dataQuant, method = "pearson", pNA = 0.8)
```

## Arguments

- dataQuant:

  A numeric matrix or data frame of quantitative data, where rows
  typically represent features (e.g. genes, proteins) and columns
  represent samples or conditions.

- method:

  Character string specifying the correlation method to use. One of
  `"pearson"` (default), `"spearman"`, or `"kendall"`.

- pNA:

  Numeric value between 0 and 1 defining the maximum allowed proportion
  of missing values per row. Rows with a higher fraction of `NA`s are
  removed before computing correlations.

## Value

A numeric correlation matrix without missing values if successful;
otherwise, `NULL` if a complete matrix cannot be obtained.

## Details

The function computes the correlation matrix using
`cor(t(dataQuant), method = method, use = "pairwise.complete.obs")`. If
missing values result in an incomplete correlation matrix (i.e.
containing `NA`s), rows with the highest proportion of missing data are
iteratively removed until a complete matrix is obtained or no further
improvement is possible.

If the data contain zeros instead of `NA`s to represent missing values,
these are internally converted to `NA` before filtering.

Progress messages are printed when iterative removal is performed.

## Examples

``` r
# Example data
set.seed(123)
mat <- matrix(rnorm(100), nrow = 10)
mat[sample(length(mat), 5)] <- NA  # introduce some missing values

cor_matrix <- compCor(mat, method = "pearson", pNA = 0.8)
#> No iterative removal
```
