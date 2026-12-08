# Differential Correlation Analysis (Slavov Method)

Performs differential correlation analysis to identify modules of
features (e.g., genes or proteins) that exhibit substantial rewiring of
their correlation structure between two conditions.

## Usage

``` r
slavov(dataQuant, conds, method = "pearson", minCSize = 5)
```

## Arguments

- dataQuant:

  A numeric matrix or data frame of quantitative expression data with
  features in rows and samples in columns.

- conds:

  A vector or factor of condition labels corresponding to the columns of
  `dataQuant`. Must contain exactly two unique non-missing levels.

- method:

  A character string specifying the correlation coefficient method:
  `"pearson"` (default), `"kendall"`, or `"spearman"`.

- minCSize:

  An integer indicating the minimum module size (number of features per
  cluster). Default is 5.

## Value

A named list where each element represents a module ID and contains a
vector of feature identifiers assigned to that cluster. Unassigned
features (module 0) are excluded.

## Details

The function splits `dataQuant` into two groups based on `conds` and
computes condition-specific pairwise correlation matrices (\$R_1\$ and
\$R_2\$). A differential correlation matrix is derived as Delta R =
\|R_1 - R_2\|, which is converted to a dissimilarity metric (1 - Delta
R). Features are clustered using average linkage hierarchical clustering
([`hclust`](https://rdrr.io/r/stats/hclust.html)) and dynamic module
detection via
[`cutreeDynamic`](https://rdrr.io/pkg/dynamicTreeCut/man/cutreeDynamic.html).

## References

Khan S, Conover R, Asthagiri AR, Slavov N. Dynamics of Single-Cell
Protein Covariation during Epithelial-Mesenchymal Transition. *J
Proteome Res*. 2025 Apr 4;24(4):1519-1527. doi:
10.1021/acs.jproteome.4c00277.

## Examples

``` r
# Create sample data matrix (20 features x 60 samples)
set.seed(123)
features <- paste0("Gene_", 1:20)
dataQuant <- matrix(rnorm(20 * 60), nrow = 20, ncol = 60, dimnames = list(features, NULL))

# Define two conditions (30 samples each)
conds <- c(rep("Control", 30), rep("Treated", 30))

# Run differential correlation module analysis
modules <- slavov(dataQuant, conds, method = "pearson", minCSize = 3)
#> Warning: cutreeDynamic: method "hybrid" requires a valid dissimilarity matrix "distM". 
#> Defaulting to method "tree".
```
