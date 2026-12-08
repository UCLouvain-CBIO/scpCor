# GO Enrichment Analysis Wrapper for Protein Modules

A wrapper around
[`enrichGOlight()`](https://UCLouvain-CBIO.github.io/scpCor/reference/enrichGOlight.md)
that performs GO enrichment analysis on a given gene module and returns
only the IDs of significantly enriched GO terms.

## Usage

``` r
enrichParallel(module, DATA, universe, pvalueCutoff = 0.01)
```

## Arguments

- module:

  A character vector of gene identifiers representing a module or gene
  cluster to test for enrichment.

- DATA:

  A list-like object containing GO annotation mappings (e.g.
  `EXTID2PATHID`, `PATHID2EXTID`, and `PATHID2NAME`).

- universe:

  Optional character vector of background proteins to use for
  enrichment. If missing, defaults to all genes in `GO_DATA`.

- pvalueCutoff:

  Numeric; significance threshold for enrichment p-values. Default is
  `0.01`.

## Value

A character vector of GO term IDs that are significantly enriched (i.e.
those passing the `pvalueCutoff` threshold).

## Details

This helper function calls
[`enrichGOlight()`](https://UCLouvain-CBIO.github.io/scpCor/reference/enrichGOlight.md)
internally using the preloaded `GO_DATA` and `universe` objects
available in the package environment. It is intended as a convenience
function for quick screening of enriched GO terms associated with a
given gene module.

## Examples

``` r
if (FALSE) { # \dontrun{
# Example usage:
module_genes <- c("GeneA", "GeneB", "GeneC")
enriched_terms <- enrich_combined(module_genes)
print(enriched_terms)
} # }
```
