# GO Enrichment Analysis Using Pre-processed GO_DATA Objects

Performs Gene Ontology (GO) enrichment analysis on a given set of genes
using a pre-processed `GO_DATA` object. This is a faster version of
`clusterProfiler::enrichGO()` that supports pre-loaded annotation data.

## Usage

``` r
enrichGOlight(
  gene,
  GO_DATA,
  ont = "ALL",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  universe,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500,
  readable = FALSE,
  pool = FALSE
)
```

## Arguments

- gene:

  A character vector of gene identifiers to test for enrichment.

- GO_DATA:

  A list-like object containing GO annotation mappings (e.g.
  `EXTID2PATHID`, `PATHID2EXTID`, and `PATHID2NAME`).

- ont:

  Character string specifying ontology type. One of `"BP"`, `"MF"`,
  `"CC"`, or `"ALL"`. Default is `"ALL"`.

- pvalueCutoff:

  Numeric value specifying the significance threshold for p-values.
  Default is `0.05`.

- pAdjustMethod:

  Method for multiple testing correction. Default is `"BH"`. See
  [`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) for available
  options.

- universe:

  Optional character vector of background proteins to use for
  enrichment. If missing, defaults to all genes in `GO_DATA`.

- qvalueCutoff:

  Numeric value for q-value significance threshold. Default is `0.2`.

- minGSSize:

  Minimum size of gene sets to test. Default is `10`.

- maxGSSize:

  Maximum size of gene sets to test. Default is `500`.

- readable:

  Logical; if `TRUE`, convert gene IDs to gene symbols if available.
  Default is `FALSE`.

- pool:

  Logical; if `TRUE`, pool results across ontologies when `ont = "ALL"`.
  Default is `FALSE`.

## Value

An object of class `"enrichResult"` containing:

- `result` — a data frame with enriched GO terms and statistics

- `pvalueCutoff`, `qvalueCutoff`, and other parameters

- `geneSets` — list of GO term → gene associations

Returns `NULL` if no enrichment is found.

## Details

This function is designed for use with pre-processed GO data objects,
which improve performance for repeated enrichment analyses. It performs
enrichment via a hypergeometric test and returns an `enrichResult`
object.

Internally, the function uses helper functions such as
`enricher_internal()` and `get_enriched()` to filter and format results.

## See also

`clusterProfiler::enrichGO()`

## Examples
