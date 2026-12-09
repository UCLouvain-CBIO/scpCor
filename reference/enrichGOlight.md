# GO Enrichment Analysis Using Pre-processed GO_DATA Objects

Performs Gene Ontology (GO) enrichment analysis on a given set of genes
using a pre-processed `GO_DATA` object. This is a faster version of
`clusterProfiler::enrichGO()` that supports pre-loaded annotation data.

## Usage

``` r
enrichGOlight(
  gene,
  GO_DATA,
  universe,
  ont = "ALL",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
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

- universe:

  Optional character vector of background proteins to use for
  enrichment. If missing, defaults to all genes in `GO_DATA`.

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

``` r
set.seed(123)

## Generate a synthetic GO_DATA object
goids <- paste0("GO:00", 1:20)
terms <- paste0("Term", 1:20)
go2name <- terms
names(go2name) <- goids
go2ont <- rep(c("BP", "MF", "CC", "BP"), 10)
names(go2ont) <- goids
prots <- paste0("P", 1:2000)
PATHID2EXTID <- lapply(go2name, function(x) sample(prots, sample(20:50, 1)))
long <- data.frame(go = rep(names(PATHID2EXTID), lengths(PATHID2EXTID)),
                   prots = unlist(PATHID2EXTID, use.names = FALSE))
GO_DATA <- new.env(parent = emptyenv())
GO_DATA$PATHID2EXTID <- PATHID2EXTID
GO_DATA$EXTID2PATHID <- split(long$go, long$prots)
GO_DATA$PATHID2NAME <- go2name
GO_DATA$GO2ONT <- go2ont

## Lets say we detected 1500 proteins out of 2000, let that be background.
universe <- sample(prots, 1500)

## Lets generate a module with first term and random proteins, first term
## should be enriched.
module_prots <- c(GO_DATA$PATHID2EXTID[[1]], sample(universe, 10))

res <- enrichGOlight(module_prots, GO_DATA, universe)
print(res) ## Prints enrichment results, only first term enriched.
#> #
#> # over-representation test
#> #
#> #...@organism     UNKNOWN 
#> #...@ontology     UNKNOWN 
#> #...@gene     chr [1:59] "P463" "P179" "P526" "P195" "P938" "P1842" "P1142" "P1323" ...
#> #...pvalues adjusted by 'BH' with cutoff < 0.05
#> #...1 enriched terms found
#> 'data.frame':    1 obs. of  9 variables:
#>  $ ID         : chr "GO:001"
#>  $ Description: chr "Term1"
#>  $ GeneRatio  : chr "40/52"
#>  $ BgRatio    : chr "40/241"
#>  $ pvalue     : num 2.72e-35
#>  $ p.adjust   : num 1.36e-34
#>  $ qvalue     : num 1.15e-34
#>  $ geneID     : chr "P463/P179/P526/P195/P1842/P1142/P1323/P1253/P1038/P1398/P665/P602/P1627/P1792/P709/P1011/P953/P348/P1017/P1673/"| __truncated__
#>  $ Count      : int 40
#> #...Citation
```
