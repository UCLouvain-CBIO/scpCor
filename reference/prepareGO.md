# Subset a GO Data Object for Enrichment Analysis

Loads a Gene Ontology (GO) data object from an `.rds` file and filters
it to include only terms and proteins present in the specified protein
universe. This function is typically used before running
[`enrichGOlight()`](https://UCLouvain-CBIO.github.io/scpCor/reference/enrichGOlight.md)
or similar enrichment functions.

## Usage

``` r
prepareGO(path_to_GO, universe)
```

## Arguments

- path_to_GO:

  Character string specifying the path to an `.rds` file containing an
  GO data object (e.g. generated from `clusterProfiler`).

- universe:

  Character string or vector defining the protein universe. If a single
  string is provided, it should contain protein IDs. These proteins will
  be used to subset the GO mappings.

## Value

A filtered `DATA` object (list) containing updated mappings for:

- `EXTID2PATHID`

- `PATHID2EXTID`

- `PATHID2NAME`

- `GO2ONT`

## Details

The input GO object should contain the following components:

- `EXTID2PATHID` - mapping from gene IDs to GO term IDs.

- `PATHID2EXTID` - inverse mapping from GO terms to associated proteins.

- `PATHID2NAME` - mapping from GO term IDs to term names.

- `GO2ONT` - mapping of GO term IDs to ontology categories (`"BP"`,
  `"MF"`, `"CC"`).

The function subsets these mappings based on the provided universe,
ensuring that only present terms and proteins are retained. It returns a
modified `DATA` object suitable for use in enrichment analysis.
