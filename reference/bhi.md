# Calculate Biological Homogeneity Index (BHI) for Protein Modules

Computes the Biological Homogeneity Index (BHI) for a set of protein
modules given protein-to-pathway (e.g., KEGG) annotations. The BHI
quantifies how biologically coherent each module is, based on shared
functional annotations.

## Usage

``` r
bhi(modules, annotations)
```

## Arguments

- modules:

  A list of character vectors, where each vector contains proteins in a
  module. Each protein can be a semicolon-separated string; the function
  will split them into individual protein IDs.

- annotations:

  A data frame containing protein-to-term mappings, with at least
  columns `from` (e.g. KEGG Pathways) and `to` (e.g. protein ID).

## Value

A numeric value representing the BHI score for the given set of modules.
Values closer to 1 indicate higher biological homogeneity.

## Details

The function constructs a binary annotation matrix (proteins × Pathways)
and maps cluster memberships for each protein. Overlapping modules,
non-annotated or non-clustered proteins are handled.
