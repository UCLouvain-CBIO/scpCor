# Evaluation of Protein Module Detection in Single Cell Proteomics

![Abstract Figure](figures/abstract_figure.jpeg)

Abstract Figure

## Overview

The repository contains scripts to reproduce the results of the
[article](https://UCLouvain-CBIO.github.io/scpCor/link-to-be-added).

> Protein Module Detection Analysis in Single-Cell Proteomics (2026),
> Enes Sefa Ayar and Laurent Gatto

It is structured as an R package to maintain clear documentation for the
analysis. Every script starts with
[`roxygen2::roxygenise()`](https://roxygen2.r-lib.org/reference/roxygenize.html)
followed by [`library(scpCor)`](https://rdrr.io/r/base/library.html), so
that the package functions (defined in `R/`) are loaded before running
scripts.

## Reproducing the Full Analysis

### Required Packages

These are all packages that are needed for the package, including those
to reproduce the accompanying scripts detailed below:

``` r

if (!require("BiocManager"))
    install.packages("BiocManager")

pkgs <- c("NCutYX", "SNFtool", "WGCNA", "dynamicTreeCut", "enrichit", "fastICA",
          "flashClust", "kohonen", "magrittr", "qvalue", "enrichit", "cluster",
          "methods", "BiocParallel", "DOSE", "DelayedArray", "FlowSOM", "GO.db",
          "Hmisc", "QFeatures", "scp", "scpdata", "RColorBrewer", "RSpectra",
          "SingleCellExperiment", "scater", "affy", "clValid", "clusterSim",
          "data.table", "fullRankMatrix", "ggplot2", "ggpubr", "ica", "igraph",
          "impute", "mclust", "omicsGMF", "sgdGMF", "org.Hs.eg.db", "org.Mm.eg.db",
          "patchwork", "pcaMethods", "purrr", "reshape2", "roxygen2", "rsvg",
          "scales", "tidyverse", "tibble")
BiocManager::install(pkgs)
```

### Data archive

The `data/` folder is provided separately as a [Zenodo
archive](https://zenodo.org/records/25014154).

> Ayar, E. S., & Gatto, L. (2026). Protein Module Detection Analysis in
> Single-Cell Proteomics. Zenodo.
> <https://doi.org/10.5281/zenodo.25014154>

All data listed below are already pre-computed.

### Data Pre-processing

- scplainer pre-processing scripts are in
  [scripts/make-data/scplainer/](https://github.com/UCLouvain-CBIO/scpCor/tree/main/scripts/make-data/scplainer)
- omicsGMF pre-processing scripts are in
  [https://github.com/UCLouvain-CBIO/scpCor/tree/main/scripts/make-data/omicsGMF](https://UCLouvain-CBIO.github.io/scpCor/scripts/make-data/omicsGMF/)
- To combine all pre-processing strategies and calculate correlation
  matrices, run indivudial scripts
  [scripts/make-data/prepare\_.R](https://github.com/UCLouvain-CBIO/scpCor/tree/main/scripts/make-data).

Output files for the `prepare_<data_name>.R` scripts are in the
`data/input/` folder (see the ‘Data archive’ section above). These
objects contain list of differently pre-processed data together with
calculated correlation matrices.

### Detect Protein Modules

[scripts/detectModules.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/detectModules.R)
loops through each dataset (cell type/treatment), pre-processing
strategy, module detection method, and parameter. It generates module
sets together with enrichment of modules across KEGG Pathways and GO
Annotations. All module sets and enrichment results are stored in
`data/modules/` as lists (see the ‘Data archive’ section above).

### Generate Random Module Sets

[scripts/generateRandom.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/generateRandom.R)
generates 200 matching random module sets for each module set in the
previous step. Here “matching”” refers to comparable number of
annotation per protein in random modules. For example, a module with
proteins that having high number of annotations, have a matching random
module with proteins that having high number of annotations. Random
modules are stored in `data/modules/random_<annotation_database_name>/`,
numbers at the end indicate maximum term/pathway size to filter out
broad terms.

### Calculate Jaccard Index for Module Set Inconsistency

[scripts/calculateConsistency.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/calculateConsistency.R)
quantifies how similar detected module sets are when (a) the
pre-processing strategy, (b) the module detection method, or (c) the
parameters are changed. Results are stored in
`data/consistency_kegg.rds` (see the ‘Data archive’ section above).

### Calculate Biological Coherence (BHI) of Module Sets

[scripts/calculateBHI.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/calculateBHI.R)
calculates BHI for each module set and also for matching random module
sets. Then, raw BHI values, z-score and related statistics are stored as
a dataframe in `data/benchmark/<annotation_database_name>.rds` (see the
‘Data archive’ section above).

### Rank Module Sets by BHI and Z-score

[scripts/rankModules.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/rankModules.R)
filter and rank module sets by BHI and z-score. Results stored in
`data/all_benchmark.rds` (see the ‘Data archive’ section above).

### Reproduce Figures

To plot:

- [scripts/make-plot/plotConsistency.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotConsistency.R)
  Figure 2 and supplementary figure 2.
- [scripts/make-plot/plotBenchmark.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotBenchmark.R)
  Figure 3 and supplementary figures 3.1-3.28
- [scripts/make-plot/plotTopMod.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotTopMod.R)
  Figure 4.
- [scripts/make-plot/plotGOversions.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotGOversions.R)
  Figure 5.
- [scripts/make-plot/plotMissing.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotMissing.R)
  Figure 6.
- [scripts/make-plot/plotPCA.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotPCA.R)
  supplementary figures 1.1-1.7
- [scripts/make-plot/plotTopModEnrich.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotTopModEnrich.R)
  supplementary figures 4.1-4.56
- [scripts/make-plot/plotBatchEffects.R](https://github.com/UCLouvain-CBIO/scpCor/blob/main/scripts/make-plot/plotBatchEffects.R)
  supplementary figures 5.1-5.3
