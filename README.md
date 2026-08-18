# Correlated Protein Modules in Single Cell Proteomics

## Overview

This repository is organized in package form to keep the analysis code 
documented and reusable across the `scripts/`. Every script starts with
`roxygen2::roxygenise()` followed by `library("scpCor")`, so the functions
in `R/` need to be installed once as a local package before running
anything: Root path should be `~/scpCor` before running.

## Reproducing the full analysis

### Required packages
```r
install.packages("BiocManager")
pkgs <- c("roxygen2", "QFeatures", "scp", "scpdata", "SingleCellExperiment", 
  "ggplot2", "ggpubr", "grid", "rsvg", "scater", "patchwork", "RColorBrewer",
  "tidyverse", "purrr", "reshape2", "tibble", "BiocParallel", "parallel", 
  "sgdGMF", "fullRankMatrix", "omicsGMF", "DelayedArray", "DOSE", "affy", 
  "impute", "dynamicTreeCut", "fastICA", "flashClust", "FlowSOM", "ica", 
  "kohonen", "pcaMethods", "WGCNA"
)
BiocManager::install(pkgs)
```

The pipeline is organized as a sequence of scripts, each inputting the
outputs of the previous step. Intermediate results are saved to `data/`, so 
scripts can be interrupted and re-run without recomputing already-finished work. 

The `data/` folder is provided separately: [data](<DATA_URL>). Extract it at the
repository root before running any step. All datasets listed below are
already provided as precomputed `.rds` files in `data/`, so you can also jump 
directly to any further step.

### Step 1 - Generate batch-corrected data

For each of the 7 datasets, two batch-correction pipelines are run on the
raw data pulled from `scpdata`:

```r
# scplainer batch correction
"data/scplainer/scripts/leduc2022.R"
"data/scplainer/scripts/specht2021.R"
"data/scplainer/scripts/woo2022.R"
"data/scplainer/scripts/derks2022.R"
"data/scplainer/scripts/khan2023.R"
"data/scplainer/scripts/krull2024.R"
"data/scplainer/scripts/schoof2021.R"

# omicsGMF batch correction
"data/omicsGMF/scripts/leduc2022.R"
"data/omicsGMF/scripts/specht2021.R"
"data/omicsGMF/scripts/woo2022.R"
"data/omicsGMF/scripts/derks2022.R"
"data/omicsGMF/scripts/khan2023.R"
"data/omicsGMF/scripts/krull2024.R"
"data/omicsGMF/scripts/schoof2021.R"
```

Each script produces `data/scplainer/<dataset>_corrected.rds` or
`data/omicsGMF/<dataset>_corrected.rds`, batch-corrected protein level data 
as a `SingleCellExperiment` object. 

### Step 2 - Prepare per-dataset input objects

```r
"scripts/prepare_leduc2022.R"
"scripts/prepare_specht2021.R"
"scripts/prepare_woo2022.R"
"scripts/prepare_derks2022.R"
"scripts/prepare_khan2023.R"
"scripts/prepare_krull2024.R"
"scripts/prepare_schoof2021.R"
```

Each `prepare_*.R` script:

1. Loads the raw dataset from `scpdata` and performs minimal QC/processing or 
load not batch corrected peptide data to obtain an uncorrected protein matrix 
(`uncorrected`), used as a negative control.
2. Loads the dataset's originally published, corrected quantitative matrix 
(`published`).
3. Loads the `scplainer`- and `omicsGMF`-corrected matrices from Step 1.
4. Computes complete pairwise Pearson and Spearman correlation matrices for 
every preprocessing x cell type combination, both with and without 
missing-value imputation where applicable.
5. Saves everything into a single list to `data/input/<dataset>.rds`.

### Step 3 - Detect protein modules

```r
"scripts/detectModules.R"
```

For every dataset in `data/input/`, and for every combination of
preprocessing (`uncorrected`, `published`, `scplainer`, `omicsGMF`), cell 
type/condition, and correlation type (Pearson/Spearman), all module detection 
methods returned by `moduleDetectionMethods()` are run over their full 
parameter grids. Detected modules are functionally interpreted via GO and KEGG
over-representation analysis. Results are saved to `data/modules/<dataset>.rds`. 
This is the most compute-intensive step and is parallelized.

### Step 4 - Generate matched random modules

```r
"scripts/generateRandom.R"
```

For each of 4 annotations (KEGG, GO Biological Process, GO Cellular Component, 
GO Molecular Function) and every detected module set, generate 200 random module 
sets of matching size and annotation frequency. Saved to:
`data/modules/random_<annot><max_term_size>/<preprocess>_<cellType>_<dataset>.rds`.

### Step 5 - Biological coherence of module sets (Biological Homogeneity Index)

```r
"scripts/benchmark.R"
```

For every module set and annotation database, computes the observed BHI
(`bhi()`) and compares it against the null distribution from Step 4,
producing an empirical p-value, a z-score, and Shapiro-Wilk normality
statistics. Aggregated results are saved to
`data/benchmark/<annot><max_term_size>.rds` (e.g. `kegg200.rds`,
`go_bp200.rds`, `go_cc200.rds`, `go_mf200.rds`).

### Step 6 - Module consistency analysis

```r
"scripts/calculateConsistency.R"
```

Quantifies how consistent detected modules are when (a) the preprocessing 
strategy, (b) the module detection method, or (c) the method's hyperparameters 
are changed, holding the other two fixed. For every valid pair of module sets, 
computes Jaccard index between the sets of modules and their enriched KEGG 
terms. Results are saved to `data/consistency_kegg.rds`.

### Step 7 - Generate figures

```r
## Calculate and save Jaccard Index between module sets (data for Figure 2 & 3)
"scripts/calculateConsistency.R" 
"scripts/plotConsistency.R" # Consistency of module sets (plot Figure 2 & 3)

## Rank detected module sets by BHI and z-scores (data for Fig 4 & 5)
"scripts/calculateBenchmark.R" 
"scripts/plotBenchmark.R" # Plot summary of best-performing modules (Figure 4)
"scripts/plotTopMod.R" # Shared/Unique enrichments of best modules (Figure 5)

## Plot number of overlapping observations in module and non-module proteins 
"scripts/plotMissing.R" # Plot Figure 6

## Supplemetary Figures
"scripts/plotTopModEnrich.R" # Enrichment results of best modules (supp. figs)
"scripts/plotPCA.R" # PCA plots per dataset x preprocessing (supp. figs)
```

