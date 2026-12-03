
#### MINIMAL PROCESSING

## This script performs the minimal processing on the
## woo2022_macrophage dataset.

####---- Loading libraries and preparing data ----####
## libraries
library("scp")
library("scpdata")
library("ggplot2")
library("patchwork")
library("dplyr")

## data
dataDir <- "data/omicsGMF/"
woo <- woo2022_macrophage()

## keep only required data
woo <- woo[, , "peptides_intensity"]
requiredRowData <- c(
  "Sequence", "Leading.razor.protein", "Reverse",
  "Potential.contaminant"
)
woo <- selectRowData(woo, requiredRowData)

## format missing values
woo <- zeroIsNA(woo, i = 1)

####---- Feature quality control ----####
## Contaminant plot
df <- data.frame(rowData(woo)[[1]])
df$ContaminantOrReverse <- !(df$Reverse != "+" &
                               df$Potential.contaminant != "+" &
                               !grepl("REV|CON", df$Leading.razor.protein))
## filter
woo <- filterFeatures(
  woo, ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", Leading.razor.protein)
)

####---- Sample quality control ----####
## Number of detected peptides per sample
woo <- countUniqueFeatures(
  woo, i = 1, groupBy = "Sequence", colDataName = "NumberPeptides"
)
## Median intensity per sample
woo$MedianIntensity <- colMedians(assay(woo[[1]]), na.rm = TRUE)
## Median CV per sample
woo <- medianCVperCell(
  woo, i = "peptides_intensity", groupBy = "Leading.razor.protein",
  nobs = 5, norm = "SCoPE2", colDataName = "MedianCV"
)

## Filter
woo$passQC <- woo$NumberPeptides > 400
woo <- subsetByColData(woo, woo$passQC)

####---- Log-transformation ----####
woo <- logTransform(woo, i = 1, name = "logintensities")

####---- Model the data ----####
sce <- getWithColData(woo, "logintensities")
names(assays(sce)) <- "logintensities"
sce <- filterNA(sce, pNA = 0.90)

####---- Model the data ----####
library("sgdGMF")
library("omicsGMF")
library("RSpectra")
library("scater")
library("BiocParallel")
library("BiocSingular")
library("DelayedArray")
library("fullRankMatrix")

design <- model.matrix(~ 1 + MedianIntensity + Chip, data = colData(sce))
fmX <- make_full_rank_matrix(design)
X <- fmX$matrix

# Estimation using deviance residuals
sce <- runRankGMF(
  sce,
  X = X,
  exprs_values = "logintensities",
  family = gaussian(),
  maxcomp = 20
)

# Plot to find the optimal ncomponents
plotRank(sce, maxcomp = 20)

# After choosing the number of components to use in the final dimensionality
# reduction, `runGMF` or `calculateGMF` can be used.
sce <- runGMF(
  sce,
  exprs_values = "logintensities",
  X = X,
  family = gaussian(),
  ncomponents = 7, # Use optimal dimensionality
  name = "GMF")

# To visualize the reduced dimensions, you can use `plotReducedDim` from the
# `scater` package, specifying "GMF" as the dimension reduction method.
plotReducedDim(sce, dimred = "GMF", colour_by = "Treatment")
plotReducedDim(sce, dimred = "GMF", colour_by = "Chip")

## Save modeled data
saveRDS(sce, paste0(dataDir, "woo2022_modelled.rds"))

# Get the GMF results
gmf <- attributes(reducedDim(sce, "GMF"))
X <- gmf$X
B <- gmf$Beta

batchCorrected <- assay(sce) - t(X %*% t(B))

## Aggregate peptides to proteins and save
scp <- QFeatures()
corrected_se <- SingleCellExperiment(
  assays = list(corrected = as.matrix(batchCorrected)),
  rowData = rowData(sce),
  colData = colData(sce))
scp <- addAssay(scp, corrected_se, name = "corrected")
scp <- aggregateFeaturesOverAssays(scp, i = "corrected",
                                   fcol = "Leading.razor.protein",
                                   name = "proteins_corrected",
                                   fun = colMedians,
                                   na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

## Save batch corrected protein matrix
saveRDS(scebr, paste0(dataDir, "woo2022_macrophage_corrected.rds"))

