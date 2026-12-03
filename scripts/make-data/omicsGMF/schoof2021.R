#### MINIMAL PROCESSING

## This script performs the minimal processing on the schoof2021
## data set.

####---- Loading libraries and preparing data ----####

## libraries
library("scp")
library("scpdata")
library("ggplot2")
library("patchwork")
library("dplyr")

## data
dataDir <- "data/omicsGMF/"
schoof <- schoof2021()

## keep only required data
schoof <- removeAssay(schoof, c("proteins", "logNormProteins"))
requiredRowData <- c(
    "Annotated.Sequence", "isContaminant",
    "Master.Protein.Accessions", "Isolation.Interference.in.Percent",
    "Percolator.q.Value"
)
schoof <- selectRowData(schoof, requiredRowData)

## format missing values
schoof <- zeroIsNA(schoof, i = names(schoof))

####---- Feature quality control ----####
schoof <- computeSCR(
    schoof, names(schoof), colvar = "SampleType",
    samplePattern = "sc", carrierPattern = "^boost",
    sampleFUN = "mean", rowDataName = "MeanSCR"
)
## Contaminant plot
df <- data.frame(rbindRowData(schoof, names(schoof)))
# ggplot(df) +
#     aes(x = isContaminant) +
#     geom_bar() +
#     ## PIF plot
#     ggplot(df) +
#     aes(x = Isolation.Interference.in.Percent) +
#     geom_histogram() +
#     ## q-value plot
#     ggplot(df) +
#     aes(x = log10(Percolator.q.Value)) +
#     geom_histogram() +
#     ## mean SCR plot
#     ggplot(df) +
#     aes(x = log10(MeanSCR)) +
#     geom_histogram()

schoof <- filterFeatures(
    schoof, ~ Percolator.q.Value < 0.01 &
        !isContaminant & Master.Protein.Accessions != "" &
        Isolation.Interference.in.Percent < 30 &
        !is.na(MeanSCR) & MeanSCR < 0.2
)

####---- Sample quality control ----####
## Number of detected peptides per sample
schoof <- countUniqueFeatures(
    schoof, i = names(schoof), groupBy = "Annotated.Sequence",
    colDataName = "NumberPeptides"
)
## Median intensity per sample
MedianIntensity <- lapply(experiments(schoof), function(x) {
    out <- colMedians(log(assay(x)), na.rm = TRUE)
    names(out) <- colnames(x)
    out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(schoof)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity
## Median CV per sample
schoof <- medianCVperCell(
    schoof, i = names(schoof), groupBy = "Master.Protein.Accessions",
    nobs = 3, na.rm = TRUE, colDataName = "MedianCV", norm = "SCoPE2"
)

df <- data.frame(colData(schoof))
# ggplot(df) +
#     aes(
#         y = MedianIntensity,
#         x = NumberPeptides,
#         color = MedianCV,
#         shape = SampleType
#     ) +
#     geom_point(size = 2) +
#     # scale_color_continuous(type = "viridis") +
#     ggplot(df) +
#     aes(
#         x = MedianCV,
#         fill = SampleType
#     ) +
#     geom_histogram(bins = 50) +
#     plot_layout(ncol = 1, heights = c(0.75, 0.25))

schoof$passQC <- !is.na(schoof$MedianCV) & schoof$MedianCV < 0.4 &
    schoof$MedianIntensity < 3 &
    schoof$NumberPeptides > 1200 &
    schoof$SampleType == "sc"
schoof <- subsetByColData(schoof, schoof$passQC)
schoof <- dropEmptyAssays(schoof)

####---- Building the peptide matrix ----####
## Aggregate PSMs to peptides
peptideAssays <- paste0("peptides_", names(schoof))
schoof <- aggregateFeatures(schoof,
                            i = names(schoof),
                            fcol = "Annotated.Sequence",
                            name = peptideAssays,
                            fun = colMedians,
                            na.rm = TRUE)
## Join peptide assays
schoof <- joinAssays(schoof, i = peptideAssays,
                     name = "peptides")

####---- Log-transformation ----####
schoof <- logTransform(schoof, i = "peptides", name = "logintensities")

####---- Model the data ----####
sce <- getWithColData(schoof, "logintensities")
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

design <- model.matrix(~ 1 +
                         MedianIntensity +
                         Channel +
                         File.ID, data = colData(sce))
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
  ncomponents = 3, # Use optimal dimensionality
  name = "GMF")

# To visualize the reduced dimensions, you can use `plotReducedDim` from the
# `scater` package, specifying "GMF" as the dimension reduction method.
plotReducedDim(sce, dimred = "GMF", colour_by = "Population")
plotReducedDim(sce, dimred = "GMF", colour_by = "Plate")

## Save modeled data
saveRDS(sce, paste0(dataDir, "schoof2021_modelled.rds"))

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
colData(scp) <- colData(sce)
scp <- aggregateFeatures(scp, i = "corrected",
                         fcol = "Master.Protein.Accessions",
                         name = "proteins_corrected",
                         fun = colMedians,
                         na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

## Save batch corrected protein matrix
saveRDS(scebr, paste0(dataDir, "schoof2021_corrected.rds"))

