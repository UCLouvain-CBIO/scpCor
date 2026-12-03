#### MINIMAL PROCESSING

## This script performs the minimal processing on the specht2021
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
specht <- specht2019v3()

## keep only required data
specht <- removeAssay(specht, c("peptides", "proteins"))
requiredRowData <- c(
  "Sequence", "Reverse", "Potential.contaminant",
  "protein", "PIF", "dart_qval"
)
specht <- selectRowData(specht, requiredRowData)

## format missing values
specht <- zeroIsNA(specht, i = names(specht))

####---- Feature quality control ----####
specht <- computeSCR(
  specht, names(specht), colvar = "SampleType",
  samplePattern = "Mel|Macro", carrierPattern = "Carrier",
  sampleFUN = "mean", rowDataName = "MeanSCR"
)

specht <- filterFeatures(
  specht, ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", protein) &
    !is.na(PIF) & PIF > 0.6 &
    dart_qval < 0.01 &
    !is.na(MeanSCR) & MeanSCR < 0.05
)

####---- Sample quality control ----####
## Number of detected peptides per sample
specht <- countUniqueFeatures(
  specht, i = names(specht), groupBy = "Sequence",
  colDataName = "NumberPeptides"
)
## Median intensity per sample
MedianIntensity <- lapply(experiments(specht), function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x)
  out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(specht)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity
## Median CV per sample
specht <- medianCVperCell(
  specht, i = names(specht), groupBy = "protein",
  nobs = 3, na.rm = TRUE, colDataName = "MedianCV", norm = "SCoPE2"
)

specht$passQC <- !is.na(specht$MedianCV) & specht$MedianCV < 0.32 &
  specht$MedianIntensity > 6 &
  specht$NumberPeptides > 600 &
  grepl("Mono|Macro", specht$SampleType)
specht <- subsetByColData(specht, specht$passQC)
specht <- dropEmptyAssays(specht)

####---- Building the peptide matrix ----####
## Aggregate PSMs to peptides
peptideAssays <- paste0("peptides_", names(specht))
specht <- aggregateFeatures(specht,
                            i = names(specht),
                            fcol = "Sequence",
                            name = peptideAssays,
                            fun = colMedians,
                            na.rm = TRUE)
## Apply majority vote for peptide to protein mapping
ppMap <- rbindRowData(specht, i = grep("^pep", names(specht))) |>
  data.frame() |>
  group_by(Sequence) |>
  ## The majority vote happens here
  mutate(protein = names(
    sort(table(protein), decreasing = TRUE))[1]
  ) |>
  dplyr::select(Sequence, protein) %>%
  dplyr::filter(!duplicated(Sequence, protein))
consensus <- endoapply(rowData(specht)[peptideAssays], function(x) {
  ind <- match(x$Sequence, ppMap$Sequence)
  DataFrame(protein = ppMap$protein[ind])
})
rowData(specht) <- consensus
## Join peptide assays
specht <- joinAssays(specht, i = peptideAssays,
                     name = "peptides")

## Add gene name information
# proteinIds <- rowData(specht)[["peptides"]]$protein
# proteinConversionDf <- transcripts(
#   EnsDb.Hsapiens.v86,
#   columns = "gene_name",
#   return.type = "data.frame",
#   filter = UniprotFilter(proteinIds)
# )
# matchedIndex <- match(proteinIds, proteinConversionDf$uniprot_id)
# geneName <- proteinConversionDf$gene_name[matchedIndex]
# rowData(specht)[["peptides"]]$Gene <- geneName

####---- Log-transformation ----####
specht <- logTransform(specht, i = "peptides", name = "logintensities")

####---- Model the data ----####
sce <- getWithColData(specht, "logintensities")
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

design <- model.matrix(~ 1 + MedianIntensity + Channel + Set, data = colData(sce))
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
  ncomponents = 5, # Use optimal dimensionality
  name = "GMF")

# To visualize the reduced dimensions, you can use `plotReducedDim` from the
# `scater` package, specifying "GMF" as the dimension reduction method.
plotReducedDim(sce, dimred = "GMF", colour_by = "SampleType")
plotReducedDim(sce, dimred = "GMF", colour_by = "lcbatch")

## Save modeled data
saveRDS(sce, paste0(dataDir, "specht2021_modelled.rds"))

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
scp <- aggregateFeatures(scp, i = "corrected",
                         fcol = "protein",
                         name = "proteins_corrected",
                         fun = colMedians,
                         na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

## Save batch corrected protein matrix
saveRDS(scebr, paste0(dataDir, "specht2021_corrected.rds"))

