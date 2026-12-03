
#### MINIMAL PROCESSING

## This script performs the minimal processing on the leduc2022_pSCoPE
## dataset.

####---- Loading libraries and preparing data ----####
## libraries
library("scp")
library("scpdata")
library("ggplot2")
library("patchwork")
library("dplyr")

## data
dataDir <- "data/omicsGMF/"
leduc <- leduc2022_pSCoPE()

## keep only required data
assaysToRemove <- c(
  "peptides", "peptides_log", "proteins_norm2", "proteins_processed"
)
leduc <- removeAssay(leduc, assaysToRemove)
requiredRowData <- c(
  "Sequence", "Leading.razor.protein.symbol",
  "Leading.razor.protein.id", "Reverse", "Potential.contaminant",
  "Leading.razor.protein", "PIF", "dart_qval"
)
leduc <- selectRowData(leduc, requiredRowData)

## format missing values
leduc <- zeroIsNA(leduc, i = names(leduc))

####---- Feature quality control ----####
leduc <- computeSCR(
  leduc, names(leduc), colvar = "SampleType",
  samplePattern = "Mel|Macro", carrierPattern = "Carrier",
  sampleFUN = "mean", rowDataName = "MeanSCR"
)
df <- data.frame(rbindRowData(leduc, names(leduc)))
df$ContaminantOrReverse <- df$Reverse != "+" &
  df$Potential.contaminant != "+" &
  !grepl("REV|CON", df$Leading.razor.protein)

leduc <- filterFeatures(
  leduc, ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", Leading.razor.protein) &
    !is.na(PIF) & PIF > 0.6 &
    dart_qval < 0.01 &
    !is.na(MeanSCR) & MeanSCR < 0.05
)

####---- Sample quality control ----####
## Number of detected peptides per sample
leduc <- countUniqueFeatures(
  leduc, i = names(leduc), groupBy = "Sequence",
  colDataName = "NumberPeptides"
)
## Median intensity per sample
MedianIntensity <- lapply(experiments(leduc), function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x)
  out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(leduc)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity

## Median CV per sample
leduc <- medianCVperCell(
  leduc, i = names(leduc), groupBy = "Leading.razor.protein.symbol",
  nobs = 3, na.rm = TRUE, colDataName = "MedianCV", norm = "SCoPE2"
)

leduc$passQC <- !is.na(leduc$MedianCV) & leduc$MedianCV < 0.6 &
  leduc$MedianIntensity > 6 & leduc$MedianIntensity < 8 &
  leduc$NumberPeptides > 750 &
  grepl("Mono|Mel", leduc$SampleType)
leduc <- subsetByColData(leduc, leduc$passQC)

####---- Building the peptide matrix ----####
## Aggregate PSMs to peptides
peptideAssays <- paste0("peptides_", names(leduc))
leduc <- aggregateFeatures(leduc,
                           i = names(leduc),
                           fcol = "Sequence",
                           name = peptideAssays,
                           fun = colMedians,
                           na.rm = TRUE)

## Apply majority vote for peptide to protein mapping
ppMap <- rbindRowData(leduc, i = grep("^pep", names(leduc))) |>
  data.frame() |>
  group_by(Sequence) |>
  ## The majority vote happens here
  mutate(Leading.razor.protein.symbol =
           names(sort(table(Leading.razor.protein.symbol),
                      decreasing = TRUE))[1],
         Leading.razor.protein.id =
           names(sort(table(Leading.razor.protein.id),
                      decreasing = TRUE))[1]) |>
  dplyr::select(Sequence, Leading.razor.protein.symbol, Leading.razor.protein.id) %>%
  dplyr::filter(!duplicated(Sequence, Leading.razor.protein.symbol))
consensus <- lapply(peptideAssays, function(i) {
  ind <- match(rowData(leduc)[[i]]$Sequence, ppMap$Sequence)
  DataFrame(Leading.razor.protein.symbol =
              ppMap$Leading.razor.protein.symbol[ind],
            Leading.razor.protein.id =
              ppMap$Leading.razor.protein.id[ind])
})
names(consensus) <- peptideAssays
rowData(leduc) <- consensus

## Join peptide assays
leduc <- joinAssays(leduc, i = peptideAssays,
                    name = "peptides")
proteinIds <- rowData(leduc)[["peptides"]]$Leading.razor.protein.id

####---- Log-transformation ----####
leduc <- logTransform(leduc, i = "peptides", name = "peptides_log")

####---- Model the data ----####
sce <- getWithColData(leduc, "peptides_log")
names(assays(sce)) <- "logintensities"
sce <- filterNA(sce, pNA = 0.9)

####---- Model the data ----####
library("sgdGMF")
library("omicsGMF")
library("RSpectra")
library("scater")
library("BiocParallel")
library("BiocSingular")
library("DelayedArray")
library("fullRankMatrix")

design <- model.matrix(~ 1 + Channel + Set, data = colData(sce))
fmX <- make_full_rank_matrix(design)
X <- fmX$matrix

# Estimation using deviance residuals
sce <- runRankGMF(
  sce,
  X = X,
  exprs_values = "logintensities",
  family = gaussian(),
  maxcomp = 10
)

# Plot to find the optimal ncomponents
plotRank(sce, maxcomp = 10)

# After choosing the number of components to use in the final dimensionality
# reduction, `runGMF` or `calculateGMF` can be used.
sce <- runGMF(
  sce,
  exprs_values = "logintensities",
  X = X,
  family = gaussian(),
  ncomponents = 4, # Use optimal dimensionality
  name = "GMF")

# To visualize the reduced dimensions, you can use `plotReducedDim` from the
# `scater` package, specifying "GMF" as the dimension reduction method.
plotReducedDim(sce, dimred = "GMF", colour_by = "SampleType")
plotReducedDim(sce, dimred = "GMF", colour_by = "lcbatch")

## Save modeled data
saveRDS(sce, paste0(dataDir, "leduc2022_modelled.rds"))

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
                                   fcol = "Leading.razor.protein.id",
                                   name = "proteins_corrected",
                                   fun = colMedians,
                                   na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

## Save batch corrected protein matrix
saveRDS(scebr, paste0(dataDir, "leduc2022_pSCoPE_corrected.rds"))

