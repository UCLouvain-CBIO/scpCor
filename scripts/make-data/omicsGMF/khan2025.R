#### MINIMAL PROCESSING

## This script performs the minimal processing on the khan2023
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
khan2023 <- khan2023()

## keep only required data
khan2023 <- removeAssay(khan2023, c("peptides", "proteins_imputed", "proteins_unimputed"))
requiredRowData <- c(
  "Sequence", "Reverse", "Potential.contaminant",
  "protein", "PIF", "dart_qval"
)
khan2023 <- selectRowData(khan2023, requiredRowData)

## format missing values
khan2023 <- zeroIsNA(khan2023, i = names(khan2023))

####---- Feature quality control ----####
khan2023 <- computeSCR(
  khan2023, names(khan2023), colvar = "SampleType",
  samplePattern = "Day_0|Day_3|Day_9", carrierPattern = "Carrier",
  sampleFUN = "mean", rowDataName = "MeanSCR"
)
# ## Contaminant plot
# data.frame(rbindRowData(khan2023, names(khan2023))) |>
#     mutate(ContaminantOrReverse = (Reverse == "+" |
#                                        Potential.contaminant == "+" |
#                                        grepl("REV|CON", protein))) |>
#     ggplot() +
#     aes(x = ContaminantOrReverse) +
#     geom_bar() +
#     ## PIF plot
#     ggplot(df) +
#     aes(x = PIF) +
#     geom_histogram() +
#     ## q-value plot
#     ggplot(df) +
#     aes(x = log10(dart_qval)) +
#     geom_histogram() +
#     ## mean SCR plot
#     ggplot(df) +
#     aes(x = log10(MeanSCR)) +
#     geom_histogram()

khan2023 <- filterFeatures(
  khan2023, ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", protein) &
    !is.na(PIF) & PIF > 0.6 &
    dart_qval < 0.01 &
    !is.na(MeanSCR) & MeanSCR < 0.05
)

####---- Sample quality control ----####
## Number of detected peptides per sample
khan2023 <- countUniqueFeatures(
  khan2023, i = names(khan2023), groupBy = "Sequence",
  colDataName = "NumberPeptides"
)
## Median intensity per sample
MedianIntensity <- lapply(experiments(khan2023), function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x)
  out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(khan2023)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity
## Median CV per sample
khan2023 <- medianCVperCell(
  khan2023, i = names(khan2023), groupBy = "protein",
  nobs = 3, na.rm = TRUE, colDataName = "MedianCV", norm = "SCoPE2"
)

# df <- data.frame(colData(khan2023))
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

khan2023$passQC <- !is.na(khan2023$MedianCV) & khan2023$MedianCV < 0.32 &
  khan2023$MedianIntensity > 7 &
  khan2023$NumberPeptides > 2000 &
  grepl("Day_0|Day_3|Day_9", khan2023$SampleType)
khan2023 <- subsetByColData(khan2023, khan2023$passQC)
khan2023 <- dropEmptyAssays(khan2023)

####---- Building the peptide matrix ----####
## Aggregate PSMs to peptides
peptideAssays <- paste0("peptides_", names(khan2023))
khan2023 <- aggregateFeatures(khan2023,
                            i = names(khan2023),
                            fcol = "Sequence",
                            name = peptideAssays,
                            fun = colMedians,
                            na.rm = TRUE)
## Apply majority vote for peptide to protein mapping
ppMap <- rbindRowData(khan2023, i = grep("^pep", names(khan2023))) |>
  data.frame() |>
  group_by(Sequence) |>
  ## The majority vote happens here
  mutate(protein = names(
    sort(table(protein), decreasing = TRUE))[1]
  ) |>
  dplyr::select(Sequence, protein) %>%
  dplyr::filter(!duplicated(Sequence, protein))
consensus <- endoapply(rowData(khan2023)[peptideAssays], function(x) {
  ind <- match(x$Sequence, ppMap$Sequence)
  DataFrame(protein = ppMap$protein[ind])
})
rowData(khan2023) <- consensus
## Join peptide assays
khan2023 <- joinAssays(khan2023, i = peptideAssays,
                     name = "peptides")

####---- Log-transformation ----####
khan2023 <- logTransform(khan2023, i = "peptides", name = "logintensities")

####---- Model the data ----####
sce <- getWithColData(khan2023, "logintensities")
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
  ncomponents = 6, # Use optimal dimensionality
  name = "GMF")

# To visualize the reduced dimensions, you can use `plotReducedDim` from the
# `scater` package, specifying "GMF" as the dimension reduction method.
plotReducedDim(sce, dimred = "GMF", colour_by = "SampleType")
plotReducedDim(sce, dimred = "GMF", colour_by = "Set")

## Save modeled data
saveRDS(sce, paste0(dataDir, "khan2023_modelled.rds"))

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

# Correct the protein names
rowData(scebr)$protein <- gsub("^.*?\\|\\s*(.*?)\\s*\\|.*$", "\\1",
                               rowData(scebr)$protein)
rownames(scebr) <- gsub("^.*?\\|\\s*(.*?)\\s*\\|.*$", "\\1", rownames(scebr))

## Save batch corrected protein matrix
saveRDS(scebr, paste0(dataDir, "khan2023_corrected.rds"))

