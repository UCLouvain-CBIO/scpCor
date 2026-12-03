
#### MINIMAL PROCESSING

## This script performs the minimal processing on the
## krull_2024 dataset.

####---- Loading libraries and preparing data ----####
## libraries
library("scp")
library("scpdata")
library("ggplot2")
library("patchwork")
library("dplyr")

## data
dataDir <- "data/omicsGMF/"
krull <- krull2024()

## keep only required data
assaysToRemove <- c(
  grep("10SC", names(krull), value = TRUE), "proteins"
)
krull <- removeAssay(krull, assaysToRemove)

requiredRowData <- c(
  "Protein.Group", "Protein.Ids", "Protein.Names", "Genes",
  "First.Protein.Description", "Proteotypic", "Stripped.Sequence",
  "Modified.Sequence", "Precursor.Charge", "Precursor.Id"
)
krull <- selectRowData(krull, requiredRowData)

## format missing values
krull <- zeroIsNA(krull, i = names(krull))

####---- Feature quality control ----####
## Remove contaminants
krull <- filterFeatures(krull, ~ !grepl("KRT|^K\\d.\\d", Protein.Names))

####---- Sample quality control ----####
## Number of detected peptides per sample
krull <- countUniqueFeatures(
  krull, i = names(krull),
  groupBy = "Stripped.Sequence", colDataName = "NumberPeptides"
)
## Median intensity per sample
MedianIntensity <- lapply(experiments(krull)[names(krull)], function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x)
  out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(krull)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity
## Median CV per sample
krull <- medianCVperCell(
  krull, i = names(krull), groupBy = "Protein.Group", na.rm = TRUE,
  colDataName = "MedianCV",
)
## Q-Exactive
cd <- data.frame(colData(krull))

## Plot
# ggplot(cd) +
#   aes(
#     y = MedianIntensity,
#     x = NumberPeptides,
#     color = MedianCV,
#     shape = SampleType
#   ) +
#   geom_point(size = 2) +
#   scale_color_continuous(type = "viridis")
## Filter
## Not sure about values
krull$passQC <- krull$MedianIntensity < 7 & krull$NumberPeptides > 1000
krull <- subsetByColData(krull, krull$passQC)

####---- Building the peptide matrix ----####

## Check precursor to peptide mapping
rd <- rbindRowData(krull, names(krull))
psmsPerPeptide <- sapply(split(rd, rd$assay), function(x) {
  counts <- table(table(x$Stripped.Sequence))
  out <- rep(NA, 10)
  out[1:length(counts)] <- counts
  out
})
psmsPerPeptide <- rowSums(psmsPerPeptide, na.rm = TRUE)
psmsPerPeptide <- psmsPerPeptide[psmsPerPeptide != 0]
# ggplot(data.frame(
#   nPsms = seq_along(psmsPerPeptide),
#   counts = psmsPerPeptide
# )) +
#   aes(x = nPsms,
#       y = counts) +
#   geom_bar(stat = "identity") +
#   labs(x = "Number PSMs per peptide",
#        title = "krull2024")

## Aggregate precursors to peptides
krull <- aggregateFeatures(
  krull, i = names(krull), fcol = "Stripped.Sequence",
  name = paste0("peptides_", names(krull)),
  fun = colMedians, na.rm = TRUE
)

## Join peptide assays
krull <- joinAssays(
  krull, i = names(krull)[grep("peptides_", names(krull))], name = "peptides"
)

####---- Log-transformation ----####
krull <- logTransform(krull, i = "peptides", name = "logintensities")

####---- Model the data ----####
sce <- getWithColData(krull, "logintensities")
names(assays(sce)) <- "logintensities"
sce <- filterNA(sce, pNA = 0.95)

####---- Model the data ----####
library("sgdGMF")
library("omicsGMF")
library("RSpectra")
library("scater")
library("BiocParallel")
library("BiocSingular")
library("DelayedArray")
library("fullRankMatrix")

design <- model.matrix(~ 1 + MedianIntensity + Date, data = colData(sce))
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
plotReducedDim(sce, dimred = "GMF", colour_by = "Date")

## Save modeled data
saveRDS(sce, paste0(dataDir, "krull2024_modelled.rds"))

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
                         fcol = "Protein.Ids",
                         name = "proteins_corrected",
                         fun = colMedians,
                         na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

## Save batch corrected protein matrix
saveRDS(scebr, paste0(dataDir, "krull2024_corrected.rds"))

