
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
dataDir <- "data/scplainer/"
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
krull <- logTransform(krull, i = "peptides", name = "peptides_log")

####---- Model the data ----####
sce_p <- getWithColData(krull, "peptides_log")
sce <- sce_p

sce <- scpModelWorkflow(
  sce,
  formula = ~ 1 + ## intercept
    ## normalization
    MedianIntensity +
    ## batch effects
    Date +
    ## biological variability
    SampleType)
scpModelFilterPlot(sce)

scpModelFilterThreshold(sce) <- 2
# saveRDS(sce, paste0(dataDir, "krull2024_modelled.rds"))

####---- Remove Batch Effects ----####
scebr <- scpRemoveBatchEffect(
  sce, effects = c("Date", "MedianIntensity"),
  intercept = TRUE
)

## Save peptide level data
# saveRDS(scebr, paste0(dataDir, "krull2024_pep_corrected.rds"))
# saveRDS(sce_p, paste0(dataDir, "krull2024_pep_processed.rds"))

# Aggregate to proteins and remove proteins that are missing in batch corrected.
scp <- QFeatures()
scp <- addAssay(scp, scebr, name = "corrected")
scp <- aggregateFeaturesOverAssays(scp, i = "corrected", fcol = "Protein.Ids",
                                   name = "proteins_corrected", fun = colMedians,
                                   na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

scp <- QFeatures()
scp <- addAssay(scp, sce_p, name = "processed")
scp <- aggregateFeaturesOverAssays(scp, i = "processed", fcol = "Protein.Ids",
                                   name = "proteins_processed", fun = colMedians,
                                   na.rm = TRUE)
sce_p <- getWithColData(scp, "proteins_processed")
sce_p <- sce_p[rownames(scebr), ]

## Save protein level data
saveRDS(scebr, paste0(dataDir, "krull2024_corrected.rds"))
# saveRDS(sce_p, paste0(dataDir, "krull2024_processed.rds"))

