#### MINIMAL PROCESSING

## This script performs the minimal processing on the khan2023
## data set.

####---- Loading libraries and preparing data ----####
## libraries
library("scp")
library("scpdata")
library("ggplot2")
library("patchwork")
# library("ensembldb")
# library("EnsDb.Hsapiens.v86")
library("dplyr")

## data
dataDir <- "data/scplainer/"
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

df <- data.frame(colData(khan2023))
ggplot(df) +
    aes(
        y = MedianIntensity,
        x = NumberPeptides,
        color = MedianCV,
        shape = SampleType
    ) +
    geom_point(size = 2) +
    # scale_color_continuous(type = "viridis") +
    ggplot(df) +
    aes(
        x = MedianCV,
        fill = SampleType
    ) +
    geom_histogram(bins = 50) +
    plot_layout(ncol = 1, heights = c(0.75, 0.25))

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

## Add gene name information
proteinIds <- rowData(khan2023)[["peptides"]]$protein
proteinConversionDf <- transcripts(
  EnsDb.Hsapiens.v86,
  columns = "gene_name",
  return.type = "data.frame",
  filter = UniprotFilter(proteinIds)
)
matchedIndex <- match(proteinIds, proteinConversionDf$uniprot_id)
geneName <- proteinConversionDf$gene_name[matchedIndex]
rowData(khan2023)[["peptides"]]$Gene <- geneName

####---- Log-transformation ----####
khan2023 <- logTransform(khan2023, i = "peptides", name = "peptides_log")

####---- Model the data ----####
sce_p <- getWithColData(khan2023, "peptides_log")
sce <- sce_p

sce <- scpModelWorkflow(
  sce,
  formula = ~ 1 + ## intercept
    ## normalization
    MedianIntensity +
    ## batch effects
    Channel + Set +
    ## biological variability
    SampleType
)
scpModelFilterPlot(sce)
scpModelFilterThreshold(sce) <- 2

# saveRDS(sce, paste0(dataDir, "khan2023_modelled.rds"))

####---- Remove Batch Effects ----####
scebr <- scpRemoveBatchEffect(
  sce, effects = c("Set", "Channel", "MedianIntensity"),
  intercept = TRUE
)

# Correct the protein names
rowData(sce_p)$protein <- gsub("^.*?\\|\\s*(.*?)\\s*\\|.*$", "\\1",
                               rowData(sce_p)$protein)
rowData(scebr)$protein <- gsub("^.*?\\|\\s*(.*?)\\s*\\|.*$", "\\1",
                               rowData(scebr)$protein)

## Save peptide level data
# saveRDS(scebr, paste0(dataDir, "khan2023_pep_corrected.rds"))
# saveRDS(sce_p, paste0(dataDir, "khan2023_pep_processed.rds"))

# Aggregate to proteins and remove proteins that are missing in batch corrected.
scp <- QFeatures()
scp <- addAssay(scp, scebr, name = "corrected")
scp <- aggregateFeaturesOverAssays(scp, i = "corrected", fcol = "protein",
                                   name = "proteins_corrected", fun = colMedians,
                                   na.rm = TRUE)
scebr <- getWithColData(scp, "proteins_corrected")

scp <- QFeatures()
scp <- addAssay(scp, sce_p, name = "processed")
scp <- aggregateFeaturesOverAssays(scp, i = "processed", fcol = "protein",
                                   name = "proteins_processed", fun = colMedians,
                                   na.rm = TRUE)
sce_p <- getWithColData(scp, "proteins_processed")
sce_p <- sce_p[rownames(scebr), ]

## Save protein level data
saveRDS(scebr, paste0(dataDir, "khan2023_corrected.rds"))
# saveRDS(sce_p, paste0(dataDir, "khan2023_processed.rds"))

