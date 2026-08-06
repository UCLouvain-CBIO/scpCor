
# Packages
library("roxygen2")
roxygenise()
library("scpCor")
library("scpdata")
library("scp")
library("impute")
library("QFeatures")
library("tidyverse")
set.seed(123)

## Load data from scpdata package
khan2023 <- khan2023()

################### 1) Version without any batch-correction ###################
## Minimal processing of scplainer used as a negative control for this dataset.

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
khan2023 <- filterFeatures(
  khan2023, ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", protein) &
    !is.na(PIF) & PIF > 0.6 &
    dart_qval < 0.01
)

####---- Sample quality control ----####
## Number of detected peptides per sample
khan2023 <- countUniqueFeatures(
  khan2023, i = names(khan2023), groupBy = "Sequence",
  colDataName = "NumberPeptides"
)

khan2023$passQC <- khan2023$NumberPeptides > 2000 &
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
khan2023 <- joinAssays(khan2023, i = peptideAssays, name = "peptides")

####---- Log-transformation ----####
khan2023 <- logTransform(khan2023, i = "peptides", name = "peptides_log")

# Correct the protein names
rowData(khan2023[["peptides_log"]])$protein <- gsub("^.*?\\|\\s*(.*?)\\s*\\|.*$", "\\1",
                                                    rowData(khan2023[["peptides_log"]])$protein)

## Aggregate peptides to proteins.
ref <- aggregateFeatures(khan2023,
                         i = "peptides_log",
                         fcol = "protein",
                         name = "ref",
                         fun = colMedians,
                         na.rm = TRUE)
ref <- getWithColData(ref, "ref")
ref <- ref[, ref$SampleType == "Day_0" | ref$SampleType == "Day_9"]

ref_day0 <- ref[, ref$SampleType == "Day_0"]
ref_day9 <- ref[, ref$SampleType == "Day_9"]

## Complete correlation matrices by filtering most missing proteins
ref_day0_cor_pear <- compCor(assay(ref_day0), "pearson", pNA = 0.617)
ref_day9_cor_pear <- compCor(assay(ref_day9), "pearson", pNA = 0.562)
ref_day0_cor_spear <- compCor(assay(ref_day0), "spearman", pNA = 0.617)
ref_day9_cor_spear <- compCor(assay(ref_day9), "spearman", pNA = 0.562)

## Remove filtered proteins in previous step from quantitative matrix
ref2_day0 <- ref_day0[rownames(ref_day0_cor_pear), ]
ref2_day9 <- ref_day9[rownames(ref_day9_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_day0_imp <- assay(impute(ref2_day0, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_day9_imp <- assay(impute(ref2_day9, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- readRDS("data/khan2023.rds")
scp <- scp[, scp$SampleType == "Day_0" | scp$SampleType == "Day_9"]
scp <- getWithColData(scp, "proteins_imputed")

original_day0 <- assay(scp[, scp$SampleType == "Day_0"])
original_day9 <- assay(scp[, scp$SampleType == "Day_9"])

original_day0_cor_pear <- compCor(original_day0, "pearson")
original_day9_cor_pear <- compCor(original_day9, "pearson")
original_day0_cor_spear <- compCor(original_day0, "spearman")
original_day9_cor_spear <- compCor(original_day9, "spearman")

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/khan2023_corrected.rds")
scplainer <- scplainer[, scplainer$SampleType == "Day_0" | scplainer$SampleType == "Day_9"]

scplainer_day0 <- scplainer[, scplainer$SampleType == "Day_0"]
scplainer_day9 <- scplainer[, scplainer$SampleType == "Day_9"]

## Correlation matrices with missing values
scplmis_day0_cor_pear <- cor(t(assay(scplainer_day0)),
                         method =  "pearson", use = "pairwise.complete.obs")
scplmis_day9_cor_pear <- cor(t(assay(scplainer_day9)),
                         method = "pearson", use = "pairwise.complete.obs")
scplmis_day0_cor_spear <- cor(t(assay(scplainer_day0)),
                          method = "spearman", use = "pairwise.complete.obs")
scplmis_day9_cor_spear <- cor(t(assay(scplainer_day9)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_day0_cor_pear <- compCor(assay(scplainer_day0), "pearson", pNA = 0.606)
scpl_day9_cor_pear <- compCor(assay(scplainer_day9), "pearson", pNA = 0.561)
scpl_day0_cor_spear <- compCor(assay(scplainer_day0), "spearman", pNA = 0.606)
scpl_day9_cor_spear <- compCor(assay(scplainer_day9), "spearman", pNA = 0.561)

## Remove filtered proteins in previous step from quantitative matrix
scpl_day0 <- scplainer_day0[rownames(scpl_day0_cor_pear), ]
scpl_day9 <- scplainer_day9[rownames(scpl_day9_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_day0_imp <- assay(impute(scpl_day0, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_day9_imp <- assay(impute(scpl_day9, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/khan2023_corrected.rds")
omicsGMF <- omicsGMF[, omicsGMF$SampleType == "Day_0" | omicsGMF$SampleType == "Day_9"]

omicsGMF_day0 <- omicsGMF[, omicsGMF$SampleType == "Day_0"]
omicsGMF_day9 <- omicsGMF[, omicsGMF$SampleType == "Day_9"]

## Correlation matrices with missing values
omicsmis_day0_cor_pear <- cor(t(assay(omicsGMF_day0)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_day9_cor_pear <- cor(t(assay(omicsGMF_day9)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_day0_cor_spear <- cor(t(assay(omicsGMF_day0)),
                          method = "spearman", use = "pairwise.complete.obs")
omicsmis_day9_cor_spear <- cor(t(assay(omicsGMF_day9)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
omics_day0_cor_pear <- compCor(assay(omicsGMF_day0), "pearson", pNA = 0.606)
omics_day9_cor_pear <- compCor(assay(omicsGMF_day9), "pearson", pNA = 0.561)
omics_day0_cor_spear <- compCor(assay(omicsGMF_day0), "spearman", pNA = 0.606)
omics_day9_cor_spear <- compCor(assay(omicsGMF_day9), "spearman", pNA = 0.561)

## Remove filtered proteins in previous step from quantitative matrix
omics_day0 <- omicsGMF_day0[rownames(omics_day0_cor_pear), ]
omics_day9 <- omicsGMF_day9[rownames(omics_day9_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
omics_day0_imp <- assay(impute(omics_day0, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_day9_imp <- assay(impute(omics_day9, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(day0 = list(cor_p = ref_day0_cor_pear,
                        cor_s = ref_day0_cor_spear,
                        quant = ref_day0_imp),
            day9 = list(cor_p = ref_day9_cor_pear,
                        cor_s = ref_day9_cor_spear,
                        quant = ref_day9_imp))
original <- list(day0 = list(cor_p = original_day0_cor_pear,
                             cor_s = original_day0_cor_spear,
                             quant = original_day0),
                 day9 = list(cor_p = original_day9_cor_pear,
                             cor_s = original_day9_cor_spear,
                             quant = original_day9))

scplainer <- list(day0 = list(cor_p = scpl_day0_cor_pear,
                              cor_s = scpl_day0_cor_spear,
                              quant = scpl_day0_imp),
                  day9 = list(cor_p = scpl_day9_cor_pear,
                              cor_s = scpl_day9_cor_spear,
                              quant = scpl_day9_imp))
scplainer_mis <- list(day0 = list(cor_p = scplmis_day0_cor_pear,
                                  cor_s = scplmis_day0_cor_spear,
                                  quant = assay(scplainer_day0)),
                      day9 = list(cor_p = scplmis_day9_cor_pear,
                                  cor_s = scplmis_day9_cor_spear,
                                  quant = assay(scplainer_day9)))

omicsGMF <- list(day0 = list(cor_p = omics_day0_cor_pear,
                             cor_s = omics_day0_cor_spear,
                             quant = omics_day0_imp),
                 day9 = list(cor_p = omics_day9_cor_pear,
                             cor_s = omics_day9_cor_spear,
                             quant = omics_day9_imp))
omicsGMFmis <- list(day0 = list(cor_p = omicsmis_day0_cor_pear,
                                cor_s = omicsmis_day0_cor_spear,
                                quant = assay(omicsGMF_day0)),
                    day9 = list(cor_p = omicsmis_day9_cor_pear,
                                cor_s = omicsmis_day9_cor_spear,
                                quant = assay(omicsGMF_day9)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/khan2023.rds", compress = "xz")

