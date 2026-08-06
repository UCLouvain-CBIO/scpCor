## libraries
library("roxygen2")
roxygenise()
library("scp")
library("scpdata")
library("dplyr")

## Load data from scpdata package
schoof <- schoof2021()

################### 1) Version without any batch-correction ###################
## Minimal processing of scplainer used as a negative control for this dataset.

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
schoof <- filterFeatures(
  schoof, ~ Percolator.q.Value < 0.01 &
    !isContaminant & Master.Protein.Accessions != "" &
    Isolation.Interference.in.Percent < 30
)

####---- Sample quality control ----####
## Number of detected peptides per sample
schoof <- countUniqueFeatures(
  schoof, i = names(schoof), groupBy = "Annotated.Sequence",
  colDataName = "NumberPeptides"
)

schoof$passQC <-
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
schoof <- logTransform(schoof, i = "peptides", name = "peptides_log")

## Aggregate peptides to proteins.
ref <- aggregateFeatures(schoof,
                         i = "peptides_log",
                         fcol = "Master.Protein.Accessions",
                         name = "ref",
                         fun = colMedians,
                         na.rm = TRUE)

ref <- getWithColData(ref, "ref")
ref <- ref[, ref$Population %in% c("LSC", "BLAST CD38+")]
ref$SampleType <- ref$Population

rownames(ref) <- sub(" ", "", rownames(ref))
ref_LSC <- ref[, ref$Population == "LSC"]
ref_cdPos <- ref[, ref$Population == "BLAST CD38+"]

## Complete correlation matrices by filtering most missing proteins.
ref_LSC_cor_pear <- compCor(assay(ref_LSC), method = "pearson", pNA = 0.659)
ref_cdPos_cor_pear <- compCor(assay(ref_cdPos), method = "pearson", pNA = 0.721)
ref_LSC_cor_spear <- compCor(assay(ref_LSC), method = "spearman", pNA = 0.659)
ref_cdPos_cor_spear <- compCor(assay(ref_cdPos), method = "spearman", pNA = 0.721)

## Remove filtered proteins in previous step from quantitative matrix
ref2_LSC <- ref_LSC[rownames(ref_LSC_cor_pear), ]
ref2_cdPos <- ref_cdPos[rownames(ref_cdPos_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_LSC_imp <- assay(impute(ref2_LSC, MARGIN = 2, method = "knn",
                            k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_cdPos_imp <- assay(impute(ref2_cdPos, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- schoof2021()
scp <- getWithColData(scp, "logNormProteins")
rownames(scp) <- sub(" ", "", rowData(scp)$Accession)
scp <- scp[, scp$SampleType == "sc"]
scp <- scp[, scp$Population == "LSC" | scp$Population == "BLAST CD38+"]
scp$SampleType <- scp$Population

original_LSC <- assay(scp[, scp$SampleType == "LSC"])
original_cdPos <- assay(scp[, scp$SampleType == "BLAST CD38+"])

original_LSC_cor_pear <- cor(t(original_LSC), method = "pearson",
                             use = "pairwise.complete.obs")
original_cdPos_cor_pear <- cor(t(original_cdPos), method = "pearson",
                               use = "pairwise.complete.obs")
original_LSC_cor_spear <- cor(t(original_LSC), method = "spearman",
                              use = "pairwise.complete.obs")
original_cdPos_cor_spear <- cor(t(original_cdPos), method = "spearman",
                                use = "pairwise.complete.obs")

## Filter missing correlation matrices
keep <- !is.na(original_LSC_cor_pear[, 1])
original_LSC_cor_pear <- original_LSC_cor_pear[keep, keep]
original_LSC <- original_LSC[keep, ]

keep <- !is.na(original_cdPos_cor_pear[, 1])
original_cdPos_cor_pear <- original_cdPos_cor_pear[keep, keep]
original_cdPos <- original_cdPos[keep, ]

keep <- !is.na(original_LSC_cor_spear[, 1])
original_LSC_cor_spear <- original_LSC_cor_spear[keep, keep]
keep <- !is.na(original_cdPos_cor_spear[, 1])
original_cdPos_cor_spear <- original_cdPos_cor_spear[keep, keep]

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/schoof2021_corrected.rds")
scplainer <- scplainer[, scplainer$Population == "LSC" |
                         scplainer$Population == "BLAST CD38+"]
scplainer$SampleType <- scplainer$Population

scplainer_LSC <- scplainer[, scplainer$SampleType == "LSC"]
scplainer_cdPos <- scplainer[, scplainer$SampleType == "BLAST CD38+"]

## Correlation matrices with missing values
scplmis_LSC_cor_pear <- cor(t(assay(scplainer_LSC)),
                        method = "pearson", use = "pairwise.complete.obs")
scplmis_cdPos_cor_pear <- cor(t(assay(scplainer_cdPos)),
                          method = "pearson", use = "pairwise.complete.obs")
scplmis_LSC_cor_spear <- cor(t(assay(scplainer_LSC)),
                         method = "spearman", use = "pairwise.complete.obs")
scplmis_cdPos_cor_spear <- cor(t(assay(scplainer_cdPos)),
                           method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_LSC_cor_pear <- compCor(assay(scplainer_LSC), "pearson", pNA = 0.624)
scpl_cdPos_cor_pear <- compCor(assay(scplainer_cdPos), "pearson", pNA = 0.627)
scpl_LSC_cor_spear <- compCor(assay(scplainer_LSC), "spearman", pNA = 0.624)
scpl_cdPos_cor_spear <- compCor(assay(scplainer_cdPos), "spearman", pNA = 0.627)

## Remove filtered proteins in previous step from quantitative matrix
scpl_LSC <- scplainer_LSC[rownames(scpl_LSC_cor_pear), ]
scpl_cdPos <- scplainer_cdPos[rownames(scpl_cdPos_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_LSC_imp <- assay(impute(scpl_LSC, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_cdPos_imp <- assay(impute(scpl_cdPos, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/schoof2021_corrected.rds")
omicsGMF$SampleType <- omicsGMF$Population
omicsGMF <- omicsGMF[, omicsGMF$SampleType == "LSC" | omicsGMF$SampleType == "BLAST CD38+"]

omicsGMF_LSC <- omicsGMF[, omicsGMF$SampleType == "LSC"]
omicsGMF_cdPos <- omicsGMF[, omicsGMF$SampleType == "BLAST CD38+"]

## Correlation matrices with missing values
omicsmis_LSC_cor_pear <- cor(t(assay(omicsGMF_LSC)),
                        method = "pearson", use = "pairwise.complete.obs")
omicsmis_cdPos_cor_pear <- cor(t(assay(omicsGMF_cdPos)),
                          method = "pearson", use = "pairwise.complete.obs")
omicsmis_LSC_cor_spear <- cor(t(assay(omicsGMF_LSC)),
                         method = "spearman", use = "pairwise.complete.obs")
omicsmis_cdPos_cor_spear <- cor(t(assay(omicsGMF_cdPos)),
                           method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
omics_LSC_cor_pear <- compCor(assay(omicsGMF_LSC), "pearson", pNA = 0.624)
omics_cdPos_cor_pear <- compCor(assay(omicsGMF_cdPos), "pearson", pNA = 0.627)
omics_LSC_cor_spear <- compCor(assay(omicsGMF_LSC), "spearman", pNA = 0.624)
omics_cdPos_cor_spear <- compCor(assay(omicsGMF_cdPos), "spearman", pNA = 0.627)

## Remove filtered proteins in previous step from quantitative matrix
omics_LSC <- omicsGMF_LSC[rownames(omics_LSC_cor_pear), ]
omics_cdPos <- omicsGMF_cdPos[rownames(omics_cdPos_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
omics_LSC_imp <- assay(impute(omics_LSC, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_cdPos_imp <- assay(impute(omics_cdPos, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(LSC = list(cor_p = ref_LSC_cor_pear,
                       cor_s = ref_LSC_cor_spear,
                       quant = ref_LSC_imp),
            cdPos = list(cor_p = ref_cdPos_cor_pear,
                         cor_s = ref_cdPos_cor_spear,
                         quant = ref_cdPos_imp))

original <- list(LSC = list(cor_p = original_LSC_cor_pear,
                            cor_s = original_LSC_cor_spear,
                            quant = original_LSC),
                 cdPos = list(cor_p = original_cdPos_cor_pear,
                              cor_s = original_cdPos_cor_spear,
                              quant = original_cdPos))

scplainer <- list(LSC = list(cor_p = scpl_LSC_cor_pear,
                             cor_s = scpl_LSC_cor_spear,
                             quant = scpl_LSC_imp),
                  cdPos = list(cor_p = scpl_cdPos_cor_pear,
                               cor_s = scpl_cdPos_cor_spear,
                               quant = scpl_cdPos_imp))
scplainer_mis <- list(LSC = list(cor_p = scplmis_LSC_cor_pear,
                                 cor_s = scplmis_LSC_cor_spear,
                                 quant = assay(scplainer_LSC)),
                      cdPos = list(cor_p = scplmis_cdPos_cor_pear,
                                   cor_s = scplmis_cdPos_cor_spear,
                                   quant = assay(scplainer_cdPos)))

omicsGMF <- list(LSC = list(cor_p = omics_LSC_cor_pear,
                            cor_s = omics_LSC_cor_spear,
                            quant = omics_LSC_imp),
                 cdPos = list(cor_p = omics_cdPos_cor_pear,
                              cor_s = omics_cdPos_cor_spear,
                              quant = omics_cdPos_imp))
omicsGMFmis <- list(LSC = list(cor_p = omicsmis_LSC_cor_pear,
                               cor_s = omicsmis_LSC_cor_spear,
                               quant = assay(omicsGMF_LSC)),
                    cdPos = list(cor_p = omicsmis_cdPos_cor_pear,
                                 cor_s = omicsmis_cdPos_cor_spear,
                                 quant = assay(omicsGMF_cdPos)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/schoof2021.rds", compress = "xz")

