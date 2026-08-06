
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
krull <- krull2024()

################### 1) Version without any batch-correction ###################
## Minimal processing of scplainer used as a negative control for this dataset.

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

## Q-Exactive
krull$passQC <- krull$NumberPeptides > 750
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

## Aggregate peptides to proteins.
scp <- aggregateFeatures(krull,
                         i = "peptides_log",
                         fcol = "Protein.Ids",
                         name = "ref",
                         fun = colMedians,
                         na.rm = TRUE)
ref <- getWithColData(scp, "ref")

ref_control <- ref[, ref$SampleType == "control"]
ref_IFNy <- ref[, ref$SampleType == "IFNy"]

## Complete correlation matrices by filtering most missing proteins
ref_control_cor_pear <- compCor(assay(ref_control), "pearson", pNA = 0.662)
ref_IFNy_cor_pear <- compCor(assay(ref_IFNy), "pearson", pNA = 0.702)
ref_control_cor_spear <- compCor(assay(ref_control), "spearman", pNA = 0.662)
ref_IFNy_cor_spear <- compCor(assay(ref_IFNy), "spearman", pNA = 0.702)

## Remove filtered proteins in previous step from quantitative matrix
ref2_control <- ref_control[rownames(ref_control_cor_pear), ]
ref2_IFNy <- ref_IFNy[rownames(ref_IFNy_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_control_imp <- assay(impute(ref2_control, MARGIN = 2, method = "knn",
                                k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_IFNy_imp <- assay(impute(ref2_IFNy, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- krull2024()
scp <- getWithColData(scp, "proteins")
scp <- zeroIsNA(scp)
scp <- logTransform(scp)

directLFQ_IFNy <- assay(scp)[, scp$SampleType == "IFNy"]
directLFQ_control <- assay(scp)[, scp$SampleType == "control"]

directLFQ_IFNy_cor_pear <- compCor(directLFQ_IFNy, "pearson", pNA = 0.72)
directLFQ_control_cor_pear <- compCor(directLFQ_control, "pearson", pNA = 0.74)
directLFQ_IFNy_cor_spear <- compCor(directLFQ_IFNy, "spearman", pNA = 0.72)
directLFQ_control_cor_spear <- compCor(directLFQ_control, "spearman", pNA = 0.74)

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/krull2024_corrected.rds")
scplainer_IFNy <- scplainer[, scplainer$SampleType == "IFNy"]
scplainer_control <- scplainer[, scplainer$SampleType == "control"]

## Correlation matrices with missing values
scplmis_control_cor_pear <- cor(t(assay(scplainer_control)),
                            method =  "pearson", use = "pairwise.complete.obs")
scplmis_IFNy_cor_pear <- cor(t(assay(scplainer_IFNy)),
                         method = "pearson", use = "pairwise.complete.obs")
scplmis_control_cor_spear <- cor(t(assay(scplainer_control)),
                             method = "spearman", use = "pairwise.complete.obs")
scplmis_IFNy_cor_spear <- cor(t(assay(scplainer_IFNy)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_IFNy_cor_pear <- compCor(assay(scplainer_IFNy), "pearson", pNA = 0.6843)
scpl_control_cor_pear <- compCor(assay(scplainer_control), "pearson", pNA = 0.661)
scpl_IFNy_cor_spear <- compCor(assay(scplainer_IFNy), "spearman", pNA = 0.6843)
scpl_control_cor_spear <- compCor(assay(scplainer_control), "spearman", pNA = 0.661)

## Remove filtered proteins in previous step from quantitative matrix
scpl_IFNy <- scplainer_IFNy[rownames(scpl_IFNy_cor_pear), ]
scpl_control <- scplainer_control[rownames(scpl_control_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_IFNy_imp <- assay(impute(scpl_IFNy, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_control_imp <- assay(impute(scpl_control, MARGIN = 2, method = "knn",
                                 k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/krull2024_corrected.rds")
omicsGMF <- omicsGMF[, omicsGMF$SampleType == "control" | omicsGMF$SampleType == "IFNy"]

omicsGMF_control <- omicsGMF[, omicsGMF$SampleType == "control"]
omicsGMF_IFNy <- omicsGMF[, omicsGMF$SampleType == "IFNy"]

## Correlation matrices with NA
omicsmis_control_cor_pear <- cor(t(assay(omicsGMF_control)),
                            method = "pearson", use = "pairwise.complete.obs")
omicsmis_IFNy_cor_pear <- cor(t(assay(omicsGMF_IFNy)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_control_cor_spear <- cor(t(assay(omicsGMF_control)),
                             method = "spearman", use = "pairwise.complete.obs")
omicsmis_IFNy_cor_spear <- cor(t(assay(omicsGMF_IFNy)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices without NA
omics_control_cor_pear <- compCor(assay(omicsGMF_control), "pearson", 0.661)
omics_IFNy_cor_pear <- compCor(assay(omicsGMF_IFNy), "pearson", 0.685)
omics_control_cor_spear <- compCor(assay(omicsGMF_control), "spearman", 0.661)
omics_IFNy_cor_spear <- compCor(assay(omicsGMF_IFNy), "spearman", 0.685)

## Make features equal
omics_control <- omicsGMF_control[rownames(omics_control_cor_pear), ]
omics_IFNy <- omicsGMF_IFNy[rownames(omics_IFNy_cor_pear), ]

## Impute knn (sample-wise)
omics_control_imp <- assay(impute(omics_control, MARGIN = 2, method = "knn",
                                 k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_IFNy_imp <- assay(impute(omics_IFNy, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(control = list(cor_p = ref_control_cor_pear,
                           cor_s = ref_control_cor_spear,
                           quant = ref_control_imp),
            IFNy = list(cor_p = ref_IFNy_cor_pear,
                        cor_s = ref_IFNy_cor_spear,
                        quant = ref_IFNy_imp))

original <- list(IFNy = list(cor_p = directLFQ_IFNy_cor_pear,
                             cor_s = directLFQ_IFNy_cor_spear,
                             quant = directLFQ_IFNy),
                 control = list(cor_p = directLFQ_control_cor_pear,
                                cor_s = directLFQ_control_cor_spear,
                                quant = directLFQ_control))

scplainer <- list(IFNy = list(cor_p = scpl_IFNy_cor_pear,
                              cor_s = scpl_IFNy_cor_spear,
                              quant = scpl_IFNy_imp),
                  control = list(cor_p = scpl_control_cor_pear,
                                 cor_s = scpl_control_cor_spear,
                                 quant = scpl_control_imp))
scplainer_mis <- list(IFNy = list(cor_p = scplmis_IFNy_cor_pear,
                                  cor_s = scplmis_IFNy_cor_spear,
                                  quant = assay(scplainer_IFNy)),
                      control = list(cor_p = scplmis_control_cor_pear,
                                     cor_s = scplmis_control_cor_spear,
                                     quant = assay(scplainer_control)))

omicsGMF <- list(control = list(cor_p = omics_control_cor_pear,
                                cor_s = omics_control_cor_spear,
                                quant = omics_control_imp),
                 IFNy = list(cor_p = omics_IFNy_cor_pear,
                             cor_s = omics_IFNy_cor_spear,
                             quant = omics_IFNy_imp))
omicsGMFmis <- list(control = list(cor_p = omicsmis_control_cor_pear,
                                   cor_s = omicsmis_control_cor_spear,
                                   quant = assay(omicsGMF_control)),
                    IFNy = list(cor_p = omicsmis_IFNy_cor_pear,
                                cor_s = omicsmis_IFNy_cor_spear,
                                quant = assay(omicsGMF_IFNy)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/krull2024.rds", compress = "xz")

