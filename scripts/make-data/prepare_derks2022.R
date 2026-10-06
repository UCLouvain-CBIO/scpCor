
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
derks <- derks2022()

################### 1) Version without any batch-correction ###################
## Minimal processing of scplainer used as a negative control for this dataset.

## keep only required data
assaysToRemove <- c(
  grep("119[456]", names(derks), value = TRUE),
  "bulk_prec_extracted", "proteins"
)
derks <- removeAssay(derks, assaysToRemove)
requiredRowData <- c(
  "Protein.Group", "Protein.Ids", "Protein.Names", "Genes",
  "First.Protein.Description", "Proteotypic", "Stripped.Sequence",
  "Modified.Sequence", "Precursor.Charge", "Precursor.Id"
)
derks <- selectRowData(derks, requiredRowData)

## reformat annotations
derks$Celltype <- sub("_t", "", derks$Celltype)

## format missing values
derks <- zeroIsNA(derks, i = names(derks))

####---- Feature quality control ----####
derks <- filterFeatures(derks, ~ !grepl("KRT|^K\\d.\\d", Protein.Names))

####---- Sample quality control ----####
sel <- grep("extracted", names(derks), value = TRUE)

## Number of detected peptides per sample
derks <- countUniqueFeatures(
  derks, i = sel,
  groupBy = "Stripped.Sequence", colDataName = "NumberPeptides"
)

## Median intensity per sample
MedianIntensity <- lapply(experiments(derks)[sel], function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x)
  out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(derks)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity

## Median CV per sample
derks <- medianCVperCell(
  derks, i = sel, groupBy = "Protein.Group", nobs = 3,
  na.rm = TRUE, colDataName = "MedianCV", norm = "SCoPE2"
)

## Q-Exactive
cd <- data.frame(colData(derks))
cd <- dplyr::filter(cd, Instrument == "Q-Exactive")

## Filter
derks$passQC <- derks$Instrument != "Q-Exactive" |
  (derks$MedianIntensity > 9.4 &
     derks$NumberPeptides > 750 &
     derks$Celltype != "Neg")
derks <- subsetByColData(derks, derks$passQC)

## timsTOF-SCP
cd <- data.frame(colData(derks))
cd <- dplyr::filter(cd, Instrument == "timsTOFSCP")

## Filter
derks$passQC <- derks$Instrument != "timsTOFSCP" |
  (derks$MedianIntensity > 6.5 &
     !grepl("DB$", derks$Celltype))
derks <- subsetByColData(derks, derks$passQC)

####---- Building the peptide matrix ----####
## Check precursor to peptide mapping
rd <- rbindRowData(derks, sel)
psmsPerPeptide <- sapply(split(rd, rd$assay), function(x) {
  counts <- table(table(x$Stripped.Sequence))
  out <- rep(NA, 10)
  out[1:length(counts)] <- counts
  out
})
psmsPerPeptide <- rowSums(psmsPerPeptide, na.rm = TRUE)
psmsPerPeptide <- psmsPerPeptide[psmsPerPeptide != 0]

## Aggregate precursors to peptides
derks <- aggregateFeatures(
  derks, i = sel, fcol = "Stripped.Sequence",
  name = paste0("peptides_", sel),
  fun = colMedians, na.rm = TRUE
)

## Join peptide assays
derks <- joinAssays(
  derks, i = paste0("peptides_", sel), name = "peptides"
)

## Log-transformation
derks <- logTransform(derks, i = "peptides", name = "peptides_log")

## Aggregate peptides to proteins.
ref <- aggregateFeatures(derks,
                         i = "peptides_log",
                         fcol = "Protein.Ids",
                         name = "ref",
                         fun = colMedians,
                         na.rm = TRUE)
ref <- getWithColData(ref, "ref")
ref <- ref[, ref$Celltype == "Melanoma" | ref$Celltype == "U-937"]

## New column to match exact column name with other datasets.
ref$SampleType <- ref$Celltype

ref_mela <- ref[, ref$SampleType == "Melanoma"]
ref_U937 <- ref[, ref$SampleType == "U-937"]

## Complete correlation matrices by filtering most missing proteins
ref_mela_cor_pear <- compCor(assay(ref_mela), "pearson", pNA = 0.618)
ref_U937_cor_pear <- compCor(assay(ref_U937), "pearson", pNA = 0.568)
ref_mela_cor_spear <- compCor(assay(ref_mela), "spearman", pNA = 0.618)
ref_U937_cor_spear <- compCor(assay(ref_U937), "spearman", pNA = 0.568)

## Remove filtered proteins in previous step from quantitative matrix
ref2_mela <- ref_mela[rownames(ref_mela_cor_pear), ]
ref2_U937 <- ref_U937[rownames(ref_U937_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_mela_imp <- assay(impute(ref2_mela, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_U937_imp <- assay(impute(ref2_U937, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- derks2022()
scp <- getWithColData(scp, "proteins")

## Correct colData and data matrix (mismatch), data corrected in experimentHub
# sample_names <- rownames(colData(scp))
# newColData <- colData(scp)[order(colData(scp)$id), ]
# row.names(newColData) <- sample_names
# colData(scp) <- newColData

## Fix cell type names
scp$Celltype <- sub("_t", "", scp$Celltype)
scp <- scp[, scp$Celltype == "Melanoma" | scp$Celltype == "U-937"]
scp$SampleType <- scp$Celltype

original_mela <- assay(scp[, scp$SampleType == "Melanoma"])
original_U937 <- assay(scp[, scp$SampleType == "U-937"])

original_mela_cor_pear <- compCor(original_mela, "pearson")
original_U937_cor_pear <- compCor(original_U937, "pearson")
original_mela_cor_spear <- compCor(original_mela, "spearman")
original_U937_cor_spear <- compCor(original_U937, "spearman")

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/derks2022_corrected.rds")
scplainer <- scplainer[, colData(scplainer)$Real_single_cell]
scplainer <- scplainer[, scplainer$Celltype == "Melanoma" | scplainer$Celltype == "U-937"]
scplainer$SampleType <- scplainer$Celltype

scplainer_mela <- scplainer[, scplainer$SampleType == "Melanoma"]
scplainer_U937 <- scplainer[, scplainer$SampleType == "U-937"]

## Correlation matrices with missing values
scplmis_mela_cor_pear <- cor(t(assay(scplainer_mela)),
                         method =  "pearson", use = "pairwise.complete.obs")
scplmis_U937_cor_pear <- cor(t(assay(scplainer_U937)),
                         method = "pearson", use = "pairwise.complete.obs")
scplmis_mela_cor_spear <- cor(t(assay(scplainer_mela)),
                          method = "spearman", use = "pairwise.complete.obs")
scplmis_U937_cor_spear <- cor(t(assay(scplainer_U937)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_mela_cor_pear <- compCor(assay(scplainer_mela), "pearson", pNA = 0.618)
scpl_U937_cor_pear <- compCor(assay(scplainer_U937), "pearson", pNA = 0.568)
scpl_mela_cor_spear <- compCor(assay(scplainer_mela), "spearman", pNA = 0.618)
scpl_U937_cor_spear <- compCor(assay(scplainer_U937), "spearman", pNA = 0.568)

## Remove filtered proteins in previous step from quantitative matrix
scpl_mela <- scplainer_mela[rownames(scpl_mela_cor_pear), ]
scpl_U937 <- scplainer_U937[rownames(scpl_U937_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_mela_imp <- assay(impute(scpl_mela, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_U937_imp <- assay(impute(scpl_U937, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/derks2022_corrected.rds")
omicsGMF$SampleType <- omicsGMF$Celltype
omicsGMF <- omicsGMF[, omicsGMF$SampleType == "Melanoma" | omicsGMF$SampleType == "U-937"]

omicsGMF_mela <- omicsGMF[, omicsGMF$SampleType == "Melanoma"]
omicsGMF_U937 <- omicsGMF[, omicsGMF$SampleType == "U-937"]

## Correlation matrices with missing values
omicsmis_mela_cor_pear <- cor(t(assay(omicsGMF_mela)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_U937_cor_pear <- cor(t(assay(omicsGMF_U937)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_mela_cor_spear <- cor(t(assay(omicsGMF_mela)),
                          method = "spearman", use = "pairwise.complete.obs")
omicsmis_U937_cor_spear <- cor(t(assay(omicsGMF_U937)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
omics_mela_cor_pear <- compCor(assay(omicsGMF_mela), "pearson", pNA = 0.618)
omics_U937_cor_pear <- compCor(assay(omicsGMF_U937), "pearson", pNA = 0.568)
omics_mela_cor_spear <- compCor(assay(omicsGMF_mela), "spearman", pNA = 0.618)
omics_U937_cor_spear <- compCor(assay(omicsGMF_U937), "spearman", pNA = 0.568)

## Remove filtered proteins in previous step from quantitative matrix
omics_mela <- omicsGMF_mela[rownames(omics_mela_cor_pear), ]
omics_U937 <- omicsGMF_U937[rownames(omics_U937_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
omics_mela_imp <- assay(impute(omics_mela, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_U937_imp <- assay(impute(omics_U937, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(mela = list(cor_p = ref_mela_cor_pear,
                        cor_s = ref_mela_cor_spear,
                        quant = ref_mela_imp),
            U937 = list(cor_p = ref_U937_cor_pear,
                        cor_s = ref_U937_cor_spear,
                        quant = ref_U937_imp))

original <- list(mela = list(cor_p = original_mela_cor_pear,
                             cor_s = original_mela_cor_spear,
                             quant = original_mela),
                 U937 = list(cor_p = original_U937_cor_pear,
                             cor_s = original_U937_cor_spear,
                             quant = original_U937))

scplainer <- list(mela = list(cor_p = scpl_mela_cor_pear,
                              cor_s = scpl_mela_cor_spear,
                              quant = scpl_mela_imp),
                  U937 = list(cor_p = scpl_U937_cor_pear,
                              cor_s = scpl_U937_cor_spear,
                              quant = scpl_U937_imp))
scplainer_mis <- list(mela = list(cor_p = scplmis_mela_cor_pear,
                                  cor_s = scplmis_mela_cor_spear,
                                  quant = assay(scplainer_mela)),
                      U937 = list(cor_p = scplmis_U937_cor_pear,
                                  cor_s = scplmis_U937_cor_spear,
                                  quant = assay(scplainer_U937)))

omicsGMF <- list(mela = list(cor_p = omics_mela_cor_pear,
                             cor_s = omics_mela_cor_spear,
                             quant = omics_mela_imp),
                 U937 = list(cor_p = omics_U937_cor_pear,
                             cor_s = omics_U937_cor_spear,
                             quant = omics_U937_imp))
omicsGMFmis <- list(mela = list(cor_p = omicsmis_mela_cor_pear,
                                cor_s = omicsmis_mela_cor_spear,
                                quant = assay(omicsGMF_mela)),
                    U937 = list(cor_p = omicsmis_U937_cor_pear,
                                cor_s = omicsmis_U937_cor_spear,
                                quant = assay(omicsGMF_U937)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/derks2021.rds", compress = "xz")

