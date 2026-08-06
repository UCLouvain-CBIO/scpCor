#' @title Subset a GO Data Object for Enrichment Analysis
#'
#' @description
#' Loads a Gene Ontology (GO) data object from an `.rds` file and filters it to
#' include only terms and proteins present in the specified protein universe.
#' This function is typically used before running [enrichGOlight()] or similar
#' enrichment functions.
#'
#' @param path_to_GO Character string specifying the path to an `.rds` file
#' containing an GO data object (e.g. generated from `clusterProfiler`).
#' @param universe Character string or vector defining the protein universe.
#' If a single string is provided, it should contain protein IDs. These proteins
#' will be used to subset the GO mappings.
#'
#' @details
#' The input GO object should contain the following components:
#' \itemize{
#'   \item `EXTID2PATHID` - mapping from gene IDs to GO term IDs.
#'   \item `PATHID2EXTID` - inverse mapping from GO terms to associated proteins.
#'   \item `PATHID2NAME` - mapping from GO term IDs to term names.
#'   \item `GO2ONT` - mapping of GO term IDs to ontology categories
#'     (`"BP"`, `"MF"`, `"CC"`).
#' }
#'
#' The function subsets these mappings based on the provided universe,
#' ensuring that only present terms and proteins are retained. It returns
#' a modified `DATA` object suitable for use in enrichment analysis.
#'
#' @return
#' A filtered `DATA` object (list) containing updated mappings for:
#' \itemize{
#'   \item `EXTID2PATHID`
#'   \item `PATHID2EXTID`
#'   \item `PATHID2NAME`
#'   \item `GO2ONT`
#' }
#'
#' @export
#'

prepareGO <- function(path_to_GO, universe) {
  DATA <- readRDS(path_to_GO)
  universe <- unlist(strsplit(universe, ";"))
  EXTID2PATHID <- DATA$EXTID2PATHID
  EXTID2PATHID <- EXTID2PATHID[universe]
  EXTID2PATHID[is.na(names(EXTID2PATHID))] <- NULL
  terms <- unique(unlist(DATA$EXTID2PATHID[universe]))
  GO2ONT <- DATA$GO2ONT[terms]
  PATHID2EXTID <- DATA$PATHID2EXTID[terms]
  PATHID2EXTID <- lapply(PATHID2EXTID, function(x) {x[x %in% universe]})
  PATHID2NAME <- DATA$PATHID2NAME[terms]
  DATA$EXTID2PATHID <- EXTID2PATHID
  DATA$GO2ONT <- GO2ONT
  DATA$PATHID2EXTID <- PATHID2EXTID
  DATA$PATHID2NAME <- PATHID2NAME
  return(DATA)
}

