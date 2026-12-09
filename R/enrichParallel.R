#' @title GO Enrichment Analysis Wrapper for Protein Modules
#'
#' @description
#' A wrapper around [enrichGOlight()] that performs GO enrichment analysis on a
#' given gene module and returns only the IDs of significantly enriched GO terms.
#'
#' @param module A character vector of gene identifiers representing a module
#' or gene cluster to test for enrichment.
#' @param DATA A list-like object containing GO annotation mappings
#' (e.g. `EXTID2PATHID`, `PATHID2EXTID`, and `PATHID2NAME`).
#' @param universe Optional character vector of background proteins to use for
#' enrichment. If missing, defaults to all genes in `GO_DATA`.
#' @param pvalueCutoff Numeric; significance threshold for enrichment p-values.
#' Default is `0.01`.
#'
#' @details
#' This helper function calls [enrichGOlight()] internally using the preloaded
#' `GO_DATA` and `universe` objects available in the package environment.
#' It is intended as a convenience function for quick screening of enriched
#' GO terms associated with a given gene module.
#'
#' @return
#' A character vector of GO term IDs that are significantly enriched
#' (i.e. those passing the `pvalueCutoff` threshold).
#'
#' @examples
#' set.seed(123)
#'
#' ## Generate a synthetic GO_DATA object
#' goids <- paste0("GO:00", 1:20)
#' terms <- paste0("Term", 1:20)
#' go2name <- terms
#' names(go2name) <- goids
#' go2ont <- rep(c("BP", "MF", "CC", "BP"), 10)
#' names(go2ont) <- goids
#' prots <- paste0("P", 1:2000)
#' PATHID2EXTID <- lapply(go2name, function(x) sample(prots, sample(20:50, 1)))
#' long <- data.frame(go = rep(names(PATHID2EXTID), lengths(PATHID2EXTID)),
#'                    prots = unlist(PATHID2EXTID, use.names = FALSE))
#' GO_DATA <- new.env(parent = emptyenv())
#' GO_DATA$PATHID2EXTID <- PATHID2EXTID
#' GO_DATA$EXTID2PATHID <- split(long$go, long$prots)
#' GO_DATA$PATHID2NAME <- go2name
#' GO_DATA$GO2ONT <- go2ont
#'
#' ## Lets say we detected 1500 proteins out of 2000, let that be background.
#' universe <- sample(prots, 1500)
#'
#' ## Lets generate a module with first term and random proteins, first term
#' ## should be enriched.
#' module_prots <- c(GO_DATA$PATHID2EXTID[[1]], sample(universe, 10))
#'
#' res <- enrichParallel(module_prots, GO_DATA, universe)
#' print(res) ## Output only first term as enriched.
#'
#' @export

enrichParallel <- function(module, DATA, universe, pvalueCutoff = 0.01) {
  enrichGOlight(module, DATA, universe = universe, pvalueCutoff = pvalueCutoff)$ID
}
