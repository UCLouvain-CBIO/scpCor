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
#' \dontrun{
#' # Example usage:
#' module_genes <- c("GeneA", "GeneB", "GeneC")
#' enriched_terms <- enrich_combined(module_genes)
#' print(enriched_terms)
#' }
#'
#' @export
#'

enrichParallel <- function(module, DATA, universe, pvalueCutoff = 0.01) {
  enrichGOlight(module, DATA, universe = universe, pvalueCutoff = pvalueCutoff)$ID
}
