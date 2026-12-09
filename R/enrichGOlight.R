#' @title GO Enrichment Analysis Using Pre-processed GO_DATA Objects
#'
#' @description
#' Performs Gene Ontology (GO) enrichment analysis on a given set of genes
#' using a pre-processed `GO_DATA` object. This is a faster version of
#' `clusterProfiler::enrichGO()` that supports pre-loaded annotation data.
#'
#' @param gene A character vector of gene identifiers to test for enrichment.
#' @param GO_DATA A list-like object containing GO annotation mappings
#' (e.g. `EXTID2PATHID`, `PATHID2EXTID`, and `PATHID2NAME`).
#' @param ont Character string specifying ontology type. One of `"BP"`, `"MF"`,
#' `"CC"`, or `"ALL"`. Default is `"ALL"`.
#' @param pvalueCutoff Numeric value specifying the significance threshold for
#' p-values. Default is `0.05`.
#' @param pAdjustMethod Method for multiple testing correction.
#' Default is `"BH"`. See [p.adjust()] for available options.
#' @param universe Optional character vector of background proteins to use for
#' enrichment. If missing, defaults to all genes in `GO_DATA`.
#' @param qvalueCutoff Numeric value for q-value significance threshold.
#' Default is `0.2`.
#' @param minGSSize Minimum size of gene sets to test. Default is `10`.
#' @param maxGSSize Maximum size of gene sets to test. Default is `500`.
#' @param readable Logical; if `TRUE`, convert gene IDs to gene symbols if
#' available. Default is `FALSE`.
#' @param pool Logical; if `TRUE`, pool results across ontologies when
#' `ont = "ALL"`. Default is `FALSE`.
#'
#' @details
#' This function is designed for use with pre-processed GO data objects, which
#' improve performance for repeated enrichment analyses. It performs enrichment
#' via a hypergeometric test and returns an `enrichResult` object.
#'
#' Internally, the function uses helper functions such as `enricher_internal()`
#' and `get_enriched()` to filter and format results.
#'
#' @return
#' An object of class `"enrichResult"` containing:
#' \itemize{
#'   \item `result` — a data frame with enriched GO terms and statistics
#'   \item `pvalueCutoff`, `qvalueCutoff`, and other parameters
#'   \item `geneSets` — list of GO term → gene associations
#' }
#' Returns `NULL` if no enrichment is found.
#'
#' @seealso
#' [clusterProfiler::enrichGO()]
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
#' res <- enrichGOlight(module_prots, GO_DATA, universe)
#' print(res) ## Prints enrichment results, only first term enriched.
#'
#' @importFrom magrittr %>%
#' @importFrom methods new
#' @importClassesFrom enrichit enrichResult
#' @importFrom stats phyper p.adjust
#' @importFrom qvalue qvalue
#' @export
#'

enrichGOlight <- function (gene, GO_DATA, universe, ont = "ALL", pvalueCutoff = 0.05,
                       pAdjustMethod = "BH", qvalueCutoff = 0.2, minGSSize = 10,
                       maxGSSize = 500, readable = FALSE, pool = FALSE) {
  ont <- ont %>% toupper
  ont <- match.arg(ont, c("BP", "MF", "CC", "ALL"))
  # GO_DATA <- get_GO_data(OrgDb, ont, keyType)
  if (missing(universe))
    universe <- NULL
  if (ont == "ALL" && !pool) {
    lres <- lapply(c("BP", "CC", "MF"), function(ont) suppressMessages(enrichGOlight(gene = gene,
                                                                                 GO_DATA = GO_DATA,
                                                                                 ont = ont,
                                                                                 pvalueCutoff = pvalueCutoff,
                                                                                 pAdjustMethod = pAdjustMethod,
                                                                                 universe = universe)))
    lres <- lres[!vapply(lres, is.null, logical(1))]
    if (length(lres) == 0)
      return(NULL)
    df <- do.call("rbind", lapply(lres, as.data.frame))
    geneSets <- lres[[1]]@geneSets
    if (length(lres) > 1) {
      for (i in 2:length(lres)) {
        geneSets <- append(geneSets, lres[[i]]@geneSets)
      }
    }
    res <- lres[[1]]
    res@result <- df
    res@geneSets <- geneSets
  }
  else {
    ## Subset GO_DATA by ont type
    GO_DATA_ <- as.environment(as.list(GO_DATA, all.names=TRUE)) ## Deep copy
    ont <- GO_DATA_$GO2ONT == ont
    terms <- names(ont[ont])

    GO_DATA_$EXTID2PATHID <- lapply(GO_DATA_$EXTID2PATHID, function(x) x[x %in% terms])
    GO_DATA_$PATHID2EXTID <- GO_DATA_$PATHID2EXTID[names(GO_DATA_$PATHID2EXTID) %in% terms]
    GO_DATA_$PATHID2NAME <- GO_DATA_$PATHID2NAME[names(GO_DATA_$PATHID2NAME) %in% terms]

    res <- enricher_internal(gene, pvalueCutoff = pvalueCutoff,
                             pAdjustMethod = pAdjustMethod, universe = universe,
                             qvalueCutoff = qvalueCutoff, minGSSize = minGSSize,
                             maxGSSize = maxGSSize, USER_DATA = GO_DATA_)
    if (is.null(res))
      return(res)
  }
  # if (keyType == "SYMBOL") {
  #   res@readable <- TRUE
  # }
  # res@keytype <- keyType
  # res@organism <- get_organism(OrgDb)
  # if (readable) {
  #   res <- setReadable(res, OrgDb)
  # }
  # res@ontology <- ont
  # if (ont == "ALL") {
  #   res <- add_GO_Ontology(res, GO_DATA)
  # }
  return(res)
}

## HELPER FUNCTIONS

enricher_internal <- function(gene,
                              pvalueCutoff,
                              pAdjustMethod="BH",
                              universe = NULL,
                              minGSSize=10,
                              maxGSSize=500,
                              qvalueCutoff=0.2,
                              USER_DATA){

  ## query external ID to Term ID
  gene <- as.character(unique(gene))
  qExtID2TermID <- EXTID2TERMID(gene, USER_DATA)
  qTermID <- unlist(qExtID2TermID)
  if (is.null(qTermID)) {
    message("--> No gene can be mapped....")

    p2e <- get("PATHID2EXTID", envir=USER_DATA)
    sg <- unlist(p2e[1:10])
    sg <- sample(sg, min(length(sg), 6))
    message("--> Expected input gene ID: ", paste0(sg, collapse=','))

    message("--> return NULL...")
    return(NULL)
  }

  ## Term ID -- query external ID association list.
  qExtID2TermID.df <- data.frame(extID=rep(names(qExtID2TermID),
                                           times=lapply(qExtID2TermID, length)),
                                 termID=qTermID)
  qExtID2TermID.df <- unique(qExtID2TermID.df)

  qTermID2ExtID <- with(qExtID2TermID.df,
                        split(as.character(extID), as.character(termID)))

  extID <- ALLEXTID(USER_DATA)
  if (missing(universe))
    universe <- NULL
  if(!is.null(universe)) {
    if (is.character(universe)) {
      extID <- intersect(extID, universe)
    } else {
      ## https://github.com/YuLab-SMU/clusterProfiler/issues/217
      message("`universe` is not in character and will be ignored...")
    }
  }

  qTermID2ExtID <- lapply(qTermID2ExtID, intersect, extID)

  ## Term ID annotate query external ID
  qTermID <- unique(names(qTermID2ExtID))


  termID2ExtID <- TERMID2EXTID(qTermID, USER_DATA)
  termID2ExtID <- lapply(termID2ExtID, intersect, extID)

  geneSets <- termID2ExtID

  idx <- get_geneSet_index(termID2ExtID, minGSSize, maxGSSize)

  if (sum(idx) == 0) {
    msg <- paste("No gene set have size >", minGSSize, "...")
    message(msg)
    message("--> return NULL...")
    return (NULL)
  }

  termID2ExtID <- termID2ExtID[idx]
  qTermID2ExtID <- qTermID2ExtID[idx]
  qTermID <- unique(names(qTermID2ExtID))

  ## prepare parameter for hypergeometric test
  k <- sapply(qTermID2ExtID, length)
  k <- k[qTermID]
  M <- sapply(termID2ExtID, length)
  M <- M[qTermID]

  N <- rep(length(extID), length(M))
  ## n <- rep(length(gene), length(M)) ## those genes that have no annotation should drop.
  n <- rep(length(qExtID2TermID), length(M))
  args.df <- data.frame(numWdrawn=k-1, ## White balls drawn
                        numW=M,        ## White balls
                        numB=N-M,      ## Black balls
                        numDrawn=n)    ## balls drawn


  ## calcute pvalues based on hypergeometric model
  pvalues <- apply(args.df, 1, function(n)
    phyper(n[1], n[2], n[3], n[4], lower.tail=FALSE)
  )

  ## gene ratio and background ratio
  GeneRatio <- apply(data.frame(a=k, b=n), 1, function(x)
    paste(x[1], "/", x[2], sep="", collapse="")
  )
  BgRatio <- apply(data.frame(a=M, b=N), 1, function(x)
    paste(x[1], "/", x[2], sep="", collapse="")
  )


  Over <- data.frame(ID = as.character(qTermID),
                     GeneRatio = GeneRatio,
                     BgRatio = BgRatio,
                     pvalue = pvalues,
                     stringsAsFactors = FALSE)

  p.adj <- p.adjust(Over$pvalue, method=pAdjustMethod)
  qobj <- tryCatch(qvalue(p=Over$pvalue, lambda=0.05, pi0.method="bootstrap"), error=function(e) NULL)

  if (inherits(qobj, "qvalue")) {
    qvalues <- qobj$qvalues
  } else {
    qvalues <- NA
  }

  geneID <- sapply(qTermID2ExtID, function(i) paste(i, collapse="/"))
  geneID <- geneID[qTermID]
  Over <- data.frame(Over,
                     p.adjust = p.adj,
                     qvalue = qvalues,
                     geneID = geneID,
                     Count = k,
                     stringsAsFactors = FALSE)

  Description <- TERM2NAME(qTermID, USER_DATA)

  if (length(qTermID) != length(Description)) {
    idx <- qTermID %in% names(Description)
    Over <- Over[idx,]
  }
  Over$Description <- Description
  nc <- ncol(Over)
  Over <- Over[, c(1,nc, 2:(nc-1))]


  Over <- Over[order(pvalues),]


  Over$ID <- as.character(Over$ID)
  Over$Description <- as.character(Over$Description)

  row.names(Over) <- as.character(Over$ID)

  x <- new("enrichResult",
           result         = Over,
           pvalueCutoff   = pvalueCutoff,
           pAdjustMethod  = pAdjustMethod,
           qvalueCutoff   = qvalueCutoff,
           gene           = as.character(gene),
           universe       = extID,
           geneSets       = geneSets,
           organism       = "UNKNOWN",
           keytype        = "UNKNOWN",
           ontology       = "UNKNOWN",
           readable       = FALSE
  )
  return (x)
}


get_enriched <- function(object) {

  Over <- object@result

  pvalueCutoff <- object@pvalueCutoff
  if (length(pvalueCutoff) != 0) {
    ## if groupGO result, numeric(0)
    Over <- Over[ Over$pvalue <= pvalueCutoff, ]
    Over <- Over[ Over$p.adjust <= pvalueCutoff, ]
  }

  qvalueCutoff <- object@qvalueCutoff
  if (length(qvalueCutoff) != 0) {
    if (! any(is.na(Over$qvalue))) {
      if (length(qvalueCutoff) > 0)
        Over <- Over[ Over$qvalue <= qvalueCutoff, ]
    }
  }

  object@result <- Over
  return(object)
}


EXTID2TERMID <- function(gene, USER_DATA) {
  EXTID2PATHID <- get("EXTID2PATHID", envir = USER_DATA)

  qExtID2Path <- EXTID2PATHID[gene]
  len <- sapply(qExtID2Path, length)
  notZero.idx <- len != 0
  qExtID2Path <- qExtID2Path[notZero.idx]

  return(qExtID2Path)
}

ALLEXTID <- function(USER_DATA) {
  PATHID2EXTID <- get("PATHID2EXTID", envir = USER_DATA)
  res <- unique(unlist(PATHID2EXTID))
  return(res)
}


TERMID2EXTID <- function(term, USER_DATA) {
  PATHID2EXTID <- get("PATHID2EXTID", envir = USER_DATA)
  res <- PATHID2EXTID[term]
  return(res)
}

TERM2NAME <- function(term, USER_DATA) {
  PATHID2NAME <- get("PATHID2NAME", envir = USER_DATA)
  #if (is.null(PATHID2NAME) || is.na(PATHID2NAME)) {
  if (is.null(PATHID2NAME) || all(is.na(PATHID2NAME))) {
    return(as.character(term))
  }
  return(PATHID2NAME[term])
}

get_geneSet_index <- function(geneSets, minGSSize, maxGSSize) {
  if (is.na(minGSSize) || is.null(minGSSize))
    minGSSize <- 1
  if (is.na(maxGSSize) || is.null(maxGSSize))
    maxGSSize <- Inf #.Machine$integer.max

  ## index of geneSets in used.
  ## logical
  geneSet_size <- sapply(geneSets, length)
  idx <-  minGSSize <= geneSet_size & geneSet_size <= maxGSSize
  return(idx)
}

