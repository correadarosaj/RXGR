#' Bundled example gene-set collection
#'
#' A small, self-contained gene-set collection used by the examples and tests so
#' that RXGR runs out of the box without any network download. It is a named
#' `list` of character vectors (gene symbols), one element per "term", built
#' around the genes in the bundled example query
#' (`system.file("extdata", "eg_EAgene.txt", package = "RXGR")`). Several terms
#' are deliberately enriched for the example query so the dotplot and forest
#' plot show signal; the remainder act as background.
#'
#' This is a toy collection for demonstration only. For real analyses, load a
#' genuine ontology with [oRDS()] (e.g. `oRDS("org.Hs.egKEGG")`) or supply your
#' own gene sets to [oSEA()].
#'
#' @format A named `list` of character vectors of gene symbols.
#' @seealso [oSEA()], [oRDS()]
"RXGR_example_set"
