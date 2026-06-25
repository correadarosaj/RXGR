#' RXGR: R-native eXploring Genomic Relations (OpenXGR-compatible enrichment)
#'
#' A self-contained, pure-R reimplementation of the enrichment-analysis pipeline
#' behind the OpenXGR web server. The core workflow mirrors OpenXGR's:
#' [oRDS()] loads a gene-set collection, [oSEA()] performs Fisher's-exact set
#' enrichment analysis (returning the same statistics: z-score, odds ratio with
#' 95% CI, and FDR), [oSEAextract()] flattens the results, and [oSEAdotplot()] /
#' [oSEAforest()] render the same figures. [rxgr_enrichment()] ties it together.
#'
#' @keywords internal
#' @importFrom ggplot2 ggplot aes geom_point geom_pointrange geom_hline
#'   geom_vline scale_colour_manual scale_colour_gradientn scale_size_continuous
#'   labs theme_bw theme element_blank ggsave
#' @importFrom ggplot2 .data
#' @importFrom grDevices colorRampPalette rainbow
#' @importFrom stats fisher.test p.adjust quantile
#' @importFrom utils head download.file write.table
"_PACKAGE"
