#' Enrichment forest plot (OpenXGR format)
#'
#' Reproduces the OpenXGR enrichment forest plot: each enriched term is drawn as
#' a point on the `log2(odds ratio)` axis with a horizontal range giving the
#' 95% confidence interval (`log2(CIl)`..`log2(CIu)`). Points are coloured by
#' significance `-log10(FDR)` using the `spectral.top` colour map, and sized by
#' the number of overlapping genes. Terms are ordered by odds ratio.
#'
#' @param obj an `eSET` from [oSEA()], or a data frame from [oSEAextract()]
#'   (must contain `or`, `CIl`, `CIu`, `adjp`, `nO`, `name`).
#' @param top keep the top-N terms by odds ratio (after filtering to
#'   `adjp < adjp.cutoff`). Default `10`.
#' @param adjp.cutoff FDR threshold for inclusion. Default `0.05`.
#' @param colormap colour map name passed to [oColormap()]. Default
#'   `"spectral.top"` (as used by OpenXGR).
#' @param color.title legend title for the colour scale. Default
#'   `expression(-log[10]("FDR"))`.
#' @param zlim length-2 numeric limits for the colour scale, or `NULL` to auto.
#' @param shape plotting shape. Default `18` (filled diamond).
#' @param size.title legend title for point size. Default `"Number\nof genes"`.
#' @param wrap.width wrap term labels to this width (characters), or `NULL`.
#'   Default `50`.
#' @param legend.direction `"auto"`, `"horizontal"`, or `"vertical"`.
#' @param sortBy `"or"` (default) to order terms by odds ratio, or `"none"`.
#' @return A `ggplot` object.
#' @examples
#' data(RXGR_example_set)
#' query <- readLines(system.file("extdata", "eg_EAgene.txt", package = "RXGR"))
#' eset <- oSEA(query, RXGR_example_set, min.overlap = 2, size.range = c(3, 2000))
#' oSEAforest(eset)
#' @export
oSEAforest <- function(obj, top = 10, adjp.cutoff = 0.05,
                       colormap = "spectral.top",
                       color.title = expression(-log[10]("FDR")),
                       zlim = NULL, shape = 18,
                       size.title = "Number\nof genes",
                       wrap.width = 50,
                       legend.direction = c("vertical", "horizontal", "auto"),
                       sortBy = c("or", "none")) {
  legend.direction <- match.arg(legend.direction)
  sortBy <- match.arg(sortBy)
  df <- .rxgr_as_df(obj)
  if (!all(c("or", "CIl", "CIu") %in% names(df))) {
    stop("Forest plot requires columns or/CIl/CIu.")
  }

  df <- df[is.finite(df$or) & df$or > 0 & is.finite(df$CIl) & df$CIl > 0 &
             is.finite(df$CIu) & df$CIu > 0, , drop = FALSE]
  df <- df[df$adjp < adjp.cutoff, , drop = FALSE]
  if (nrow(df) == 0L) stop("No enriched terms pass adjp.cutoff for the forest plot.")

  # Top-N by odds ratio
  df <- df[order(-df$or), , drop = FALSE]
  if (!is.null(top) && nrow(df) > top) df <- df[seq_len(top), , drop = FALSE]

  # Optional label wrapping
  labels <- as.character(df$name)
  if (!is.null(wrap.width)) {
    labels <- vapply(labels, function(s)
      paste(strwrap(s, width = wrap.width), collapse = "\n"), character(1))
  }
  df$name <- labels

  # Factor order so highest OR sits at the top
  if (sortBy == "or") {
    df <- df[order(df$or), , drop = FALSE]
    df$name <- factor(df$name, levels = df$name)
  } else {
    df$name <- factor(df$name, levels = rev(df$name))
  }

  df$color <- -log10(df$adjp)
  df$size <- df$nO
  if (is.null(zlim)) zlim <- c(0, max(df$color, na.rm = TRUE))

  pal <- oColormap(colormap)(64)

  legdir <- if (legend.direction == "auto") "vertical" else legend.direction

  gp <- ggplot2::ggplot(df, ggplot2::aes(y = .data$name, x = log2(.data$or),
                                         xmin = log2(.data$CIl),
                                         xmax = log2(.data$CIu),
                                         colour = .data$color)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
    ggplot2::geom_pointrange(ggplot2::aes(size = .data$size), shape = shape) +
    ggplot2::scale_colour_gradientn(colours = pal, limits = zlim, name = color.title) +
    ggplot2::scale_size_continuous(range = c(0.3, 1.1), name = size.title) +
    ggplot2::labs(x = expression(log[2]("odds ratio")), y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.direction = legdir,
      legend.box = legdir
    )
  gp
}
