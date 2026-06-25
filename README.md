# RXGR

**R-native eXploring Genomic Relations — OpenXGR-compatible enrichment analysis, entirely in R.**

RXGR is a self-contained R package that reproduces the **enrichment-analysis**
pipeline of the [OpenXGR](https://www.openxgr.org) web server. The original
OpenXGR is a Perl/Mojolicious web application that shells out to R; RXGR packages
the underlying R logic into an installable package so you can run the same
analysis — with the **same statistics** and the **same figures** — directly from
R, with no web server.

Given a gene list and a gene-set collection (an ontology, pathway database, or
your own sets), RXGR performs **Fisher's-exact set enrichment analysis** and
returns, for every enriched term:

| Statistic | Definition (identical to OpenXGR) |
|-----------|-----------------------------------|
| `pvalue`  | `fisher.test(cTab, alternative = "greater")` (one-tailed) |
| `zscore`  | `(X − K·M/N) / sqrt(K·M/N · (N−M)/N · (N−K)/(N−1))` |
| `fc`      | fold change `X / (K·M/N)` |
| `or`, `CIl`, `CIu` | odds ratio + 95% CI from two-sided `fisher.test` |
| `adjp`    | FDR via Benjamini–Hochberg |

where for each term `X` = overlap, `K` = query genes in the universe, `M` = term
size, `N` = universe size, and `cTab = matrix(c(X, K−X, M−X, N−M−K+X), nrow = 2)`.

## Figures

The same two figures OpenXGR renders for an enrichment run:

| Dotplot | Forest plot |
|---|---|
| ![dotplot](man/figures/example_dotplot.png) | ![forest](man/figures/example_forest.png) |

* **Dotplot** — each term placed by enrichment z-score (x) and `−log10(FDR)` (y),
  dot size = number of overlapping genes, dark-green dots pass FDR < 0.05, the
  top-5 terms labelled.
* **Forest plot** — `log2(odds ratio)` with 95% CI range per term, coloured by
  `−log10(FDR)` (the `spectral.top` map), sized by overlap, ordered by odds ratio.

## Installation

```r
# install.packages("remotes")
remotes::install_github("correadarosaj/RXGR")
```

## Quick start

```r
library(RXGR)

# A query gene list (here, the bundled example)
genes <- readLines(system.file("extdata", "eg_EAgene.txt", package = "RXGR"))

# One call: run enrichment, render both figures, optionally write all outputs
res <- rxgr_enrichment(
  genes,
  set        = NULL,            # NULL -> bundled toy gene sets (offline demo)
  FDR.cutoff = 0.05,
  output.dir = "rxgr_output"    # writes .txt/.xlsx tables + .pdf/.png figures
)

res$table       # enriched-terms data frame (OpenXGR columns)
res$dotplot     # ggplot object
res$forest      # ggplot object
```

### Step by step (the OpenXGR `o*` functions)

RXGR keeps OpenXGR's function names so existing OpenXGR R snippets work:

```r
set        <- oRDS("org.Hs.egKEGG")          # load a real ontology (downloads .RDS)
eset       <- oSEA(genes, set, test = "fisher", min.overlap = 3)
results    <- oSEAextract(eset, sortBy = "adjp")
gp_dot     <- oSEAdotplot(eset, FDR.cutoff = 0.05, label.top = 5,
                          colors = c("#95c11f", "#026634"))
gp_forest  <- oSEAforest(eset, top = 10, colormap = "spectral.top", sortBy = "or")
```

## Gene sets

* **Bring your own:** pass `oSEA()` a named `list` of gene-symbol vectors.
* **Use a real ontology:** `oRDS("org.Hs.egKEGG")`, `oRDS("org.Hs.egGOBP")`, etc.
  download the same pre-built annotation objects OpenXGR uses, from
  `http://www.comptransmed.pro/bigdata_openxgr` (override with `placeholder=`,
  e.g. a local directory of `.RDS` files). Available collections include GO
  (BP/MF/CC), KEGG, and others — the same set offered by the OpenXGR server.
* **Offline demo:** the bundled `RXGR_example_set` lets every example and test
  run without a network.

## Relationship to OpenXGR

RXGR is an independent, pure-R reimplementation of the **enrichment** portion of
OpenXGR (the `EAgene` analysis), derived from the public OpenXGR source
([hfang-bristol/OpenXGR-site](https://github.com/hfang-bristol/OpenXGR-site)) and
the `o`-prefixed function library it calls. It does not include the web server,
the SNP/region-to-gene linking, or the similarity-analysis modules. Credit for
the original method and data belongs to Hai Fang and colleagues.

## License

GPL-2 (matching the upstream XGR/OpenXGR licensing).
