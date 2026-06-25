# RXGR 0.1.0

* Initial release.
* Pure-R reimplementation of the OpenXGR enrichment-analysis pipeline:
  * `oSEA()` — Fisher's-exact set enrichment analysis with OpenXGR-identical
    statistics (z-score, fold change, odds ratio + 95% CI, BH FDR).
  * `oSEAextract()` — flat results table.
  * `oSEAdotplot()` / `oSEAforest()` — the OpenXGR enrichment dotplot and forest
    plot.
  * `oColormap()` — colour maps including the `spectral.top` map.
  * `oRDS()` — load OpenXGR `.RDS` gene-set collections (local or remote).
  * `rxgr_enrichment()` — one-call wrapper that runs the workflow and writes the
    same table (`.txt`/`.xlsx`) and figure (`.pdf`/`.png`) outputs as OpenXGR.
* Bundled `RXGR_example_set` and example gene list for offline use.
