# Build the bundled toy gene-set collection `RXGR_example_set`.
# Deterministic (seeded) so the package data is reproducible.
#
# Run from the package root with:  Rscript data-raw/make_example_set.R

set.seed(1)

query <- readLines("inst/extdata/eg_EAgene.txt", warn = FALSE)
query <- trimws(query); query <- unique(query[nzchar(query)])

# Filler "background" genes so the universe is larger than the query and Fisher
# tests have signal. Names are clearly synthetic.
fillers <- sprintf("BG%04d", seq_len(1200))

make_term <- function(from_query, n_query, n_filler) {
  c(sample(from_query, min(n_query, length(from_query))),
    sample(fillers, n_filler))
}

sets <- list()

# Enriched terms: rich in query genes (small filler component) -> significant.
sets[["Immune & inflammatory response"]]      <- make_term(query, 30, 10)
sets[["Longevity regulating pathway"]]        <- make_term(query, 26, 12)
sets[["Cytokine signaling"]]                  <- make_term(query, 22, 14)
sets[["DNA damage response"]]                 <- make_term(query, 18, 18)
sets[["Apoptotic process"]]                   <- make_term(query, 16, 20)
sets[["Cellular senescence"]]                 <- make_term(query, 14, 26)

# Background terms: mostly filler, little query overlap -> not significant.
for (i in seq_len(14)) {
  sets[[sprintf("Background module %02d", i)]] <-
    c(sample(query, 2), sample(fillers, sample(40:120, 1)))
}

RXGR_example_set <- lapply(sets, unique)

dir.create("data", showWarnings = FALSE)
save(RXGR_example_set, file = "data/RXGR_example_set.rda", compress = "xz")
cat(sprintf("Wrote data/RXGR_example_set.rda: %d terms, %d unique genes\n",
            length(RXGR_example_set),
            length(unique(unlist(RXGR_example_set)))))
