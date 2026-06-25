test_that("oSEA reproduces OpenXGR statistics exactly", {
  # A controlled gene set where we can hand-compute the 2x2 statistics.
  universe <- paste0("G", 1:100)
  query    <- paste0("G", 1:20)          # K candidates
  termA    <- paste0("G", 1:15)          # M = 15, overlap X = 15
  termB    <- paste0("G", 11:40)         # M = 30, overlap X = 10
  set <- list(TermA = termA, TermB = termB)

  eset <- oSEA(query, set, background = universe,
               size.range = c(1, 100), min.overlap = 1, verbose = FALSE)
  info <- eset$info
  rownames(info) <- info$id

  N <- 100; K <- 20
  for (id in c("TermA", "TermB")) {
    M <- info[id, "nA"]; X <- info[id, "nO"]
    cTab <- matrix(c(X, K - X, M - X, N - M - K + X), nrow = 2)
    expect_equal(info[id, "pvalue"],
                 signif(fisher.test(cTab, alternative = "greater")$p.value, 2))
    ft <- fisher.test(cTab)
    expect_equal(info[id, "or"],  signif(unname(ft$estimate), 3))
    expect_equal(info[id, "CIl"], signif(ft$conf.int[1], 3))
    expect_equal(info[id, "CIu"], signif(ft$conf.int[2], 3))
    z <- (X - K * M / N) / sqrt(K * M / N * (N - M) / N * (N - K) / (N - 1))
    expect_equal(info[id, "zscore"], signif(z, 3))
    expect_equal(info[id, "fc"], signif(X / (K * M / N), 3))
  }

  # FDR is BH-adjusted
  expect_equal(info$adjp, signif(p.adjust(info$pvalue, "BH"), 2))
})

test_that("oSEA respects min.overlap and size.range filters", {
  universe <- paste0("G", 1:100)
  query <- paste0("G", 1:10)
  set <- list(
    Small  = paste0("G", 1:3),     # below size.range lower bound
    Tiny   = paste0("G", c(1, 2)), # overlap 2 < min.overlap 3
    Good   = paste0("G", 1:20)
  )
  eset <- oSEA(query, set, background = universe,
               size.range = c(5, 50), min.overlap = 3, verbose = FALSE)
  expect_equal(eset$info$id, "Good")
})

test_that("oSEAextract returns flat table sorted by adjp with collapsed overlap", {
  data(RXGR_example_set)
  q <- readLines(system.file("extdata", "eg_EAgene.txt", package = "RXGR"), warn = FALSE)
  eset <- oSEA(q, RXGR_example_set, min.overlap = 3, verbose = FALSE)
  tab <- oSEAextract(eset, sortBy = "adjp")
  expect_true(is.data.frame(tab))
  expect_true(is.character(tab$overlap))               # collapsed
  expect_false(is.unsorted(tab$pvalue))                # sorted ascending
  expect_true(all(c("name","id","nA","nO","fc","zscore","pvalue",
                    "adjp","or","CIl","CIu","overlap") %in% names(tab)))
})

test_that("plots return ggplot objects", {
  data(RXGR_example_set)
  q <- readLines(system.file("extdata", "eg_EAgene.txt", package = "RXGR"), warn = FALSE)
  eset <- oSEA(q, RXGR_example_set, min.overlap = 3, verbose = FALSE)
  expect_s3_class(oSEAdotplot(eset), "ggplot")
  expect_s3_class(oSEAforest(eset), "ggplot")
})

test_that("oColormap spectral.top ramps yellow to red", {
  pal <- oColormap("spectral.top")
  cols <- pal(5)
  expect_length(cols, 5)
  expect_match(cols, "^#", all = TRUE)
})
