test_that("library metric labels state unit and normalisation", {
  lab <- RiboCrypt:::global_metric_labels(c("cds_reads", "score_TOP", "score_ISR", "pause_PP", "pause_TTS", "motif_depth", "x_unknown"))
  by_metric <- stats::setNames(names(lab), unname(lab))
  expect_match(by_metric[["cds_reads"]], "P-sites") ; expect_match(by_metric[["cds_reads"]], "isoforms")
  expect_false(grepl("reads", by_metric[["cds_reads"]]))            # not reads, and not a gene-level total
  expect_match(by_metric[["score_TOP"]], "deprecated: ribosomal proteins vs matched background - study median")
  expect_match(by_metric[["score_ISR"]], "deprecated: ISR targets vs matched background - study median")
  expect_match(by_metric[["pause_PP"]], "log2 vs flank"); expect_match(by_metric[["pause_TTS"]], "log2 vs flank")
  expect_match(by_metric[["motif_depth"]], "depth")
  expect_identical(by_metric[["x_unknown"]], "x_unknown")
  expect_false(anyDuplicated(names(lab)) > 0)
})

test_that("the stop-codon pause window of the help text matches the code (anchor = last stop-codon nt)", {
  w <- RiboCrypt:::global_pause_windows()$TTS
  # table coordinates count from the last nt of the stop codon; the help text counts from the first
  expect_identical(w$win + 2, c(-6, 0))
  expect_identical(w$flank + 2, c(-148, -58))
  ui <- as.character(RiboCrypt:::global_ui("g"))
  expect_match(ui, "-6 to 0 nt from the first stop-codon nt", fixed = TRUE)
  expect_match(ui, "58 to 148 nt upstream", fixed = TRUE)
  expect_match(ui, "minus the mean of the library's study", fixed = TRUE)
})

test_that("gene-set scores are study-centred log2 CPM (what the label says)", {
  counts <- matrix(c(100, 200, 400, 100, 900, 800, 600, 900), nrow = 2, byrow = TRUE,
                   dimnames = list(c("RPS3", "GAPDH"), paste0("L", 1:4)))
  sc <- RiboCrypt:::global_geneset_scores(counts, study = c("A", "A", "B", "B"))
  cpm <- log2(sweep(counts, 2, colSums(counts) / 1e6, "/") + 1)["RPS3", ]
  expect_equal(sc$score_TOP, unname(cpm - ave(cpm, c("A", "A", "B", "B"))))
  expect_equal(sum(sc$score_TOP[1:2]), 0); expect_equal(sum(sc$score_TOP[3:4]), 0)
})
