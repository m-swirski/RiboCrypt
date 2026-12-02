test_that("peak positions follow the P-site of the paused ribosome, not always the anchor codon", {
  expect_identical(RiboCrypt:::metalocus_peak_positions("TIS"), 0:2)
  expect_identical(RiboCrypt:::metalocus_peak_positions("TTS"), -3:-1)
  expect_identical(RiboCrypt:::metalocus_peak_positions("PP"), 0:5)
  expect_identical(RiboCrypt:::metalocus_peak_positions("codon set"), 0:2)
  expect_match(RiboCrypt:::metalocus_peak_label(-3:-1), "nt -3 to -1 / window mean")
})

test_that("stop-codon meta-loci score and order libraries by the peak before the stop codon", {
  pos <- -12:11
  # L1 terminates cleanly (P-sites pile up on the last sense codon), L2 is flat, L3 reads into the stop codon
  m <- rbind(L1 = ifelse(pos %in% -3:-1, 30, 1), L2 = rep(2, length(pos)), L3 = ifelse(pos %in% 0:2, 30, 1))
  colnames(m) <- pos
  groups <- data.table::data.table(Run = rownames(m), group = factor("All"))
  res <- RiboCrypt:::metalocus_view(m, groups, anchor = "TTS")
  expect_identical(res$peak_at, -3:-1)
  expect_equal(unname(res$peak["L1"]), 30 / mean(m["L1", ]))
  expect_equal(unname(res$peak["L2"]), 1)
  expect_lt(res$peak[["L3"]], 1)
  expect_identical(rownames(res$counts), c("L1", "L2", "L3"))      # strongest termination peak first
  # start codons keep the anchor codon
  tis <- RiboCrypt:::metalocus_view(m, groups, anchor = "TIS")
  expect_identical(tis$peak_at, 0:2)
  expect_identical(rownames(tis$counts)[1], "L3")
  expect_equal(unname(tis$peak["L3"]), 30 / mean(m["L3", ]))
})

test_that("loci-as-rows uses the same peak positions", {
  pos <- -6:5
  loci <- array(1, c(2, length(pos), 1), dimnames = list(c("a", "b"), pos, "All"))
  loci["b", as.character(-3:-1), 1] <- 20
  rows <- RiboCrypt:::metalocus_loci_rows(list(loci = loci), at = -3:-1)
  expect_identical(names(rows$score)[1], "b")
  expect_equal(unname(rows$score["a"]), 1)
})
