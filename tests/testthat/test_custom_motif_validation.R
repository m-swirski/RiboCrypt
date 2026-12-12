# QA2-02: a non-DNA "Highlight sequence" must not break the Tracks plot
test_that("custom_motif_parse keeps IUPAC DNA motifs and reports the rest", {
  p <- custom_motif_parse("atg, ZZZ  CUG,RRACH")
  expect_identical(p$motifs, c("ATG", "CTG", "RRACH"))
  expect_identical(p$bad, "ZZZ")
  expect_length(custom_motif_parse("")$motifs, 0L)
  expect_length(custom_motif_parse(NULL)$bad, 0L)
  expect_identical(custom_motif_parse("AT-G")$bad, "AT-G")
})

test_that("custom_motif_controller drops invalid motifs", {
  expect_identical(custom_motif_controller("ZZZ", notify = FALSE), "")
  expect_identical(custom_motif_controller("ZZZ,atg", notify = FALSE), "ATG")
  expect_identical(custom_motif_controller(NULL, notify = FALSE), "")
})

test_that("createSeqPanelPattern does not error on invalid motifs", {
  seq <- Biostrings::DNAString("ATGAAATAGCTGTGA")
  expect_no_error(h <- createSeqPanelPattern(seq, custom_motif = "ZZZ"))
  h2 <- createSeqPanelPattern(seq, custom_motif = "ZZZ,CTG")
  expect_true("#C97D00" %in% h2$col)
  expect_identical(nrow(h), nrow(createSeqPanelPattern(seq)))
})
