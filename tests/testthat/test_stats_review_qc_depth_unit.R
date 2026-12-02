test_that("the grade help says how the depth is counted", {
  help <- RiboCrypt:::qc_grade_help()
  expect_match(help[["note"]], "counted once per CDS isoform")
  expect_match(help[["note"]], "score-weighted")
  expect_match(help[["note"]], "TIS peak = P-sites within 2 nt")      # the rest of the note is kept
  # thresholds and rules are untouched
  th <- RiboCrypt:::qc_grade_thresholds()
  expect_identical(th$A, list(frame0_top = 0.60, tis_peak = 1.5, psites = 1e6))
  expect_identical(th$B, list(frame0_top = 0.50, tis_peak = 1.1, psites = 3e5))
  expect_identical(th$D, list(psites = 1e5))
})

test_that("a library without a TIS value is graded C at best, with the reason given (documented behaviour)", {
  tab <- data.table::data.table(LIBRARYTYPE = "RFP", frame0_top = 0.85, best_frame_top = 0L, top_length = 29L,
                                tis_peak_strength = NA_real_, psites_unique = 2e7, register_bad = FALSE,
                                register_lengths = "")
  g <- RiboCrypt:::qc_grade(tab)
  expect_identical(as.character(g$grade), "C")
  expect_match(g$reasons, "TIS peak not measured")
})
