qc_grade_fixture <- function() {
  data.table::data.table(
    Run = paste0("R", 1:8),
    LIBRARYTYPE = c("RFP", "RFP", "RFP", "RFP", "RFP", "RFP", "RNA", "RFP"),
    frame0_top = c(0.70, 0.55, 0.45, 0.80, 0.30, 0.70, 0.90, NA),
    best_frame_top = c(0L, 0L, 0L, 0L, 1L, 0L, 0L, NA),
    top_length = 29L,
    tis_peak_strength = c(2.0, 1.2, 0.9, 3.0, 2.0, 2.0, 2.0, 2.0),
    psites_unique = c(2e6, 5e5, 2e5, 5e7, 2e6, 5e4, 2e6, NA),
    psites_all = c(3e6, 6e5, 3e5, 6e7, 3e6, 6e4, 3e6, NA),
    register_bad = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, NA),
    register_lengths = c("", "", "", "28:-12>-9", "", "", "", NA))
}

test_that("grades follow the documented thresholds", {
  g <- qc_grade(qc_grade_fixture())
  expect_equal(as.character(g$grade), c("A", "B", "C", "D", "D", "D", "not graded", "not graded"))
  expect_s3_class(g$grade, "factor")
  expect_equal(levels(g$grade), names(qc_grade_colours()))
})

test_that("every grade lists its reasons in words", {
  g <- qc_grade(qc_grade_fixture())
  expect_equal(g$reasons[1], "")
  expect_match(g$reasons[2], "frame-0 share 0.550 at 29 nt \\(A needs >= 0.60\\)")
  expect_match(g$reasons[2], "TIS peak 1.20")
  expect_match(g$reasons[4], "codon register flag \\(contradicted lengths: 28:-12>-9\\)")
  expect_match(g$reasons[5], "frame 1, not frame 0, is the best frame")
  expect_match(g$reasons[6], "only 50 k unique CDS P-sites")
  expect_match(g$reasons[7], "not graded \\(Ribo-seq only\\)")
  expect_match(g$reasons[8], "no stored frame / length table")
})

test_that("all-mapper depth is used and named when unique depth is missing", {
  x <- qc_grade_fixture()[1]
  x[, psites_unique := NA_real_]
  g <- qc_grade(x)
  expect_equal(as.character(g$grade), "A")
  x[, psites_all := 5e5]
  expect_match(qc_grade(x)$reasons, "CDS P-sites \\(all mappers\\)")
})

test_that("thresholds are one list and the help text is generated from it", {
  th <- qc_grade_thresholds()
  expect_true(all(c("A", "B", "D", "graded_types") %in% names(th)))
  th$A$frame0_top <- 0.9
  expect_match(qc_grade_help(th)[["A"]], "0.90")
  expect_equal(as.character(qc_grade(qc_grade_fixture()[1], th)$grade), "B")
  expect_equal(nrow(qc_grade(qc_grade_fixture()[0])), 0L)
})

test_that("counts are formatted compactly", {
  expect_equal(qc_format_count(c(1.26e6, 3.4e5, 12, NA)), c("1.3 M", "340 k", "12", "NA"))
})
