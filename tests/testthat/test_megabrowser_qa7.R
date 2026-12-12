# QA round 7 (Heatmap / MegaBrowser QA 2026-12-12): view-option validation, visible groups kept on redraw,
# negative minimum reads

test_that("H09-H13: invalid View options are named with the value used instead", {
  base <- list(rank_by = "YEAR", rank_stretch = TRUE, anchor_fc = TRUE, rank_breaks = "50,90",
               anchor_region = "27:282", anchor_rows = "0-50", anchor_clip = 4, view_window = "27:582")
  expect_identical(megabrowser_rank_issues(base, npos = 1338L), character())
  mod <- function(...) utils::modifyList(base, list(...))
  # H09 reversed window
  i <- megabrowser_rank_issues(mod(view_window = "582:27"), 1338L)
  expect_length(i, 1L); expect_match(i, "View window '582:27'.*whole region", perl = TRUE)
  # H10 out-of-range breakpoints
  i <- megabrowser_rank_issues(mod(rank_breaks = "-20,130"), 1338L)
  expect_length(i, 1L); expect_match(i, "Breakpoints '-20,130'.*using none")
  expect_match(megabrowser_rank_issues(mod(rank_breaks = "90,50"), 1338L), "using 50,90")
  # H11 impossible reference percentiles
  i <- megabrowser_rank_issues(mod(anchor_rows = "120-150"), 1338L)
  expect_length(i, 1L); expect_match(i, "Reference libraries '120-150'.*0-100")
  # H12 anchor outside the transcript: reported and not used
  i <- megabrowser_rank_issues(mod(anchor_region = "999999:1000000"), 1338L)
  expect_length(i, 1L); expect_match(i, "Anchor region '999999:1000000' lies outside .*1-1338", perl = TRUE)
  expect_null(megabrowser_anchor_in_region(c(999999L, 1000000L), 1338L))
  expect_identical(megabrowser_anchor_in_region(c(27L, 282L), 1338L), c(27L, 282L))
  # H13 clip below the advertised minimum: reported and clamped to it
  i <- megabrowser_rank_issues(mod(anchor_clip = 1), 1338L)
  expect_length(i, 1L); expect_match(i, "Clip at fold 1 .*using 1.5", perl = TRUE)
  expect_equal(megabrowser_rank_options(mod(anchor_clip = 1))$clip, 1.5)
  # fold-change inputs are not checked while fold change is off; rank inputs not while ranking is off
  expect_identical(megabrowser_rank_issues(mod(anchor_fc = FALSE, anchor_rows = "120-150"), 1338L), character())
  expect_identical(megabrowser_rank_issues(mod(rank_by = "", anchor_fc = FALSE, view_window = "582:27"), 1338L), character())
})

test_that("H08: negative or blank minimum reads mean 0", {
  expect_equal(controller_min_count(-10), 0)
  expect_equal(controller_min_count(NULL), 0)
  expect_equal(controller_min_count(NA), 0)
  expect_equal(controller_min_count("100"), 100)
  expect_equal(controller_min_count(100), 100)
})
