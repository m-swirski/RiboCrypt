context("Megabrowser mode 1 (single locus): navigation and group strips")
library(RiboCrypt)

test_that("clicked heatmap row resolves to its library through the row order", {
  tab <- matrix(0, 4, 3, dimnames = list(NULL, c("r1", "r2", "r3")))
  attr(tab, "row_order_list") <- list(`1` = c(3L, 1L), `2` = 2L)
  expect_equal(megabrowser_clicked_library(list(y = 1), tab), "r3")
  expect_equal(megabrowser_clicked_library(list(y = 3.2), tab), "r2")
  expect_null(megabrowser_clicked_library(list(y = 4), tab))
  expect_null(megabrowser_clicked_library(list(y = NULL), tab))
  attr(tab, "collapsed_clusters") <- TRUE
  expect_null(megabrowser_clicked_library(list(y = 1), tab))
})

test_that("single-locus requests resolve transcript or gene", {
  genes <- data.table::data.table(value = c("ENST1", "ENST2", "ENST3"), label = c("ATF4", "ATF4", "XBP1"))
  expect_equal(megabrowser_request_locus(rc_view_request("single_locus", locus = "ENST2"), genes),
               list(gene = "ATF4", tx = "ENST2"))
  expect_equal(megabrowser_request_locus(rc_view_request("single_locus", locus = "XBP1"), genes),
               list(gene = "XBP1", tx = "ENST3"))
  expect_null(megabrowser_request_locus(rc_view_request("single_locus", locus = "chr1:1-10:+"), genes))
})

test_that("frame share per group is measured in the CDS frame", {
  counts <- matrix(0, 10, 3, dimnames = list(NULL, c("a1", "a2", "b1")))
  counts[c(4, 7), "a1"] <- 5          # CDS 4..9: frame 0
  counts[c(5, 8), "a2"] <- 5          # frame 1
  counts[c(4, 5, 6), "b1"] <- 1       # flat
  fs <- megabrowser_group_frame_share(counts, c(4L, 9L), list(A = c("a1", "a2"), B = "b1", C = "missing"))
  expect_equal(fs[group == "A", share], c(0.5, 0.5, 0))
  expect_equal(fs[group == "B", share], rep(1 / 3, 3))
  expect_null(megabrowser_group_frame_share(counts, NULL, list(A = "a1")))
})

