test_that("CDS share comparison reports the effect size and corrects for the number of groups", {
  share <- c(stats::setNames(seq(0.20, 0.29, length.out = 10), paste0("c", 1:10)),
             stats::setNames(seq(0.60, 0.69, length.out = 10), paste0("a", 1:10)),
             stats::setNames(seq(0.21, 0.30, length.out = 10), paste0("b", 1:10)),
             z1 = 0.9)
  groups <- list(control = paste0("c", 1:10), A = paste0("a", 1:10), B = paste0("b", 1:10), single = "z1")
  st <- RiboCrypt:::megabrowser_cds_share_stats(share, groups)
  expect_named(st, c("group", "libraries", "median_cds_share", "difference_vs_reference", "p_vs_reference",
                     "p_adjusted_BH", "reference"))
  expect_true(is.na(st$difference_vs_reference[1]) && is.na(st$p_vs_reference[1]) && is.na(st$p_adjusted_BH[1]))
  expect_equal(st$difference_vs_reference[2], 0.4)
  expect_equal(st$difference_vs_reference[3], 0.01)
  # one library is no test, and it does not count as a comparison in the correction
  expect_true(is.na(st$p_vs_reference[4]) && is.na(st$p_adjusted_BH[4]))
  expect_equal(st$p_adjusted_BH[2:3], stats::p.adjust(st$p_vs_reference[2:3], "BH"), tolerance = 0.01)
  expect_true(all(st$p_adjusted_BH[2:3] >= st$p_vs_reference[2:3]))
  expect_gt(st$p_adjusted_BH[2], st$p_vs_reference[2])
  # another reference group
  st2 <- RiboCrypt:::megabrowser_cds_share_stats(share, groups, reference = "A")
  expect_equal(st2$difference_vs_reference[1], -0.4)
  expect_true(is.na(st2$difference_vs_reference[2]))
})
