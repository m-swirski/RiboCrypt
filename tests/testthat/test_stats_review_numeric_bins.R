test_that("signal bins are quantile bins: a heavy tail does not empty them", {
  set.seed(5)
  cpm <- c(rlnorm(995, log(150), 0.8), 3000, 5000, 9000, 20000, 60000)       # like a gene's CPM over libraries
  width <- RiboCrypt:::megabrowser_numeric_bins(cpm)
  quant <- RiboCrypt:::megabrowser_numeric_bins(cpm, method = "quantile")
  expect_gt(max(table(width)) / length(cpm), 0.95)                             # equal width: one bin holds nearly all
  expect_identical(nlevels(quant), 5L)
  expect_true(all(table(quant) == 200))
  # levels stay in increasing order of the value
  expect_identical(levels(quant), unique(as.character(quant)[order(cpm)]))
  expect_equal(tapply(cpm, quant, min)[levels(quant)], sort(tapply(cpm, quant, min)), ignore_attr = TRUE)
})

test_that("quantile bins handle ties, constants and missing values; width bins are unchanged", {
  expect_identical(as.character(RiboCrypt:::megabrowser_numeric_bins(c(1, 1, NA, Inf), method = "quantile")),
                   c("All", "All", "(Missing)", "(Missing)"))
  tied <- c(rep(0, 50), 1:10)                        # most quantiles coincide at 0
  b <- RiboCrypt:::megabrowser_numeric_bins(tied, method = "quantile")
  expect_false(anyNA(b)); expect_gte(nlevels(b), 2L); expect_identical(length(b), length(tied))
  two <- RiboCrypt:::megabrowser_numeric_bins(c(rep(0, 99), 5), method = "quantile")   # one distinct quantile: falls back
  expect_false(anyNA(two)); expect_identical(nlevels(two), 2L)
  x <- c(1, 2, 3, 10, 100)
  expect_identical(as.character(RiboCrypt:::megabrowser_numeric_bins(x)),
                   as.character(cut(x, breaks = 5L, include.lowest = TRUE)))
})

test_that("ratio / other-gene bins of the megabrowser use quantile bins, numeric metadata keeps equal width", {
  set.seed(2)
  values <- c(rlnorm(48, 3, 0.5), 5000, 20000)
  names(values) <- paste0("R", seq_along(values))
  other <- data.table::data.table(TISSUE = rep(c("a", "b"), 25), Run = names(values))
  attr(values, "other_columns") <- other; attr(values, "xlab") <- "TISSUE"
  attr(values, "runIDs") <- data.table::data.table(Run = names(values), BioProject = "P1")
  meta <- data.table::data.table(Run = names(values), grouping = unname(values), order = seq_along(values))
  ratio <- RiboCrypt:::megabrowser_metadata_groups(data.table::copy(meta), values, "Ratio bins", 5L)
  expect_true(all(table(ratio$cluster) == 10))
  plain <- RiboCrypt:::megabrowser_metadata_groups(data.table::copy(meta), values, "TISSUE", 5L)
  expect_gt(max(table(plain$grouping_numeric_bins)), 40)
})
