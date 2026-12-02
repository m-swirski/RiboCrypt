context("Library-matrix engine (shared by megabrowser and meta-loci)")
library(RiboCrypt)

libmatrix_toy <- function() {
  m <- rbind(L1 = c(1, 9, 1, 1, 0, 0), L2 = c(0, 30, 0, 0, 30, 0), L3 = rep(2, 6), L4 = rep(0, 6), L5 = c(5, 1, 1, 5, 1, 1))
  colnames(m) <- as.character(-1:4)
  groups <- data.table::data.table(Run = paste0("L", 1:5), group = factor(c("b", "a", "b", "a", "a"), levels = c("a", "b")))
  list(m = m, groups = groups)
}

test_that("constructor filters, orders by group and normalises", {
  x <- libmatrix_toy()
  res <- libmatrix(x$m, x$groups, normalise = "share", order_by = "depth", min_counts = 10, key = "k")
  expect_s3_class(res, "rc_libmatrix")
  expect_equal(rownames(res$counts), c("L2", "L5", "L1", "L3")) # a then b, deepest first; L4 empty
  expect_equal(res$n_low, 1L)
  expect_equal(unname(rowSums(res$values)), rep(1, 4))
  expect_equal(as.character(res$groups$group), c("a", "a", "b", "b"))
  expect_equal(res$positions, -1:4)
  expect_error(libmatrix(x$m, x$groups, min_counts = 1e6))
})

test_that("peak score, row order and region share", {
  x <- libmatrix_toy()
  peak <- libmatrix_peak_score(x$m)
  expect_equal(unname(peak["L1"]), 11 / (12 / 6 * 3))
  expect_true(all(is.na(libmatrix_peak_score(x$m[, 1, drop = FALSE]))))
  expect_equal(libmatrix_row_order(x$m, x$groups$group, "anchor")[1:3], c(2L, 5L, 4L))
  share <- libmatrix_region_share(x$m, 3:6, 1:2)
  expect_equal(unname(share[c("L1", "L4")]), c(2 / 12, NA))
  expect_equal(libmatrix_region_share(t(x$m), 3:6, 1:2, "cols"), share)
})

test_that("group means and relative log2 agree for both orientations", {
  x <- libmatrix_toy()
  gm <- libmatrix_group_means(x$m, x$groups$group)
  expect_equal(dim(gm), c(2L, 6L))
  expect_equal(unname(gm["a", ]), unname(colMeans(x$m[c("L2", "L4", "L5"), ])))
  gm_cols <- libmatrix_group_means(t(x$m), split(seq_len(5), x$groups$group), "cols")
  expect_equal(t(gm_cols), gm)
  expect_equal(nrow(libmatrix_group_means(x$m, factor(c("a", "a", "a", "a", "a"), levels = c("a", "z")))), 1L)
  rel <- libmatrix_relative_log2(x$m, which(x$groups$group == "b"))
  rel_cols <- libmatrix_relative_log2(t(x$m), which(x$groups$group == "b"), "cols")
  expect_equal(t(unclass(rel_cols)), unclass(rel), ignore_attr = TRUE)
  expect_equal(attr(rel, "cap"), attr(rel_cols, "cap"))
  expect_true(all(abs(rel) <= attr(rel, "cap") + 1e-12))
})

test_that("frame share, group profile and differences", {
  x <- libmatrix_toy()
  fs <- libmatrix_frame_share(x$m, x$groups$group, c(0L, 2L))
  expect_equal(fs[group == "b" & frame == 0, share], mean(c(9 / 11, 2 / 6)))
  expect_equal(fs[group == "a", libraries][1], 2L) # L4 has no P-sites
  p <- libmatrix_group_profile(libmatrix_normalise(x$m), x$groups$group)
  expect_equal(nrow(p), 12L)
  expect_equal(p[group == "b" & position == 0, value], mean(c(9 / 12, 2 / 12)))
  v <- libmatrix_normalise(x$m)
  d <- libmatrix_difference(v, x$groups$group, "a", "b")
  expect_equal(d$difference, unname(colMeans(v[c("L2", "L4", "L5"), ]) - colMeans(v[c("L1", "L3"), ])))
  expect_true(is.na(attr(d, "studies")))
  study <- c("S1", "S1", "S2", "S2", "S3")
  dw <- libmatrix_difference(v, x$groups$group, "a", "b", study)
  expect_equal(attr(dw, "studies"), 2L)
  expect_equal(dw$difference, unname(((v["L2", ] - v["L1", ]) + (v["L4", ] - v["L3", ])) / 2))
  expect_error(libmatrix_difference(v, x$groups$group, "a", "b", c("S1", "S2", "S3", "S4", "S5")))
})

test_that("row bins, cache key and colours", {
  g <- factor(rep(c("a", "b"), c(90, 10)))
  expect_equal(length(unique(libmatrix_row_bins(g, 20))), 20L)
  expect_equal(unname(libmatrix_bin_rows(matrix(1:4, 4), c(1, 1, 2, 2))[, 1]), c(1.5, 3.5))
  s <- rc_subset(list(a = "L1", b = "L2"), "Homo sapiens")
  k1 <- libmatrix_cache_key(c("file", 1), s, c(-60, 90), "share")
  expect_equal(k1, paste("file,1", s$hash, "-60,90", "share", sep = "|"))
  expect_false(identical(k1, libmatrix_cache_key(c("file", 1), NULL, c(-60, 90), "share")))
  expect_equal(unname(libmatrix_group_colors(c("x", "y"))), c("#52514e", "#d1495b"))
})

test_that("plot builders return plotly objects", {
  x <- libmatrix_toy()
  res <- libmatrix(x$m, x$groups, min_counts = 1)
  profile <- libmatrix_group_profile(res$values, res$groups$group)
  overlay <- data.table::data.table(position = profile$position, group = profile$group, value = profile$value)
  plots <- list(
    libmatrix_heatmap_plot(res$values, res$groups$group, cap = 2, side = libmatrix_peak_score(res$counts)),
    libmatrix_heatmap_plot(res$values, res$groups$group),
    libmatrix_overlay_plot(overlay, libmatrix_difference(res$values, res$groups$group, "a", "b"), "a - b"),
    libmatrix_frame_profile_plot(profile, "Mean share"),
    libmatrix_frame_share_plot(libmatrix_frame_share(res$counts, res$groups$group, c(-1L, 4L)), c(-1L, 4L)))
  for (p in plots) {
    expect_s3_class(p, "plotly")
    expect_silent(plotly::plotly_build(p))
  }
  expect_length(attr(plots[[1]], "row_bins"), 4L)
})
