megabrowser_subset_fixture <- function() {
  set.seed(1)
  counts <- matrix(c(rep(c(8, 8, 1, 1, 1, 1), 3), rep(c(1, 1, 8, 8, 8, 8), 3)), 6,
                   dimnames = list(NULL, paste0("r", 1:6)))
  mat <- log(counts + 1)
  attr(mat, "row_order_list") <- list(1:3, 4:6)
  attr(mat, "km") <- list(cluster = c(1, 1, 1, 2, 2, 2))
  attr(mat, "ratio") <- 1L
  metadata <- data.table::data.table(Run = colnames(mat), BioProject = c("P1", "P1", "P2", "P2", "P3", "P3"),
                                     TISSUE = c("a", "b", "a", "b", "a", "b"), CELL_LINE = "X")
  values <- stats::setNames(metadata$TISSUE, metadata$Run)
  attr(values, "xlab") <- "TISSUE"
  attr(values, "other_columns") <- metadata[, .(Run, CELL_LINE)]
  attr(values, "runIDs") <- metadata[, .(Run, BioProject)]
  list(table = list(table = mat, metadata_field = values), metadata = metadata, counts = counts,
       subset = rc_subset(list(control = c("r1", "r2", "r9"), stress = c("r4", "r5", "r6")), "Homo sapiens"))
}

test_that("CDS share uses raw leader and CDS counts", {
  fx <- megabrowser_subset_fixture()
  share <- megabrowser_cds_share(fx$counts, c(3L, 6L))
  expect_equal(unname(share[c("r1", "r4")]), c(4 / 20, 32 / 34))
  expect_equal(unname(megabrowser_cds_share(fx$counts, c(3L, 4L))["r1"]), 2 / 18)
  expect_null(megabrowser_cds_share(fx$counts, c(1L, 6L)))
  expect_null(megabrowser_cds_share(fx$counts, c(3L, 9L)))
  expect_null(megabrowser_cds_share(fx$counts, NULL))
  zero <- fx$counts; zero[, "r1"] <- 0
  expect_true(is.na(megabrowser_cds_share(zero, c(3L, 6L))["r1"]))
})

test_that("subset table keeps subset runs, groups rows and orders by CDS share", {
  fx <- megabrowser_subset_fixture()
  share <- megabrowser_cds_share(fx$counts, c(3L, 6L))
  share["r2"] <- 0.1
  out <- megabrowser_subset_table(fx$table, fx$subset, "cds_share", share)
  expect_identical(colnames(out$table), c("r1", "r2", "r4", "r5", "r6"))
  expect_identical(attr(out$table, "row_order_list"), list(control = c(2L, 1L), stress = 3:5))
  expect_identical(attr(out$table, "km")$cluster, c(1L, 1L, 2L, 2L, 2L))
  expect_identical(attr(out$table, "subset_missing"), 1L)
  expect_identical(names(out$metadata_field), colnames(out$table))
  expect_identical(attr(out$metadata_field, "other_columns")$CDS_share, round(unname(share[colnames(out$table)]), 3))
  grouped <- allsamples_metadata_clustering(out, "Clusters", compute_stats = FALSE)
  expect_identical(levels(grouped$meta$cluster), c("control", "stress"))
  expect_identical(grouped$meta$Run, rev(c("r2", "r1", "r4", "r5", "r6")))
  expect_identical(names(megabrowser_display_groups(grouped$meta, colnames(out$table))), c("control", "stress"))
  collapsed <- megabrowser_collapsed_display(out$table, grouped$meta)
  expect_identical(colnames(collapsed$table), c("control", "stress"))
  expect_identical(collapsed$meta$libraries, c(3L, 2L))
  stats <- allsamples_meta_stats(grouped$meta)
  expect_identical(colnames(stats), c("control", "stress"))
  expect_error(megabrowser_subset_table(fx$table, rc_subset("zz", "Homo sapiens")), "None of the subset")
})

test_that("relative colour mode is log2 share over the reference mean, capped", {
  fx <- megabrowser_subset_fixture()
  out <- megabrowser_subset_table(fx$table, fx$subset)
  rel <- megabrowser_relative_to_reference(out$table, "control", cap_quantile = 1)
  ref_share <- c(8, 8, 1, 1, 1, 1) / 20; u <- 1 / 6
  stress_share <- c(1, 1, 8, 8, 8, 8) / 34
  expect_equal(unname(rel[, "r4"]), log2((stress_share + u) / (ref_share + u)))
  expect_equal(attr(rel, "relative_reference"), "control")
  expect_identical(attr(rel, "row_order_list"), attr(out$table, "row_order_list"))
  data <- megabrowser_plotly_heatmap_data(rel)
  expect_equal(data$relative_cap, attr(rel, "relative_log2"))
  expect_identical(megabrowser_relative_to_reference(fx$table$table, "control"), fx$table$table)
  from_counts <- megabrowser_relative_to_reference(out$table, "control", fx$counts * 3, cap_quantile = 1)
  expect_equal(unname(from_counts[, "r4"]), unname(rel[, "r4"]))
  binned <- out$table[1:3, ]; attr(binned, "ratio") <- 2L
  attr(binned, "row_order_list") <- attr(out$table, "row_order_list")
  rel_binned <- megabrowser_relative_to_reference(binned, "control", fx$counts, cap_quantile = 1)
  expect_equal(unname(rel_binned[, "r4"]), log2(((c(2, 16, 16) / 34) + 1 / 3) / ((c(16, 2, 2) / 20) + 1 / 3)))
  plot <- plotly::plotly_build(megabrowser_plotly_heatmap(rel, megabrowser_heatmap_colors("default (White-Blue)")))
  expect_equal(plot$x$data[[1]]$zmid, 0)
})

test_that("group profiles, CDS share statistics and plots", {
  fx <- megabrowser_subset_fixture()
  out <- megabrowser_subset_table(fx$table, fx$subset)
  prof <- megabrowser_group_profiles(out$table)
  expect_equal(prof[group == "control"]$value, rowMeans(fx$table$table[, c("r1", "r2")]))
  expect_null(megabrowser_group_profiles(fx$table$table))
  p <- plotly::plotly_build(megabrowser_group_profile_plot(prof, c(1, 6)))
  expect_identical(vapply(p$x$data, `[[`, "", "type"), c("scatter", "scatter"))
  share <- megabrowser_cds_share(fx$counts, c(3L, 6L))
  groups <- list(control = c("r1", "r2", "r3"), stress = c("r4", "r5", "r6"))
  st <- megabrowser_cds_share_stats(share, groups)
  expect_identical(st$group, c("control", "stress"))
  expect_equal(st$median_cds_share, c(0.2, 32 / 34))
  expect_true(all(is.na(st$p_vs_reference)))   # no study ids: no library-level P (builder M)
  b <- plotly::plotly_build(megabrowser_cds_share_plot(share, groups))
  expect_true(all(vapply(b$x$data, `[[`, "", "type") == "box"))
})

test_that("CDS bounds in display coordinates", {
  display <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", IRanges::IRanges(c(101, 301), c(200, 400)), "+"))
  cds <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", IRanges::IRanges(c(151, 301), c(200, 330)), "+"))
  expect_identical(megabrowser_cds_bounds(display, cds, "tx"), c(51L, 130L))
  minus <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", IRanges::IRanges(101, 200), "-"))
  cds_minus <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", IRanges::IRanges(121, 170), "-"))
  expect_identical(megabrowser_cds_bounds(minus, cds_minus), c(31L, 80L))
  expect_null(megabrowser_cds_bounds(minus, GenomicRanges::GRangesList()))
})

test_that("k-means clusters become an rc_subset for the selector", {
  s <- rc_subset_from_clusters(paste0("r", 1:4), c(1L, 2L, 1L, 2L), "Homo sapiens", label = "Megabrowser clusters")
  expect_identical(s$source, "cluster")
  expect_identical(s$groups$`Cluster 1`, c("r1", "r3"))
})
