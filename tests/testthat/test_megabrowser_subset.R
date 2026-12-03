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
  # rows are drawn bottom-up: the selection's first group ("control") is the last block = top of the heatmap
  expect_identical(attr(out$table, "row_order_list"), list(stress = 3:5, control = c(2L, 1L)))
  expect_identical(attr(out$table, "km")$cluster, c(2L, 2L, 1L, 1L, 1L))
  expect_identical(attr(out$table, "subset_groups"), c("control", "stress"))
  expect_identical(attr(out$table, "subset_colours"), c(control = "#2a78d6", stress = "#eb6834"))
  expect_identical(attr(out$table, "subset_missing"), 1L)
  expect_identical(names(out$metadata_field), colnames(out$table))
  expect_identical(attr(out$metadata_field, "other_columns")$CDS_share, round(unname(share[colnames(out$table)]), 3))
  grouped <- allsamples_metadata_clustering(out, "Clusters", compute_stats = FALSE)
  expect_identical(levels(grouped$meta$cluster), c("control", "stress"))
  # sidebar rows top-down: control (first group) on top, as in the Select page's group list
  expect_identical(grouped$meta$Run, c("r1", "r2", "r6", "r5", "r4"))
  expect_identical(names(megabrowser_display_groups(grouped$meta, colnames(out$table))), c("stress", "control"))
  collapsed <- megabrowser_collapsed_display(out$table, grouped$meta)
  expect_identical(colnames(collapsed$table), c("stress", "control"))   # collapsed row 1 = bottom
  expect_identical(collapsed$meta$libraries, c(2L, 3L))           # sidebar top-down: control (2) on top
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

test_that("a subset reads only its libraries and gives the same values as a full read (ATF4 showcase, 2026-12-02)", {
  df <- ORFik::ORFik.template.experiment()[7:10, ]
  df$Run <- paste0("r", 1:4)
  path <- tempfile(fileext = ".fst")
  on.exit(unlink(path))
  fst::write_fst(data.table::data.table(r1 = c(1, 2, 3, 4), r2 = c(3, 5, 7, 9), r3 = c(0, 1, 0, 1), r4 = c(9, 1, 1, 9)), path)
  metadata <- data.table::data.table(Run = paste0("r", 1:4), TISSUE = c("A", "B", "A", "B"), BioProject = "study")
  read_columns <- list()
  real <- load_collection
  local_mocked_bindings(load_collection = function(path, grl = NULL, columns = NULL, copy = TRUE) {
    read_columns <<- c(read_columns, list(columns))
    real(path, grl, columns, copy)
  })
  args <- list(path, lib_sizes = NULL, df = df, metadata_field = "TISSUE", normalization = "region_share",
               kmer = 1, metadata = metadata, min_count = 3, as_list = TRUE, clusters = 3)
  full <- do.call(compute_collection_table, args)
  sub <- do.call(compute_collection_table, c(args, list(runs = c("r4", "r2", "r3", "not_in_collection"))))
  expect_null(read_columns[[1]])
  expect_setequal(read_columns[[2]], c("r2", "r3", "r4"))
  # r3 is below min_count in both reads; the subset's values equal the full read's
  expect_setequal(colnames(sub$table), c("r2", "r4"))
  expect_equal(unclass(sub$table)[, "r2"], unclass(full$table)[, "r2"], ignore_attr = TRUE)
  expect_equal(unclass(sub$table)[, "r4"], unclass(full$table)[, "r4"], ignore_attr = TRUE)
  # k-means with fewer libraries than clusters does not fail
  expect_true(attr(sub$table, "clusters") <= 1)  # 2 libraries left: one cluster
  expect_identical(attr(full$table, "clusters"), 2L)  # 3 libraries, 3 asked: 2 clusters
  expect_error(do.call(compute_collection_table, c(args, list(runs = "elsewhere"))), "None of the selected libraries")
})

test_that("megabrowser_read_runs: subset runs of the collection, NULL means all", {
  s <- rc_subset(list(control = c("r2", "r1"), stress = c("r9", "r2b")), "Homo sapiens")
  expect_null(megabrowser_read_runs(NULL, c("r1", "r2")))
  expect_identical(megabrowser_read_runs(s, c("r1", "r2", "r3")), c("r1", "r2"))
  expect_identical(megabrowser_read_runs(s, NULL), c("r1", "r2", "r2b", "r9"))
  expect_null(megabrowser_read_runs(s, c("x")))
})
