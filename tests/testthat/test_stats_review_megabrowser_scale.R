scale_table <- function(normalization = "max", kmer = 1L) {
  set.seed(3)
  counts <- matrix(rpois(30 * 6, 20), nrow = 30, dimnames = list(NULL, paste0("L", 1:6)))
  counts[5, ] <- counts[5, ] * 40
  sizes <- stats::setNames(rep(2e6, 6), colnames(counts))
  table <- RiboCrypt:::normalize_collection(counts, normalization, sizes, kmer)
  RiboCrypt:::clustering_megabrowser(table, 2)
}

test_that("display value labels name normalisation and bin", {
  expect_identical(RiboCrypt:::megabrowser_value_label("max"), "Share of library maximum, per nt")
  expect_identical(RiboCrypt:::megabrowser_value_label("tpm", 9L), "CPM (per million of the library's mRNA P-sites), per 9-nt bin")
  expect_match(RiboCrypt:::megabrowser_value_label("region_share", 3L), "Per million of the displayed region, per 3-nt bin")
  expect_match(RiboCrypt:::megabrowser_value_label("zscore"), "z-score")
  expect_match(RiboCrypt:::megabrowser_value_label("none"), "^P-sites, per nt$")
})

test_that("colour bar ticks are in the unit of the value, placed on the log(x + 1) scale", {
  t1 <- RiboCrypt:::megabrowser_colorbar_ticks(log(2), "max")
  expect_identical(t1$ticktext, c("0", "10 %", "25 %", "50 %", "100 %"))
  expect_equal(t1$tickvals, log1p(c(0, 0.1, 0.25, 0.5, 1)))
  t2 <- RiboCrypt:::megabrowser_colorbar_ticks(log1p(25000), "cpm")
  expect_identical(t2$ticktext, c("0", "1", "10", "100", "1 k", "10 k"))
  expect_equal(expm1(t2$tickvals), c(0, 1, 10, 100, 1000, 10000))
  t3 <- RiboCrypt:::megabrowser_colorbar_ticks(log1p(6), "none")
  expect_identical(t3$ticktext, c("0", "1", "2", "5"))
  expect_true(all(RiboCrypt:::megabrowser_colorbar_ticks(log1p(0.3), "max")$tickvals <= log1p(0.3)))
})

test_that("plain megabrowser heatmaps get a colour bar with the unit; other views keep theirs", {
  for (mode in c("max", "region_share", "cpm", "none")) {
    data <- RiboCrypt:::megabrowser_plotly_heatmap_data(scale_table(mode), 3)
    expect_identical(data$normalization, mode)
    spec <- RiboCrypt:::megabrowser_colorbar_spec(data)
    expect_match(spec$title$text, "per nt<br>\\(log scale\\)$")
    expect_true(all(spec$tickvals >= 0 & spec$tickvals <= data$zlim[2] * (1 + 1e-8)))
    expect_identical(length(spec$tickvals), length(spec$ticktext))
  }
  binned <- RiboCrypt:::megabrowser_plotly_heatmap_data(scale_table("cpm", 9L), 3)
  expect_identical(binned$bin_nt, 9L)
  expect_match(RiboCrypt:::megabrowser_colorbar_spec(binned)$title$text, "^CPM<br>per 9 nt")
  z <- RiboCrypt:::megabrowser_plotly_heatmap_data(scale_table("zscore"), 3)
  expect_null(RiboCrypt:::megabrowser_colorbar_spec(z))                 # z-score has its own diverging bar
  data <- RiboCrypt:::megabrowser_plotly_heatmap_data(scale_table("max"), 3)
  expect_null(RiboCrypt:::megabrowser_colorbar_spec(utils::modifyList(data, list(relative_cap = 2))))
  expect_null(RiboCrypt:::megabrowser_colorbar_spec(utils::modifyList(data, list(frame_view = TRUE))))
  withr::with_options(list(RiboCrypt.megabrowser_colorbar = FALSE), expect_null(RiboCrypt:::megabrowser_colorbar_spec(data)))

  plot <- RiboCrypt:::megabrowser_plotly_heatmap(scale_table("max"), c("#000000", "#2CFA1F", "yellow2", "#FF2400"))
  trace <- plotly::plotly_build(plot)$x$data[[1]]
  expect_true(isTRUE(trace$showscale))
  expect_match(trace$colorbar$title$text, "Share of<br>library max")
  expect_identical(trace$colorbar$ticktext[1], "0")
  # the values and colour limits are untouched
  expect_equal(trace$zmax, data$zlim[2]); expect_equal(dim(trace$z), dim(data$z))
  off <- withr::with_options(list(RiboCrypt.megabrowser_colorbar = FALSE),
    plotly::plotly_build(RiboCrypt:::megabrowser_plotly_heatmap(scale_table("max"), c("#000000", "#2CFA1F", "yellow2", "#FF2400")))$x$data[[1]])
  expect_false(isTRUE(off$showscale))
})
