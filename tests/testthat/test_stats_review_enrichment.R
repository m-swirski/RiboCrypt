enrichment_fixture <- function() {
  # term "HeLa" fills cluster 1 with 8 libraries of ONE study; "HEK293" is spread over 4 studies
  meta <- data.table::data.table(
    Run = paste0("R", 1:24),
    grouping = rep(c("HeLa", "HEK293", "K562"), each = 8),
    cluster = c(rep(1L, 8), rep(1:2, 4), rep(2L, 8)))
  ids <- data.table::data.table(Run = meta$Run,
                                BioProject = c(rep("P1", 8), rep(paste0("P", 2:5), each = 2), rep(c("P6", "P7"), each = 4)))
  data.table::setattr(meta, "runIDs", ids)
  data.table::setattr(meta, "xlab", "CELL_LINE Clusters (K-means)")
  data.table::setattr(meta, "ylab", "Enrichment")
  meta
}

test_that("enrichment statistics carry the number of studies behind each cell", {
  stats <- suppressMessages(RiboCrypt:::allsamples_meta_stats(enrichment_fixture()))
  libraries <- attr(stats, "concat_table"); studies <- attr(stats, "study_table")
  expect_identical(dimnames(studies), dimnames(libraries))
  expect_equal(libraries["HeLa", "1"], 8L); expect_equal(studies["HeLa", "1"], 1L)     # 8 libraries, 1 study
  expect_equal(libraries["HEK293", "1"], 4L); expect_equal(studies["HEK293", "1"], 4L)
  expect_equal(studies["K562", "2"], 2L); expect_equal(studies["HeLa", "2"], 0L)
  expect_true(all(studies <= libraries))
  # without study ids the table is absent and the plot still builds
  meta <- enrichment_fixture(); data.table::setattr(meta, "runIDs", NULL)
  plain <- suppressMessages(RiboCrypt:::allsamples_meta_stats(meta))
  expect_null(attr(plain, "study_table"))
  expect_s3_class(suppressMessages(RiboCrypt:::allsamples_enrich_bar_plotly(plain)), "plotly")
})

test_that("enrichment bars name the statistic and show studies next to libraries", {
  stats <- suppressMessages(RiboCrypt:::allsamples_meta_stats(enrichment_fixture()))
  p <- suppressMessages(RiboCrypt:::allsamples_enrich_bar_plotly(stats))
  expect_identical(p$x$layout$yaxis$title, RiboCrypt:::megabrowser_enrichment_axis_title())
  expect_match(RiboCrypt:::megabrowser_enrichment_axis_title(), "percentage points")
  text <- unlist(lapply(p$x$data, `[[`, "text"))
  hela <- grep("Category : HeLa", text, value = TRUE)
  expect_true(any(grepl("Samples: 8/8<br>Studies: 1/1 \\(fewer than 3: not tested\\)", hela)))
  hek <- grep("Category : HEK293", text, value = TRUE)
  expect_true(any(grepl("Samples: 4/8<br>Studies: 4/4<br>", hek)))
})

test_that("count view (no clusters) keeps its axis title and has no study line", {
  meta <- enrichment_fixture()[, cluster := NULL]
  data.table::setattr(meta, "ylab", "Counts")
  stats <- suppressMessages(RiboCrypt:::allsamples_meta_stats(meta))
  p <- suppressMessages(RiboCrypt:::allsamples_enrich_bar_plotly(stats))
  expect_identical(p$x$layout$yaxis$title, "Counts")
  expect_false(any(grepl("Studies", unlist(lapply(p$x$data, `[[`, "text")))))
})
