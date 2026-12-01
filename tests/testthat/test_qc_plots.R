qc_plot_types <- function(p) vapply(plotly::plotly_build(p)$x$data, function(t) t$type %||% "", character(1))

test_that("frame plot stacks the three frames and marks offsets and register calls", {
  lib <- data.table::data.table(read_length = 28:29, psites = c(100, 200), frame0 = c(60, 150), frame1 = c(20, 30),
                                frame2 = c(20, 20), offset = c(-12L, -13L))
  band <- qc_peer_band(matrix(c(50, 60, 70, 55, 65, 75), 3))
  p <- qc_frame_length_plot(lib, band, band, data.table::data.table(read_length = 28L, flag = "register_contradicted"))
  b <- plotly::plotly_build(p)
  expect_equal(sum(qc_plot_types(p) == "bar"), 3L)
  expect_equal(b$x$layout$barmode, "stack")
  labels <- vapply(b$x$layout$annotations, `[[`, "", "text")
  expect_equal(labels, c("-12✕", "-13"))
})

test_that("read length, profile, compare and funnel plots build", {
  band <- qc_peer_band(matrix(runif(30), 10))
  p <- qc_length_share_plot(c(`28` = 40, `29` = 50, `30` = 10), 28:30, band, band,
                            data.table::data.table(read_length = 20:35, percent = 100 / 16))
  expect_true(all(c("bar", "scatter") %in% qc_plot_types(p)))
  prof <- stats::setNames(runif(9), -3:5)
  p <- qc_profile_plot(prof, qc_peer_band(matrix(runif(27), 3)), NULL, "TTS")
  expect_match(unlist(plotly::plotly_build(p)$x$layout$xaxis$title), "stop codon")
  lib <- data.table::data.table(a = 10, b = 20)
  tab <- qc_compare_table(lib, data.table::data.table(a = 1:5, b = 1:5), data.table::data.table(a = 1:50, b = 1:50),
                          c(A = "a", B = "b", missing = "zzz"))
  expect_equal(tab$label, c("A", "B"))
  expect_equal(tab$study_median, c(3, 3))
  expect_s3_class(qc_compare_plot(tab), "plotly")
  expect_equal(qc_plot_types(qc_funnel_plot(100, 80, 60)), "funnel")
})

test_that("matrix bands align to requested columns", {
  m <- matrix(1:4, 2, dimnames = list(c("a", "b"), c("28", "29")))
  b <- qc_matrix_band(m, 27:29)
  expect_true(is.na(b$median[1]))
  expect_equal(b$median[2:3], c(1.5, 3.5))
  expect_true(all(is.na(qc_matrix_band(NULL, 1:2)$median)))
})

test_that("collection plots: grade bars, histogram with marks, WebGL scatter on desktop and SVG on phones", {
  tab <- data.table::data.table(Run = paste0("R", 1:6), study = rep(c("S1", "S2"), 3), YEAR = rep(2019:2021, 2),
                                grade = factor(c("A", "B", "C", "D", "A", "not graded"), levels = names(qc_grade_colours())),
                                frame0_top = seq(0.3, 0.8, 0.1), psites_unique = 10^(3:8))
  expect_true(all(qc_plot_types(qc_grade_bar_plot(tab, "study")) == "bar"))
  h <- plotly::plotly_build(qc_histogram_plot(tab, "psites_unique", c(A = 1e6)))
  expect_equal(h$x$layout$shapes[[1]]$x0, 6)
  pal <- qc_grade_colours()
  d <- qc_scatter_plot(tab, "psites_unique", "frame0_top", tab$grade, pal, FALSE)
  expect_equal(d$x$data[[1]]$type, "scattergl")
  expect_equal(d$x$layout$xaxis$type, "log")
  expect_equal(as.character(d$x$data[[1]]$customdata), tab$Run)
  ph <- qc_scatter_plot(tab, "psites_unique", "frame0_top", tab$grade, pal, TRUE)
  expect_equal(ph$x$data[[1]]$type, "scatter")
  expect_equal(ph$x$layout$dragmode, "pan")
  expect_equal(unname(qc_available_metrics(tab)), c("frame0_top", "psites_unique", "YEAR"))
})

test_that("study heat strip keeps row labels", {
  m <- matrix(runif(4), 2, dimnames = list(c("R1", "R2"), c("28", "29")))
  p <- plotly::plotly_build(qc_heat_strip_plot(m, "Frame 0", c(0, 1), c("R1 (A)", "R2 (B)")))
  expect_equal(p$x$data[[1]]$type, "heatmap")
  expect_equal(as.character(unlist(p$x$data[[1]]$y)), c("R1 (A)", "R2 (B)"))
})
