context("Selection flow D2: labels, colours (selectflow_20261203)")
library(RiboCrypt)

test_that("axis labels of small neighbouring groups are joined, big ones keep their own", {
  # rows: big (0-100), three tiny blocks at 101-104, big (105-500); a label needs 10 rows
  pos <- c(50, 101.5, 102.5, 103.5, 300)
  lab <- c("A (100)", "chx (2)", "frozen (1)", "Other (1)", "All (395)")
  out <- RiboCrypt:::rc_declutter_axis_labels(pos, lab, size = 10, weight = c(100, 2, 1, 1, 395))
  expect_equal(nrow(out), 3L)
  expect_equal(out$label, c("A (100)", "chx (2) / frozen (1) / Other (1)", "All (395)"))
  expect_equal(out$n, c(1L, 3L, 1L))
  expect_match(out$hover[2], "frozen (1)<br>Other (1)", fixed = TRUE)
  # count style (rotated labels): the biggest of the cluster plus +k
  cnt <- RiboCrypt:::rc_declutter_axis_labels(pos, c("A", "chx", "frozen", "Other", "All"), size = 10,
                                              weight = c(100, 2, 1, 1, 395), style = "count")
  expect_equal(cnt$label, c("A", "chx +2", "All"))
  # far apart: unchanged
  far <- RiboCrypt:::rc_declutter_axis_labels(c(10, 100), c("x", "y"), size = 5)
  expect_equal(far$label, c("x", "y"))
  # long joins are cut with +k
  many <- RiboCrypt:::rc_declutter_axis_labels(1:6, paste0("group_name_", 1:6), size = 10, max_chars = 30)
  expect_equal(nrow(many), 1L)
  expect_match(many$label, "\\+[0-9]+$")
  expect_equal(nrow(RiboCrypt:::rc_declutter_axis_labels(numeric(), character(), 1)), 0L)
})

test_that("Meta-loci heatmap ticks do not overprint small groups", {
  g <- factor(rep(c("Lasso", "chx", "frozen", "Other", "All"), c(600, 6, 2, 1, 4000)),
              levels = c("Lasso", "chx", "frozen", "Other", "All"))
  z <- matrix(runif(length(g) * 3), ncol = 3, dimnames = list(NULL, c("-1", "0", "1")))
  p <- plotly::plotly_build(RiboCrypt:::libmatrix_heatmap_plot(z, g, cap = 1500L))
  ticks <- unlist(p$x$layout$yaxis$ticktext)
  expect_true(length(ticks) < 5L)
  expect_true(any(grepl("chx (6) / frozen (2) / Other (1)", ticks, fixed = TRUE)))
})

test_that("Tracks keeps selection group names with more than 5 groups (short form, full name on hover)", {
  expect_equal(RiboCrypt:::browser_dense_group_label(c("Lasso cluster", "A very long group name here")),
               c("Lasso cluster", "A very long g…"))
  th <- RiboCrypt:::singlePlot_add_theme(plotly::plot_ly(x = 1, y = 1, type = "scatter", mode = "lines"),
                                         ylabels = "Lasso cluster", type = "lines", total_libs = 7,
                                         ylabels_full_name = "Lasso cluster")
  ann <- plotly::plotly_build(th)$x$layout$annotations
  expect_identical(ann[[1]]$text, "Lasso cluster")
})

test_that("Global box plots fill with the group colour", {
  v <- data.frame(Run = paste0("R", 1:6), m = c(1, 2, 3, 4, 5, 6))
  f <- factor(rep(c("a", "b"), 3))
  p <- plotly::plotly_build(RiboCrypt:::global_group_box_plot(v, "m", f, ytitle = "m", group_colours = c(a = "#2a78d6", b = "#eb6834")))
  expect_equal(vapply(p$x$data, function(t) t$fillcolor, character(1)), c("rgba(42,120,214,0.35)", "rgba(235,104,52,0.35)"))
  expect_equal(vapply(p$x$data, function(t) t$line$color, character(1)), c("#2a78d6", "#eb6834"))
})
