# Differential page speed (2026-12-18): hover template, plot cache key, memoised table

diff_speed_wide <- function(n = 300, seed = 2) {
  set.seed(seed)
  ids <- sprintf("ENST%011d", seq_len(n))
  genes <- sprintf("G%d", seq_len(n)); genes[c(3, 7)] <- NA_character_
  long <- data.table::rbindlist(lapply(c("rna", "ribo", "te"), function(m) {
    lfc <- stats::rnorm(n); se <- abs(stats::rnorm(n, 0.2, 0.05)); p <- stats::runif(n)^2
    if (m == "ribo") { lfc[4] <- NA; se[5] <- NA }
    data.table::data.table(contrast_id = "c1", measure = m, id = ids, gene = genes, mean = stats::rexp(n) * 100, lfc = lfc, se = se,
                           shrunk = if (m == "te") NA_real_ else lfc * 0.9, stat = lfc / se, pvalue = p, padj = pmin(1, p * 3),
                           class = if (m == "te") sample(c("Forwarded", "Translation up", NA), n, replace = TRUE) else NA_character_)
  }))
  differential_wide(long, TRUE)
}

test_that("the hover template shows exactly the per-gene hover text", {
  w <- diff_speed_wide()
  for (ms in list("rna", c("rna", "ribo"), c("rna", "ribo", "te"))) {
    h <- differential_hover_data(w, ms)
    expect_identical(differential_hover_expand(h), differential_hover(w, ms))
    expect_identical(h$custom[, 1], w$id)  # column 0 of customdata = transcript id (click handler)
  }
  w2 <- data.table::copy(w)[, class := NULL]
  expect_identical(differential_hover_expand(differential_hover_data(w2, "rna")), differential_hover(w2, "rna"))
})

test_that("plots carry one hover template per class trace and the same text as before", {
  w <- diff_speed_wide()
  check <- function(p, ms) {
    b <- plotly::plotly_build(p)
    tr <- Filter(function(t) !is.null(t$hovertemplate), b$x$data)
    expect_gt(length(tr), 0L)
    hover <- differential_hover(w, ms); names(hover) <- w$id
    for (t in tr) {
      expect_length(t$hovertemplate, 1L)
      expect_null(t$text)
      cd <- t$customdata
      expect_true(is.matrix(cd))
      expect_identical(differential_hover_expand(list(template = t$hovertemplate, custom = cd)), unname(hover[cd[, 1]]))
    }
    # click handler of the page: first customdata element is the id
    ev <- jsonlite::fromJSON(jsonlite::toJSON(list(list(curveNumber = 0, pointNumber = 0, customdata = tr[[1]]$customdata[1, ])), auto_unbox = TRUE))
    expect_identical(as.character(unlist(ev$customdata))[1], tr[[1]]$customdata[1, 1])
  }
  check(differential_plot_1d(w, "rna", "volcano", label_ids = w$id[1:3], set_ids = w$id[5:9], set_name = "S"), "rna")
  check(differential_plot_1d(w, "ribo", "ma", is_cellphone = TRUE), "ribo")
  check(differential_plot_2d(w, "rna", "ribo", label_ids = w$id[1:2]), c("rna", "ribo", "te"))
  check(differential_plot_2d(w, "rna", "ribo", classes = FALSE), c("rna", "ribo"))
  check(differential_plot_3d(w, "rna", "ribo", "te"), c("rna", "ribo", "te"))
  # phone 3D fallback keeps per-point text
  ph <- plotly::plotly_build(differential_plot_3d(w, "rna", "ribo", "te", is_cellphone = TRUE))
  expect_false(is.null(ph$x$data[[1]]$text))
  # rendering builds again: the template stays one string
  b2 <- plotly::plotly_build(plotly::plotly_build(differential_plot_2d(w, "rna", "ribo")))
  expect_true(all(vapply(Filter(function(t) !is.null(t$hovertemplate), b2$x$data), function(t) length(t$hovertemplate) == 1L, logical(1))))
})

test_that("plot cache key: equal arguments hash equal, any change differs", {
  w <- diff_speed_wide(); w_again <- diff_speed_wide()
  a <- list(fun = "differential_plot_2d", args = list(w, "rna", "ribo", 0.05, TRUE, character(), NULL, NULL, "t", c("", "")))
  b <- list(fun = "differential_plot_2d", args = list(w_again, "rna", "ribo", 0.05, TRUE, character(), NULL, NULL, "t", c("", "")))
  expect_identical(differential_hash(a), differential_hash(b))
  b$args[[1]]$lfc_rna[10] <- b$args[[1]]$lfc_rna[10] + 1e-12
  expect_false(identical(differential_hash(a), differential_hash(b)))
  c2 <- a; c2$args[[9]] <- "other title"
  expect_false(identical(differential_hash(a), differential_hash(c2)))
  c3 <- a; c3$args[[7]] <- "ENST00000000001"
  expect_false(identical(differential_hash(a), differential_hash(c3)))
})
