test_that("rc_table rounds doubles in R, right-aligns numbers and drops controls on small tables", {
  d <- data.frame(a = letters[1:3], b = c(0.012345, 12.3456, NA), n = 1:3)
  w <- rc_table(d)
  expect_equal(w$x$data$b, c(0.0123, 12.35, NA))
  expect_equal(w$x$options$dom, "rt")
  expect_equal(w$x$options$columnDefs[[1]]$targets, 1:2)
  big <- rc_table(d[rep(1:3, 10), ], filter = "top", options = list(columnDefs = list(list(targets = 0, className = "x"))))
  expect_match(big$x$options$dom, "rc-dt-bottom")
  expect_true(any(vapply(big$x$options$columnDefs, function(z) identical(z$className, "x"), logical(1))))
  expect_equal(rc_table(d, digits = NULL)$x$data$b, d$b)
})

test_that("rc_table_filter gives DT's rows for plain-text global searches", {
  set.seed(2)
  n <- 3000
  d <- data.frame(id = paste0("pep", seq_len(n)), type = sample(c("uORF", "dORF", "CDS"), n, TRUE),
                  gene = sample(c("ATF4", "SAMD11", NA), n, TRUE), score = round(runif(n) * 100, 2),
                  f = factor(sample(c("yes", "no"), n, TRUE)), stringsAsFactors = FALSE)
  cols <- lapply(seq_along(d), function(j) list(data = j - 1, name = names(d)[j], searchable = "true", orderable = "true",
                                                 search = list(value = "", regex = "false")))
  names(cols) <- seq_along(cols) - 1
  q <- function(s, smart = "true", ci = "true") list(draw = "1", start = "0", length = "15", columns = cols,
    order = list(list(column = "3", dir = "desc")), escape = "true",
    search = list(value = s, regex = "false", smart = smart, caseInsensitive = ci))
  dt_filter <- utils::getFromNamespace("dataTablesFilter", "DT")
  for (s in c("atf4", "uORF yes", "pep12", "12.5", "zzz", "SAMD11 cds", "")) {
    a <- dt_filter(d, q(s)); b <- rc_table_filter(d, q(s))
    expect_identical(b$DT_rows_all, a$DT_rows_all, info = s)
    expect_identical(as.integer(b$DT_rows_current), as.integer(a$DT_rows_current), info = s)
    expect_identical(b$data, a$data, info = s)
    expect_equal(b$recordsTotal, n)
  }
  a <- dt_filter(d, q("ATF4", ci = "false")); b <- rc_table_filter(d, q("ATF4", ci = "false"))
  expect_identical(b$DT_rows_all, a$DT_rows_all)
})

test_that("rc_table_haystack never serves another table's strings", {
  for (i in 1:30) {
    d <- data.frame(x = paste0("v", sample(1e5, 40)), stringsAsFactors = FALSE)
    expect_identical(rc_table_haystack(d, 1L)$raw, d$x)
    rm(d); invisible(gc())
  }
  html <- data.frame(l = "<a href=go=TRUE>Translon_1</a>", stringsAsFactors = FALSE)
  expect_identical(rc_table_haystack(html, 1L)$raw, "Translon_1")
})
