# QA 2026-12-12 issue 01: "Filtered table (CSV)" must export the rows the table shows, including the
# table's own search box (0, 1 and many matches, also matches beyond page 1)
test_that("translon_export_rows follows the DataTable search: none, one, many (beyond page 1)", {
  n <- 100L
  x <- data.table::data.table(rc_row = seq_len(n), ID = paste0("pep", seq_len(n)),
                              tx = paste0("FBtr", sprintf("%07d", seq_len(n))),
                              class = rep(c("uORF", "dORF", "CDS", "uoORF"), length.out = n))
  cols <- lapply(seq_along(x), function(j) list(data = j - 1, name = names(x)[j], searchable = "true", orderable = "true",
                                                 search = list(value = "", regex = "false")))
  names(cols) <- seq_along(cols) - 1
  q <- function(s) list(draw = "1", start = "0", length = "10", columns = cols, escape = "true",
                        order = list(list(column = "0", dir = "asc")),
                        search = list(value = s, regex = "false", smart = "true", caseInsensitive = "true"))
  shown <- function(s) {  # what DataTables reports as input$<id>_rows_all after the search
    r <- rc_table_filter(as.data.frame(x), q(s))
    translon_export_rows(x, r$DT_rows_all, s, list())
  }
  # no search: the whole (sidebar-filtered) table
  expect_identical(translon_export_rows(x, NULL, "", NULL), x)
  expect_identical(translon_export_rows(x, seq_len(10), NULL, list("", "")), x)
  # one match
  one <- shown("FBtr0000042")
  expect_identical(one$ID, "pep42")
  # zero matches: empty table with the header, not the full table
  zero <- shown("zzzz_no_such_transcript")
  expect_identical(nrow(zero), 0L)
  expect_identical(names(zero), names(x))
  # empty search result delivered by Shiny as NULL / list(): still empty
  expect_identical(nrow(translon_export_rows(x, NULL, "zzzz", NULL)), 0L)
  expect_identical(nrow(translon_export_rows(x, list(), "zzzz", NULL)), 0L)
  # many matches spanning more than one 10-row page
  many <- shown("dORF")
  expect_identical(nrow(many), 25L)
  expect_true(all(many$class == "dORF"))
  expect_true(max(many$rc_row) > 10L)
  # column filter only (no global search)
  expect_identical(translon_export_rows(x, c(3L, 7L), "", list("", "", "", "CDS"))$rc_row, c(3L, 7L))
  # stale indices beyond the table (sidebar filter changed before DataTables re-reported) are dropped
  expect_identical(translon_export_rows(x[1:5], c(2L, 50L), "pep", NULL)$rc_row, 2L)
})

test_that("both Filtered table handlers use the table's search state", {
  src <- deparse(body(predicted_translons_server))
  expect_true(any(grepl("translon_export_rows(filtered(), input$translon_table_rows_all", src, fixed = TRUE)))
})
