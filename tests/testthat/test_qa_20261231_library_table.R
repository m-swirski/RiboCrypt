# Nightly QA 2026-12-31: one column plan for header, filter row and body, and one state per filter.
plan_df <- function() data.table::data.table(Run = sprintf("SRR%07d", 1:50), BioProject = "PRJNA727298", TISSUE = c("kidney", "brain"),
  sample_title = c(strrep("long title ", 20), rep("x", 49)), tis_peak_strength = seq(0, 117.03, length.out = 50))

test_that("the column plan depends on the full table, not on row order or page", {
  d <- plan_df(); p <- rc_table_column_plan(d, pinned = 3L)
  expect_identical(p, rc_table_column_plan(d[order(-tis_peak_strength)], pinned = 3L))
  expect_identical(names(p$widths), names(d))
  expect_identical(p$left, c(0L, unname(p$widths[1]), unname(p$widths[1] + p$widths[2])))
  expect_true(all(rc_table_column_plan(data.frame(a = strrep("W", 500)))$widths <= 240L))
  expect_gte(p$widths[["tis_peak_strength"]], 132L)
  expect_identical(rc_table_column_plan(data.frame(a = NA, b = character(1)), pinned = 9L)$pinned, 2L)
  expect_length(rc_table_column_plan(d)$left, 0L)
})

test_that("header row, filter row and body cells get the same width and the same pinned offset", {
  p <- rc_table_column_plan(plan_df(), pinned = 3L)
  css <- rc_table_column_plan_css(p, "x-tab")
  for (part in c("thead", "tbody")) expect_match(css, sprintf('[id="x-tab"] .dataTables_scroll table.dataTable > %s > tr > :nth-child(2):not(.dataTables_empty) { position: sticky; left: %dpx;', part, p$left[2]), fixed = TRUE)
  expect_equal(lengths(regmatches(css, gregexpr("position: sticky", css))), 6L)
  expect_match(css, sprintf("scroll-padding-left: %dpx", sum(p$widths[1:3])), fixed = TRUE)
  phone <- regmatches(css, regexpr("@media \\(max-width: 767px\\).*", css))
  expect_match(phone, "tbody > tr > :nth-child(n+2):not(.dataTables_empty) { position: static; }", fixed = TRUE)
  expect_match(phone, sprintf("scroll-padding-left: %dpx", p$widths[[1]]), fixed = TRUE)
  w <- observatory_selector_data_table_shiny(plan_df(), table_id = "x-tab")
  expect_match(as.character(w$x$options$preDrawCallback), "rcTableScroll.columnPlan(\"x-tab\"", fixed = TRUE)
  pinned <- Filter(function(d) identical(d$className, "rc-pinned"), w$x$options$columnDefs)[[1]]
  expect_equal(pinned$targets, 0:2)
  expect_error(rc_table(plan_df(), column_plan = p))
})

test_that("the clear icon lies inside the filter box, not under the slider popup", {
  css <- as.character(rc_table_css())
  expect_match(css, "form-control-feedback \\{\\s*position: absolute; top: 0; right: 2px")
  expect_match(css, "has-feedback \\{\\s*position: relative; z-index: 0 !important")
})

test_that("the table reports the filters it applies, after every draw", {
  js <- as.character(observatory_selector_data_table_shiny(plan_df(), table_id = "x-tab")$x$options$initComplete)
  expect_match(js, "table.column(i).search()", fixed = TRUE)
  expect_match(js, "rcTableScroll.applyFilters", fixed = TRUE)
  expect_false(grepl("suppressNextFilterSend", js, fixed = TRUE))
  expect_match(js, "attr('placeholder', name)", fixed = TRUE)
})

test_that("an automatic group name states the filtered column", {
  d <- plan_df(); st <- rc_selgroups_empty()
  m <- data.table::copy(d)[, GENE := rep(c("HSP70", "PELO"), 25)]
  keep <- m[tis_peak_strength >= 2.96, Run]
  hint <- function(cols, runs, st = rc_selgroups_empty(), plot = NULL) observatory_selection_hint(NULL, plot,
    list(global = "", columns = cols), st, runs = runs, metadata = m, table = m)
  h <- hint(c("", "PRJNA727298", "", "", "2.96 ... 117.03", ""), keep)
  expect_identical(h$name, "PRJNA727298 | tis_peak_strength >= 2.96")
  expect_identical(h$description, "Table filter: BioProject PRJNA727298; tis_peak_strength >= 2.96")
  expect_identical(hint(c("", "PRJNA727298", "", "", "2.96 ... 117.03", ""), keep, rc_selgroups_add(st, keep, h$name))$name,
                   "PRJNA727298 | tis_peak_strength >= 2.96 #2")
  expect_identical(hint(c("", "PRJNA727298", "", "", "", ""), m$Run)$name, "PRJNA727298")
  expect_identical(observatory_filter_predicates(c("", "", "", "", "5 ... 9", "HSP70"), m), c("tis_peak_strength 5 to 9", "GENE HSP70"))
  expect_identical(observatory_filter_predicates(c("", "", "", "", "0 ... 9", ""), m), "tis_peak_strength <= 9")
  expect_identical(observatory_filter_predicates(rep("", 6), m), character())
  # a drawn selection keeps its own name
  expect_identical(hint(c("", "", "", "", "2.96 ... 117.03", ""), keep, plot = m$Run)$name, "PRJNA727298-sub")
})

test_that("a filter name holds whole filters and full numbers only (review 2026-12-31)", {
  f <- c("Frame_usage_0 >= 12.5", "Frame_usage_1 >= 33.25")
  expect_identical(observatory_filter_name("PRJNA551384", f), "PRJNA551384 | Frame_usage_0 >= 12.5 | +1 filter")
  expect_identical(observatory_filter_name("P", f), paste(c("P", f), collapse = " | "))
  expect_identical(observatory_filter_name("P", c(strrep("x", 60), "y")), "P | +2 filters")
  d <- data.frame(a = c(1, 1e6), b = NA_real_)
  expect_identical(observatory_filter_predicates(c("100000 ... 1000000", ""), d), "a >= 100000")
  expect_identical(observatory_filter_predicates(c("1 ... 123456.789", ""), d), "a <= 123456.789")
  expect_silent(expect_identical(observatory_filter_predicates(c("", "1 ... 2"), d), character()))
})

test_that("an invalid byte in a value does not stop the table", {
  bad <- "kidney\xe9"; Encoding(bad) <- "UTF-8"
  expect_true(all(rc_table_text_px(c(bad, NA, "ok")) >= 0))
  expect_length(rc_table_column_plan(data.frame(TISSUE = c(bad, "x")))$widths, 1L)
})
