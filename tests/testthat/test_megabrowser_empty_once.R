# QA 2026-12-12 round 3 #11: an empty heatmap repeated the same no-libraries warning seven times and
# its title claimed "in 1 library". One scoped empty state ("0 plotted / N selected"), panels blank.

test_that("downstream panels go silent on the conditions the arrival line reports", {
  q <- RiboCrypt:::megabrowser_quiet_failure
  e <- tryCatch(q(stop(RiboCrypt:::megabrowser_min_count_empty_condition(1e6))), error = function(e) e)
  expect_s3_class(e, "shiny.silent.error")
  expect_identical(conditionMessage(e), "")
  e <- tryCatch(q(RiboCrypt:::get_ratio_interval("20:10")), error = function(e) e)
  expect_identical(conditionMessage(e), "")
  expect_error(q(stop("other failure")), "other failure")
  expect_equal(q(list(table = 1)), list(table = 1))
})

test_that("the heatmap page panels read the quiet table, only the arrival line the raw one", {
  src <- paste(deparse(RiboCrypt:::browser_allsamp_server), collapse = "\n")
  # only the quiet wrapper reads the table (arrival gets the reactive table_all); table_value = table_all without async,
  # with async the same table without re-firing for a repeated draw (rc_loadtime 2026-12-24)
  expect_equal(lengths(regmatches(src, gregexpr("table_all()", src, fixed = TRUE))), 0L)
  expect_equal(lengths(regmatches(src, gregexpr("table_value()", src, fixed = TRUE))), 1L)
  expect_true(grepl("megabrowser_quiet_failure(table_value())", src, fixed = TRUE))
  expect_true(grepl("table_value <- table_all", src, fixed = TRUE))
})

test_that("empty state line counts plotted rows, not the input cohort", {
  server <- function(input, output, session) {
    table_all <- shiny::reactive({
      shiny::req(input$go)
      stop(RiboCrypt:::megabrowser_min_count_empty_condition(1e6))
    })
    st <- RiboCrypt:::rc_megabrowser_arrival_server(input, output, session, df = shiny::reactive(data.frame(x = 1)),
      subset = shiny::reactive(NULL), request = shiny::reactive(NULL), table_all = table_all,
      table = function() table_all(), tab = "MegaBrowser")
    output$state <- shiny::renderText(st())
  }
  shiny::testServer(server, {
    session$setInputs(gene = "ATF4", tx = "ENST1", go = 1)
    expect_equal(output$state, "empty")
    html <- paste(output$rc_arrival$html)
    expect_match(html, "ATF4: 0 plotted / 1 selected", fixed = TRUE)
    expect_false(grepl("in 1 library", html, fixed = TRUE))
    expect_equal(lengths(regmatches(html, gregexpr("No libraries meet", html, fixed = TRUE))), 1L)
  })
})
