# QA 2026-12-12 #04: a minimum read count that leaves no library must give a clear empty state
# (no stale row counts, no draw left in Loading).

test_that("filter_collection_on_count raises a classed validation condition when no library is left", {
  m <- matrix(c(1, 2, 3, 4), ncol = 2, dimnames = list(NULL, c("SRR1", "SRR2")))
  e <- tryCatch(RiboCrypt:::filter_collection_on_count(m, 1e6), error = function(e) e)
  expect_s3_class(e, "rc_min_count_empty")
  expect_s3_class(e, "validation")          # Shiny outputs show the message instead of their old content
  expect_s3_class(e, "shiny.silent.error")  # observers stop silently (no session crash)
  expect_equal(e$min_count, 1e6)
  expect_match(conditionMessage(e), "No libraries meet the 1,000,000-read threshold", fixed = TRUE)
  expect_match(conditionMessage(e), "Lower 'Minimum reads per library", fixed = TRUE)
  # a threshold that keeps libraries still filters as before
  kept <- RiboCrypt:::filter_collection_on_count(m, 5)
  expect_equal(colnames(kept), "SRR2")
})

test_that("arrival line switches to the empty state and drops the stale counts", {
  server <- function(input, output, session) {
    fail <- shiny::reactiveVal(FALSE)
    table_all <- shiny::reactive({
      shiny::req(input$go)
      if (fail()) stop(RiboCrypt:::megabrowser_min_count_empty_condition(1e6))
      list(table = matrix(0, 2, 210))
    })
    shiny::observeEvent(input$set_fail, fail(TRUE))
    st <- RiboCrypt:::rc_megabrowser_arrival_server(input, output, session, df = shiny::reactive(data.frame(x = seq_len(268))),
      subset = shiny::reactive(NULL), request = shiny::reactive(NULL), table_all = table_all,
      table = function() table_all(), tab = "MegaBrowser")
    output$state <- shiny::renderText(st())
  }
  shiny::testServer(server, {
    session$setInputs(gene = "ATF4", tx = "ENST1", go = 1)
    expect_equal(output$state, "drawn")
    expect_match(paste(output$rc_arrival$html), "210", fixed = TRUE)
    session$setInputs(set_fail = 1, go = 2)
    expect_equal(output$state, "empty")
    html <- paste(output$rc_arrival$html)
    expect_match(html, "No libraries meet the 1,000,000-read threshold", fixed = TRUE)
    expect_match(html, "rc_lower_min_count", fixed = TRUE)
    expect_false(grepl("210 of 268", html, fixed = TRUE))
  })
})
