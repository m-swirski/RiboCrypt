# QA 2026-12-12 round 3 #15: a reversed region-ratio interval (20:10;30:40) left an old row count on a
# still-busy page. It must be rejected before any data read, and a failed request must end in one
# terminal error state that labels the previous result stale.

test_that("ratio interval problems are found without reading data", {
  p <- RiboCrypt:::megabrowser_ratio_interval_problem
  expect_null(p(NULL)); expect_null(p("")); expect_null(p("10:20;30:40")); expect_null(p("7"))
  expect_match(p("20:10;30:40"), "Reversed interval 20:10", fixed = TRUE)
  expect_match(p("0:10"), "start at 1")
  expect_match(p("a:b"), "must be numbers")
  expect_match(p("1:2;3:4;5:6"), "one interval or two")
  e <- tryCatch(RiboCrypt:::get_ratio_interval("20:10;30:40"), error = function(e) e)
  expect_s3_class(e, "rc_ratio_interval_invalid")
  expect_s3_class(e, "validation")
  expect_equal(RiboCrypt:::get_ratio_interval("10:20;30:40"), c(10, 20, 30, 40))
})

test_that("the heatmap controller rejects a reversed interval before touching the collection", {
  touched <- FALSE
  df <- function() { touched <<- TRUE; stop("data read") }
  input <- list(ratio_interval = "20:10;30:40", tx = "ENST1")
  e <- tryCatch(shiny::isolate(RiboCrypt:::mb_controller_shiny(input, df, NULL, NULL, NULL)), error = function(e) e)
  expect_s3_class(e, "rc_ratio_interval_invalid")
  expect_false(touched)
})

test_that("a failed heatmap request ends in one terminal error state, previous result stale", {
  server <- function(input, output, session) {
    fail <- shiny::reactiveVal(FALSE)
    table_all <- shiny::reactive({
      shiny::req(input$go)
      if (fail()) RiboCrypt:::get_ratio_interval("20:10;30:40")
      list(table = matrix(0, 2, 16))
    })
    shiny::observeEvent(input$set_fail, fail(TRUE))
    st <- RiboCrypt:::rc_megabrowser_arrival_server(input, output, session, df = shiny::reactive(data.frame(x = seq_len(16))),
      subset = shiny::reactive(NULL), request = shiny::reactive(NULL), table_all = table_all,
      table = function() table_all(), tab = "MegaBrowser")
    output$state <- shiny::renderText(st())
  }
  shiny::testServer(server, {
    session$setInputs(gene = "ATF4", tx = "ENST1", go = 1)
    expect_equal(output$state, "drawn")
    session$setInputs(set_fail = 1, go = 2)
    expect_equal(output$state, "failed")
    html <- paste(output$rc_arrival$html)
    expect_match(html, "Reversed interval 20:10", fixed = TRUE)
    expect_match(html, "stale", fixed = TRUE)
    expect_false(grepl("Reading 16 libraries", html, fixed = TRUE))
    expect_false(grepl("in 16 libraries", html, fixed = TRUE))
  })
})
