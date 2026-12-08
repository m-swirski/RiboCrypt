# A browser connecting while the QC pre-render runs testServer() must not get its session built inside the
# mock reactive domain (its `input` was destroyed with the mock session: "module session has been destroyed").
mock_module <- function(id) shiny::moduleServer(id, function(input, output, session) {
  output$x <- shiny::renderText(input$a)
})

test_that("global-loop callbacks do not run inside the mock domain of an isolated testServer", {
  seen <- "not run"
  later::later(function() {
    d <- shiny::getDefaultReactiveDomain()
    seen <<- if (is.null(d)) "no domain" else class(d)[1]
  })
  rc_isolated_test_server(shiny::testServer(mock_module, {
    session$flushReact()
    session$setInputs(a = "1")
    expect_equal(output$x, "1")
  }))
  expect_equal(seen, "not run")  # not serviced during testServer
  later::run_now()
  expect_equal(seen, "no domain")
})

test_that("without isolation testServer runs global-loop callbacks inside the mock domain (the bug)", {
  seen <- "not run"
  later::later(function() {
    d <- shiny::getDefaultReactiveDomain()
    seen <<- if (is.null(d)) "no domain" else class(d)[1]
  })
  shiny::testServer(mock_module, session$flushReact())
  later::run_now()
  expect_equal(seen, "MockShinySession")
})

test_that("a reactiveValues created from the global loop survives the end of an isolated testServer", {
  rv <- NULL
  later::later(function() rv <<- shiny::reactiveValues())
  rc_isolated_test_server(shiny::testServer(mock_module, session$flushReact()))
  later::run_now()
  expect_silent(shiny::isolate(rv$a <- 1))
  expect_equal(shiny::isolate(rv$a), 1)
})
