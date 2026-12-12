# QA 2026-12-12 #15: on a species change the stop codon cards of the previous species are cleared (and the
# download disabled) until the new species' data arrives.

test_that("rc_after_flush is NULL in the flush of a change and follows after it", {
  shiny::testServer(function(input, output, session) {
    org <- shiny::reactive(input$org)
    shown <- RiboCrypt:::rc_after_flush(session, org)
    seen <- character()
    shiny::observe({ x <- shown(); seen <<- c(seen, if (is.null(x)) "<cleared>" else x) })
    output$card <- shiny::renderText({ shiny::req(identical(shown(), org())); paste("data of", shown()) })
    get_seen <- function() seen
  }, {
    session$setInputs(org = "Mus musculus")
    session$flushReact()
    expect_identical(output$card, "data of Mus musculus")
    session$setInputs(org = "Drosophila melanogaster")
    # the change flushed once with the cards cleared before the new data was read
    session$flushReact()
    expect_identical(output$card, "data of Drosophila melanogaster")
    s <- get_seen()
    expect_identical(utils::tail(s, 2L), c("<cleared>", "Drosophila melanogaster"))
    expect_true("Mus musculus" %in% s)
  })
})

test_that("the stop codon page clears on a species switch and disables the download while loading", {
  srv <- paste(deparse(RiboCrypt:::stop_atlas_server), collapse = " ")
  expect_true(grepl("rc_after_flush(session, organism)", srv, fixed = TRUE))
  expect_true(grepl("shiny::req(!switching())", srv, fixed = TRUE))
  expect_true(grepl("shinyjs::disable(\"download\")", srv, fixed = TRUE))
  expect_true(grepl("shinyjs::enable(\"download\")", srv, fixed = TRUE))
  # the status line says the new species is loading instead of keeping the old counts
  expect_true(grepl("Loading the stop codon data of %s", srv, fixed = TRUE))
})
