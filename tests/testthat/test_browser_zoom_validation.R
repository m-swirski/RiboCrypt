# QA 2026-12-12 #09: a reversed zoom (400:200) is a field message, not an assertion, and no draw is attempted.

test_that("browser_parse_zoom_interval accepts start:end and explains bad input", {
  expect_equal(RiboCrypt:::browser_parse_zoom_interval("200:400"), c(200, 400))
  expect_equal(RiboCrypt:::browser_parse_zoom_interval(" 5 : 5 "), c(5, 5))
  e <- tryCatch(RiboCrypt:::browser_parse_zoom_interval("400:200"), error = function(e) conditionMessage(e))
  expect_match(e, "start must be <= end", fixed = TRUE)
  expect_match(e, "200:400", fixed = TRUE)
  expect_false(grepl("is not TRUE", e, fixed = TRUE))
  expect_match(tryCatch(RiboCrypt:::browser_parse_zoom_interval("a:b"), error = conditionMessage), "two numbers", fixed = TRUE)
})

test_that("browser_validate_zoom_range stops the draw with a validation message and a modal", {
  modals <- 0L
  testthat::local_mocked_bindings(showModal = function(...) modals <<- modals + 1L, .package = "shiny")
  expect_invisible(RiboCrypt:::browser_validate_zoom_range(""))
  expect_invisible(RiboCrypt:::browser_validate_zoom_range(NULL))
  expect_invisible(RiboCrypt:::browser_validate_zoom_range("200:400"))
  expect_invisible(RiboCrypt:::browser_validate_zoom_range("chr1:100-200:+"))  # genomic: checked later
  expect_equal(modals, 0L)
  e <- tryCatch(RiboCrypt:::browser_validate_zoom_range("400:200"), condition = function(e) e)
  expect_s3_class(e, "validation")
  expect_s3_class(e, "shiny.silent.error")
  expect_match(conditionMessage(e), "start must be <= end", fixed = TRUE)
  expect_equal(modals, 1L)
  # the Tracks controller validates the zoom before reading any data
  ctrl <- paste(deparse(RiboCrypt:::click_plot_browser_main_controller), collapse = "\n")
  expect_lt(regexpr("browser_validate_zoom_range(input$zoom_range)", ctrl, fixed = TRUE),
            regexpr("observed_tx_annotation(", ctrl, fixed = TRUE))
})
