# QA 2026-12-12 round 3 #12: landmark errors leaked across input modes; empty upload needs its own message.
test_that("an empty upload is recognised", {
  g <- RiboCrypt:::metalocus_upload_given
  expect_false(g(NULL)); expect_false(g("")); expect_false(g(c("", "  \n ")))
  expect_true(g(c("", "ATF4")))
})

test_that("on-demand counts are gated on the input mode that was aggregated", {
  src <- paste(deparse(RiboCrypt:::metalocus_server), collapse = "\n")
  expect_true(grepl("identical(aggregated_source(), input$source)", src, fixed = TRUE))
  expect_true(grepl("No regions given", src, fixed = TRUE))
})
