# QA 2026-12-12 #10: "Unique mappers only" and "Unique + all mappers (both)" are one mode.

test_that("turning one mapper switch on turns the other off", {
  f <- RiboCrypt:::browser_mapper_switch_off
  expect_identical(f("unique_align", TRUE, TRUE), "dual_mappers")
  expect_identical(f("dual_mappers", TRUE, TRUE), "unique_align")
  expect_null(f("unique_align", TRUE, FALSE))
  expect_null(f("dual_mappers", FALSE, TRUE))
  expect_null(f("dual_mappers", FALSE, FALSE))
})

test_that("old links with both modes restore one (dual wins, as the plot did)", {
  v <- RiboCrypt:::browser_mapper_switch_values
  expect_identical(v("TRUE", "TRUE"), list(unique_align = FALSE, dual_mappers = TRUE))
  expect_identical(v(TRUE, NULL), list(unique_align = TRUE, dual_mappers = FALSE))
  expect_identical(v("FALSE", NULL), list(unique_align = FALSE, dual_mappers = FALSE))
  expect_identical(v(NULL, NULL), list(unique_align = FALSE, dual_mappers = FALSE))
})

test_that("observers keep the switches exclusive", {
  updates <- list()
  testthat::local_mocked_bindings(updateCheckboxInput = function(session, inputId, label = NULL, value = NULL)
    updates[[length(updates) + 1L]] <<- list(id = inputId, value = value), .package = "shiny")
  shiny::testServer(function(input, output, session) RiboCrypt:::browser_mapper_switch_observers(input, session), {
    session$setInputs(unique_align = FALSE, dual_mappers = FALSE)
    session$setInputs(dual_mappers = TRUE)
    expect_length(updates, 0L)
    session$setInputs(unique_align = TRUE)
    expect_identical(updates[[1]], list(id = "dual_mappers", value = FALSE))
    session$setInputs(dual_mappers = FALSE)
    session$setInputs(dual_mappers = TRUE)
    expect_identical(updates[[2]], list(id = "unique_align", value = FALSE))
  })
})

test_that("a Tracks link encodes one mapper mode", {
  input <- list(dff = "all_merged-Homo_sapiens", gene = "ATF4", tx = "ENST1", library = "RFP",
                unique_align = TRUE, dual_mappers = TRUE, frames_type = "columns", kmer = 1, log_scale = FALSE)
  url <- RiboCrypt:::make_url_from_inputs_parameters(input)
  expect_match(url, "unique_align=FALSE", fixed = TRUE)
  expect_match(url, "dual_mappers=TRUE", fixed = TRUE)
  input$dual_mappers <- FALSE
  url <- RiboCrypt:::make_url_from_inputs_parameters(input)
  expect_match(url, "unique_align=TRUE", fixed = TRUE)
  expect_false(grepl("dual_mappers", url, fixed = TRUE))
})
