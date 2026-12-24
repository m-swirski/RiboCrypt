test_that("rc_output_changed sends the first value and cancels an identical one", {
  mem <- RiboCrypt:::rc_output_memory()
  expect_null(RiboCrypt:::rc_output_changed(mem, NULL))  # first value (also NULL) is sent
  expect_error(RiboCrypt:::rc_output_changed(mem, NULL), class = "shiny.silent.error")
  h <- shiny::tags$p("a")
  expect_identical(RiboCrypt:::rc_output_changed(mem, h), h)
  expect_error(RiboCrypt:::rc_output_changed(mem, shiny::tags$p("a")), class = "shiny.silent.error")
  expect_identical(RiboCrypt:::rc_output_changed(mem, shiny::tags$p("b")), shiny::tags$p("b"))
  expect_identical(RiboCrypt:::rc_output_changed(mem, NULL), NULL)
})

test_that("the onboarding script is read by a helper (no system.file in rc_onboarding_server)", {
  expect_match(RiboCrypt:::rc_onboarding_js(), "rc-onboarding", fixed = TRUE)
  expect_false(any(grepl("system.file", deparse(RiboCrypt:::rc_onboarding_server), fixed = TRUE)))
})

test_that("rc_flow_js drops empty input updates", {
  js <- RiboCrypt:::rc_flow_js()
  expect_match(js, "Object.keys(values).length === 0", fixed = TRUE)
})
