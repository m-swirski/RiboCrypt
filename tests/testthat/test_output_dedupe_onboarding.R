test_that("rc_output_changed sends the first value and cancels an identical one", {
  mem <- RiboCrypt:::rc_output_memory()
  run <- function(v) { RiboCrypt:::rc_output_begin(mem); RiboCrypt:::rc_output_changed(mem, v) }
  expect_null(run(NULL))  # first value (also NULL) is sent
  expect_error(run(NULL), class = "shiny.silent.error")
  h <- shiny::tags$p("a")
  expect_identical(run(h), h)
  expect_error(run(shiny::tags$p("a")), class = "shiny.silent.error")
  expect_identical(run(shiny::tags$p("b")), shiny::tags$p("b"))
  expect_identical(run(NULL), NULL)
})

test_that("an error or req() blank before the value makes the same HTML be sent again", {
  mem <- RiboCrypt:::rc_output_memory()
  h <- shiny::tags$p("a")
  run <- function(v) { RiboCrypt:::rc_output_begin(mem); RiboCrypt:::rc_output_changed(mem, v) }
  expect_identical(run(h), h)
  # run that stops (req / error) before reaching rc_output_changed
  RiboCrypt:::rc_output_begin(mem)
  expect_error(shiny::req(FALSE), class = "shiny.silent.error")
  expect_identical(run(shiny::tags$p("a")), h)  # sent again, not cancelled
  RiboCrypt:::rc_output_begin(mem)
  expect_error(RiboCrypt:::rc_output_changed(mem, stop("boom")), "boom")
  expect_identical(run(h), h)
  expect_error(run(h), class = "shiny.silent.error")  # then identical again: cancelled
})

test_that("the onboarding script is read by a helper (no system.file in rc_onboarding_server)", {
  expect_match(RiboCrypt:::rc_onboarding_js(), "rc-onboarding", fixed = TRUE)
  expect_false(any(grepl("system.file", deparse(RiboCrypt:::rc_onboarding_server), fixed = TRUE)))
})

test_that("rc_flow_js drops empty input updates and keeps the navbar dropdown closer", {
  js <- RiboCrypt:::rc_flow_js()
  expect_match(js, "Object.keys(values).length === 0", fixed = TRUE)
  expect_match(js, "m.classList.remove('show')", fixed = TRUE)
  expect_match(js, "#navbarID .dropdown-menu.show", fixed = TRUE)
})
