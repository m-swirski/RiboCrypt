# "Open this selection in Select" wiring of the feature pages (R/rc_select_request.R)
test_that("organism -> collection", {
  cols <- c("all_samples-Homo_sapiens", "all_samples-Mus_musculus")
  expect_identical(rc_organism_collection("Homo sapiens", cols), "all_samples-Homo_sapiens")
  expect_null(rc_organism_collection("Danio rerio", cols))
  expect_null(rc_organism_collection(NA_character_, cols))
})

test_that("select requests are unique and validated", {
  x <- rc_subset(c("SRR1", "SRR2"), "Homo sapiens", label = "x")
  a <- rc_select_request(x, "all_samples-Homo_sapiens"); b <- rc_select_request(x, "all_samples-Homo_sapiens")
  expect_false(identical(a, b)); expect_identical(a$subset$hash, b$subset$hash)
  expect_error(rc_select_request("SRR1"), "rc_subset")
})

test_that("feature outputs reach the shared state", {
  x <- rc_subset(c("SRR1", "SRR2"), "Homo sapiens", label = "x")
  server <- function(input, output, session) {
    state <- rc_app_v2_state()
    out_subset <- shiny::reactiveVal(NULL); out_select <- shiny::reactiveVal(NULL)
    rc_connect_feature(state, list(subset_out = shiny::reactive(out_subset()), select_request = shiny::reactive(out_select())), session)
  }
  testthat::local_mocked_bindings(rc_switch_tab = function(session, tab) NULL, .package = "RiboCrypt")
  shiny::testServer(server, {
    out_subset(x); session$flushReact()
    expect_identical(state$subset()$hash, x$hash)
    expect_identical(state$subset_back()$hash, x$hash)
    # a select request for another collection asks Select to open it first; the subset waits
    y <- rc_subset("SRR9", "Mus musculus", label = "y")
    out_select(rc_select_request(y, "all_samples-Mus_musculus")); session$flushReact()
    expect_identical(state$collection_request()$name, "all_samples-Mus_musculus")
    expect_identical(state$subset_back()$hash, x$hash)   # not offered while the collection is not open
  })
})

test_that("the report button is added to a tab", {
  tab <- rc_with_report_button(shiny::tabPanel("Select", value = "Observatory", shiny::div("body")), "subset_report")
  expect_match(as.character(tab), "subset_report-open")
})
