# QA2-18: Home "Open in Tracks" with an empty experiment picker explains what is missing
test_that("Open in Tracks without an experiment shows a warning and stays on Home", {
  e <- data.table::data.table(name = c("all_merged-Homo_sapiens", "PRJ1-homo_sapiens"),
                              organism = c("Homo sapiens", "Homo sapiens"))
  m <- data.table::data.table(ScientificName = "Homo sapiens", Run = "A", BioProject = "P1")
  rv <- shiny::reactiveValues(genome = NULL, exp = NULL)
  shown <- character()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ...) { shown <<- c(shown, as.character(ui)); invisible("id") },
    .package = "shiny")
  shiny::testServer(function(input, output, session) {
    rc_home_server(input, output, session, e, m, rv)
  }, {
    session$setInputs(home_experiment = "", home_open = 1)
    expect_length(shown, 1L)
    expect_match(shown, "Choose an experiment")
    expect_null(shiny::isolate(rv$exp))
    session$setInputs(home_experiment = "PRJ1-homo_sapiens", home_open = 2)
    expect_length(shown, 1L)
    expect_equal(shiny::isolate(rv$exp), "PRJ1-homo_sapiens")
  })
})
